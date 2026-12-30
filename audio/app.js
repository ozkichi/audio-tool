'use strict';
const $=id=>document.getElementById(id),C=WaveCore;
let model=null,restored=null,json='',busy=false,worker=null,source=null,referenceKind='原音',settingsDirty=false,decodedCache=null,packedJSON=null;
function status(t){$('status').textContent=t;}
function controls(){const yes=!!model&&!busy&&!settingsDirty;$('method').disabled=busy;$('precision').disabled=busy||$('method').value!=='manual';$('retention').disabled=busy;$('convert').disabled=busy||!$('audio').files.length;$('audio').disabled=busy;$('import').disabled=busy;for(const k of ['json','wav','block','channel','formulaFormat','audioFormat'])$(k).disabled=!yes;$('mode').disabled=!yes||!source;$('play').disabled=!yes;$('seek').disabled=!yes;$('restoredVolume').disabled=!yes||$('mode').value==='reference';$('referenceVolume').disabled=!yes||!source||$('mode').value==='restored';$('clear').disabled=busy||(!$('audio').files.length&&!$('import').files.length&&!model);}
function clearResult(){settingsDirty=false;stopAnimation();resetPlayback();model=null;restored=null;source=null;json='';packedJSON=null;referenceKind='原音';lastFormula='';$('mode').value='restored';$('mode').options[1].textContent='原音なし';$('mode').options[1].disabled=true;$('mode').options[2].disabled=true;$('referenceLabel').textContent='原音';$('block').value=0;$('block').max=0;$('channel').replaceChildren(new Option('1','0'));$('equation').textContent='数式：未変換';updatePlayer();render();}
function save(blob,name){const a=document.createElement('a');const u=URL.createObjectURL(blob);a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),30000);}
function format(n){return n===0?'0':n.toPrecision(9);}
function paramFormat(m){return m.format==='wave-formula/3'||m.format==='wave-formula/4';}
function atomCount(a,n){return typeof a==='string'?n/2+1:a.length;}
function formulaCount(a){return typeof a==='string'?(model.groupCount||1):a.length;}
function previewAtoms(a,n){
 if(typeof a!=='string')return a.slice(0,10);
 const wide=a.startsWith('f64:'),size=wide?8:4,bytes=Uint8Array.from(atob(a.slice(4)),x=>x.charCodeAt(0)),v=new DataView(bytes.buffer),read=i=>wide?v.getFloat64(i*size,true):v.getFloat32(i*size,true),out=[['s',0,0,read(0),0],['s',n/2,0,read(1),0]];
 for(let k=1;k<n/2;k++)out.push(['s',k,0,2*read(2*k),-2*read(2*k+1)]);
 return out.sort((x,y)=>(y[3]**2+y[4]**2)-(x[3]**2+x[4]**2)).slice(0,10);
}
function blockInfo(){const c=Math.min(model.channels.length-1,Math.max(0,Number($('channel').value)||0));const b=Math.max(0,Math.min(model.channels[c].length-1,Math.floor(Number($('block').value)||0)));$('block').value=b;return[c,b];}
let frame=0,lastPaint=0,lastFormula='';
function syncPosition(){if(!model)return;const sample=Math.max(0,Math.min(model.length-1,Math.floor(playTime()*model.sampleRate)));$('block').value=Math.floor(sample/model.blockSize);}
function render(follow=false){
const cn=$('wave'),w=cn.clientWidth,h=cn.clientHeight,d=Math.min(2,devicePixelRatio||1);const cw=Math.round(w*d),ch=Math.round(h*d);if(cn.width!==cw||cn.height!==ch){cn.width=cw;cn.height=ch;}
const g=cn.getContext('2d');g.setTransform(d,0,0,d,0,0);g.clearRect(0,0,w,h);g.strokeStyle='#bbb';g.beginPath();g.moveTo(0,h/2);g.lineTo(w,h/2);g.stroke();if(!model)return;
if(follow)syncPosition();let[c,b]=blockInfo(),n=model.blockSize,rate=model.sampleRate,formulaKey=c+':'+b;
if(formulaKey!==lastFormula){lastFormula=formulaKey;if(paramFormat(model)){const [atoms,residual]=model.channels[c][b];const pieces=previewAtoms(atoms,n).map(([kind,f,d,A,B])=>{if(kind==='l')return '('+format(A)+' + '+format(B)+'u)';const theta=kind==='c'?'2π('+format(f)+'u + '+format(d/2)+'u²)':'2π·'+format(f)+'u';const expr='('+format(A)+'cos('+theta+') + '+format(B)+'sin('+theta+'))';return(kind==='d'?'exp('+format(-d)+'u)·':'')+expr;});$('equation').textContent='x_'+b+'(u) = '+(typeof atoms==='string'?'DC + Nyquist cos(πNu) + Σ 2[Re(k)cos(2πku) − Im(k)sin(2πku)]（合成式'+formulaCount(atoms)+'本・'+atomCount(atoms,n)+'成分）\n主要項: ':'')+(pieces.join(' + ')||'0')+(atomCount(atoms,n)>10?' + …（全'+atomCount(atoms,n)+'成分）':'')+(residual?' + 残差':'')+'\n区間開始 '+(b*n/rate).toFixed(4)+'秒・u = 区間内サンプル番号 / '+n;}else{const terms=model.channels[c][b],ordered=terms.slice().sort((x,y)=>Math.hypot(y[1],y[2])-Math.hypot(x[1],x[2])).slice(0,10).sort((x,y)=>x[0]-y[0]);let pieces=[];for(const[k,a,v]of ordered){if(k===0)pieces.push(format(a));else{pieces.push('('+format(a)+')cos(2π·'+(k*rate/n).toFixed(3)+'t)');if(v)pieces.push('('+format(v)+')sin(2π·'+(k*rate/n).toFixed(3)+'t)');}}
$('equation').textContent='x_'+b+'(t) = '+(pieces.join(' + ')||'0')+(terms.length>10?' + …（全'+terms.length+'成分はJSON）':'')+'\n区間開始 '+(b*n/rate).toFixed(4)+'秒・tは区間内の時間。';}}
const arr=restored[c],pos=Math.min(model.length-1,Math.max(0,playTime()*rate)),len=Math.min(arr.length,n),start=follow?Math.max(0,Math.min(arr.length-len,Math.floor(pos-len/2))):b*n,end=Math.min(arr.length,start+len),count=end-start;let peak=1;for(let i=start;i<end;i++)peak=Math.max(peak,Math.abs(arr[i]),source?Math.abs(source[c][i]):0);
function draw(a,color){if(!a)return;g.strokeStyle=color;g.lineWidth=1;g.beginPath();if(count<=w*2){for(let i=start;i<end;i++){const x=(i-start)/Math.max(1,count-1)*(w-1),y=h/2-a[i]/peak*(h/2-4);i===start?g.moveTo(x,y):g.lineTo(x,y);}}else{for(let x=0;x<w;x++){const u=start+Math.floor(x*count/w),v=start+Math.floor((x+1)*count/w);let lo=Infinity,hi=-Infinity;for(let j=u;j<v;j++){lo=Math.min(lo,a[j]);hi=Math.max(hi,a[j]);}g.moveTo(x,h/2-hi/peak*(h/2-4));g.lineTo(x,h/2-lo/peak*(h/2-4));}}g.stroke();}
if($('mode').value==='both'&&source){draw(source[c],'#c16f10');draw(arr,'#1757a4');}else if($('mode').value==='reference'&&source){draw(arr,'#b3b3b3');draw(source[c],'#1757a4');}else{draw(source?.[c],'#b3b3b3');draw(arr,'#1757a4');}if(follow||(!busy&&pos>=start&&pos<end)){const x=(pos-start)/Math.max(1,count-1)*(w-1);g.strokeStyle='#b52c2c';g.beginPath();g.moveTo(x,0);g.lineTo(x,h-14);g.stroke();}
g.fillStyle='#444';g.font='11px monospace';g.fillText((start/rate).toFixed(3)+'s',3,h-5);const t=(end/rate).toFixed(3)+'s';g.fillText(t,w-g.measureText(t).width-3,h-5);
}
function stopAnimation(){if(frame)cancelAnimationFrame(frame);frame=0;}
let ctx=null,tracks=[],buffers=null,position=0,startedAt=0,playing=false,playGeneration=0;
function duration(){return model?model.length/model.sampleRate:0;}
function playTime(){return Math.max(0,Math.min(duration(),playing&&ctx?position+Math.max(0,ctx.currentTime-startedAt):position));}
function clockText(sec){const n=Math.floor(Math.max(0,sec));return Math.floor(n/60)+':'+String(n%60).padStart(2,'0');}
function updatePlayer(){const t=playTime(),d=duration();$('seek').max=d;$('seek').value=t;$('time').textContent=clockText(t)+' / '+clockText(d);$('play').textContent=playing?'一時停止':'再生';}
function stopNodes(){++playGeneration;for(const {node,gain} of tracks){node.onended=null;try{node.stop();}catch{}node.disconnect();gain.disconnect();}tracks=[];}
function pausePlayback(){position=playTime();playing=false;stopNodes();stopAnimation();updatePlayer();}
function resetPlayback(){pausePlayback();buffers=null;position=0;updatePlayer();}
function makeBuffer(data){const b=ctx.createBuffer(data.length,data[0].length,model.sampleRate);data.forEach((x,i)=>b.copyToChannel(x,i));return b;}
function applyVolumes(){const mode=$('mode').value;for(const {kind,gain} of tracks){const val=kind==='restored'?$('restoredVolume').value:$('referenceVolume').value;gain.gain.setValueAtTime((mode===kind||mode==='both')?Number(val)/100:0,ctx.currentTime);}controls();}
async function startPlayback(){if(!model||busy||settingsDirty)return;const current=++playGeneration;try{ctx??=new (window.AudioContext||window.webkitAudioContext)();await ctx.resume();if(current!==playGeneration||!model||busy||settingsDirty)return;if(position>=duration()-.001)position=0;buffers??={restored:makeBuffer(restored),...(source?{reference:makeBuffer(source)}:{})};const when=ctx.currentTime+.025;startedAt=when;playing=true;for(const [kind,buffer] of Object.entries(buffers)){const node=ctx.createBufferSource(),gain=ctx.createGain();node.buffer=buffer;node.connect(gain);gain.connect(ctx.destination);tracks.push({kind,node,gain});}
applyVolumes();for(const t of tracks){t.node.start(when,position);if(t.kind==='restored')t.node.onended=()=>{if(current!==playGeneration)return;position=duration();playing=false;stopNodes();stopAnimation();updatePlayer();render(true);};}updatePlayer();animate();}catch(e){pausePlayback();status('再生エラー: '+e.message);}}
function seek(t){const wasPlaying=playing;pausePlayback();position=Math.max(0,Math.min(duration(),t));updatePlayer();render(true);if(wasPlaying&&position<duration())startPlayback();}
function tick(now){frame=0;if(!playing||!model)return;if(now-lastPaint>=30){updatePlayer();render(true);lastPaint=now;}frame=requestAnimationFrame(tick);}
function animate(){stopAnimation();if(!model)return;lastPaint=0;render(true);frame=requestAnimationFrame(tick);}
function seekBlock(){if(!model)return;const [,b]=blockInfo();seek(b*model.blockSize/model.sampleRate);}
$('play').onclick=()=>{if(playing)pausePlayback();else startPlayback();};
$('seek').onchange=()=>seek(Number($('seek').value));
for(const kind of ['restored','reference'])$(kind+'Volume').oninput=()=>{$(kind+'Level').value=$(kind+'Volume').value+'%';applyVolumes();};
function handle(d){settingsDirty=false;stopAnimation();lastFormula='';resetPlayback();model=d.model;restored=d.restored;json=d.json;packedJSON=null;$('block').max=model.channels[0].length-1;$('block').value=0;$('channel').replaceChildren(...model.channels.map((_,i)=>new Option(i+1,i)));$('mode').value='restored';$('mode').options[1].textContent=source?referenceKind:'原音なし';$('mode').options[1].disabled=!source;$('mode').options[2].disabled=!source;$('referenceLabel').textContent=source?referenceKind:'原音';updatePlayer();render();const s=new Blob([json]).size;let msg=(model.length/model.sampleRate).toFixed(2)+'秒 / '+model.sampleRate+'Hz / '+model.channels.length+'ch / 数式 '+(s<1024?s+'B':(s/1024).toFixed(1)+'KB');if(paramFormat(model)){const blocks=model.channels.flat(),counts=blocks.map(b=>formulaCount(b[0]));msg+=' / 式 '+counts.reduce((a,b)=>a+b,0)+'個 (平均 '+(counts.reduce((a,b)=>a+b,0)/counts.length).toFixed(1)+' / 区間)'+(model.format==='wave-formula/4'?' / '+blocks.reduce((s,b)=>s+atomCount(b[0],model.blockSize),0)+'成分':'')+' / '+((model.format==='wave-formula/4'||model.mode==='auto'&&(model.retainedPercent??100)===100)&&!model.recovery&&!d.repaired?'16bit可逆':'近似');}if(model.retainedPercent!==undefined)msg+=' / 保存率 '+model.retainedPercent+'%';if(model.format==='wave-formula/4')msg+='（数式のみ）';if(source&&referenceKind==='原音')msg+=' / RMS誤差 '+C.metric(source,restored).rms.toExponential(2);if(d.repaired)msg+=' / 欠損 '+d.repaired+' 箇所を推定補完';else if(model.recovery)msg+=' / 推定補完済み';status(msg);}
$('mode').onchange=()=>{if(!model)return;applyVolumes();render(true);};
function run(d){busy=true;controls();return new Promise((resolve,reject)=>{worker=new Worker('worker.js?v=13r3');worker.onmessage=({data:e})=>{if(e.type==='progress')status('処理中 '+Math.round(e.value*100)+'%');else{worker.terminate();worker=null;e.type==='result'?resolve(e):reject(Error(e.message));}};worker.onerror=e=>{worker.terminate();worker=null;reject(Error(e.message||'処理に失敗'));};worker.postMessage(d,d.channels?.map(a=>a.buffer).filter(Boolean)||[]);});}
$('clear').onclick=()=>{if(busy)return;$('audio').value='';$('import').value='';decodedCache=null;clearResult();status('音声または数式ファイルを選択。');controls();};
function changed(){if(model&&$('audio').files.length){settingsDirty=true;pausePlayback();status('設定を変更しました。変換を押してから保存してください。');}controls();}
$('method').onchange=()=>{$('setting').hidden=$('method').value!=='manual';changed();};
$('retention').oninput=changed;$('precision').oninput=changed;
$('audio').onchange=()=>{if(busy||!$('audio').files.length)return;$('import').value='';decodedCache=null;clearResult();status('音声を選択: '+$('audio').files[0].name+'。「変換」を押してください。');controls();};
async function decodedAudio(f){
 if(decodedCache?.file===f){status('読み込み済みの音声を再利用');return decodedCache;}
 status('音声読込中');
 let a=await new OfflineAudioContext(1,1,44100).decodeAudioData(await f.arrayBuffer()),ch=Math.min(a.numberOfChannels,2),rate=a.sampleRate;
 const inputChannels=ch,inputRate=rate;
 // Keep stereo if possible. If even 8 kHz will not fit, use a mono mix
 // before refusing; do not truncate the recording.
 let maxRate=Math.floor(C.MAX/(a.duration*ch));
 if(maxRate<8000&&ch>1){ch=1;maxRate=Math.floor(C.MAX/a.duration);}
 if(maxRate<8000)throw Error('音声が長すぎます（最大約33分）。');
 rate=Math.min(rate,maxRate);
 if(rate!==inputRate||ch!==inputChannels){
  status('長時間音声を再サンプリング中');
  const ctx=new OfflineAudioContext(ch,Math.max(1,Math.min(Math.floor(C.MAX/ch),Math.floor(a.duration*rate))),rate),node=ctx.createBufferSource();
  node.buffer=a;node.connect(ctx.destination);node.start();a=await ctx.startRendering();
 }
 const data=Array.from({length:ch},(_,i)=>a.getChannelData(i).slice());decodedCache={file:f,data,rate};return decodedCache;
}
$('convert').onclick=async()=>{if(busy||!$('audio').files.length)return;const f=$('audio').files[0],mode=$('method').value,count=Number($('precision').value),percent=Number($('retention').value);$('import').value='';clearResult();busy=true;controls();try{
if(!f||f.size>100*1024*1024)throw Error('100MB以下のファイルを選択してください');if(!Number.isInteger(percent)||percent<1||percent>100)throw Error('保存率は1〜100%');if(mode==='manual'&&(!Number.isInteger(count)||count<1||count>1025))throw Error('式数は1〜1025');
const {data:cached,rate}=await decodedAudio(f);source=cached;referenceKind='原音';const data=cached.map(x=>x.slice());const result=await run(mode==='fourier'?{action:'encode',channels:data,rate,n:2048,percent}:{action:'param',channels:data,rate,n:2048,mode,count:mode==='auto'?0:count,percent});handle(result);}catch(e){clearResult();status('エラー: '+e.message);}finally{busy=false;controls();}};
$('import').onchange=async()=>{if(busy||!$('import').files.length)return;$('audio').value='';decodedCache=null;clearResult();busy=true;controls();status('数式読込中');try{const f=$('import').files[0];if(!f||f.size>160*1024*1024)throw Error('数式ファイルが大きすぎます');const input=await C.readFormulaFile(f);const result=await run({action:'decode',model:input});if(result.missing)throw Error('数式ファイルに欠損があります');source=null;referenceKind='原音';handle(result);}catch(e){clearResult();status('エラー: '+e.message);}finally{busy=false;controls();}};
function sizeText(n){return n<1024?n+'B':(n/1024).toFixed(1)+'KB';}
$('json').onclick=async()=>{if(settingsDirty||!model||busy)return;const name='formula-'+(model.mode||'fourier')+'-'+(model.retainedPercent??100)+'pct.json',raw=new Blob([json],{type:'application/json'});if($('formulaFormat').value!=='gzip'){save(raw,name);return;}busy=true;controls();try{status('数式を圧縮中');packedJSON??=await C.compressJSON(json);save(packedJSON,name+'.gz');status('数式保存: '+sizeText(raw.size)+' → '+sizeText(packedJSON.size)+'（可逆）');}catch(e){status('エラー: '+e.message);}finally{busy=false;controls();}};
$('wav').onclick=async()=>{if(settingsDirty||!model||busy)return;const data=$('mode').value==='reference'&&source?source:restored,rate=model.sampleRate;if($('audioFormat').value!=='flac'){save(new Blob([C.wav(data,rate)],{type:'audio/wav'}),'restored.wav');return;}busy=true;controls();try{const {bytes}=await run({action:'flac',channels:data.map(x=>x.slice()),rate});save(new Blob([bytes],{type:'audio/flac'}),'restored.flac');status('音声保存: WAV '+sizeText(44+data.length*data[0].length*2)+' → FLAC '+sizeText(bytes.byteLength)+'（16bit可逆）');}catch(e){status('エラー: '+e.message);}finally{busy=false;controls();}};
$('channel').onchange=()=>render(true);$('block').onchange=seekBlock;window.addEventListener('resize',()=>render(!!model));render();controls();
