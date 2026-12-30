(function(root){
'use strict';
const C=typeof module==='object'&&module.exports?require('./core.js'):root.WaveCore;
const FORMAT='wave-formula/3',EXACT_FORMAT='wave-formula/4',TAU=2*Math.PI;
function quant(x){x=Math.max(-1,Math.min(1,x));return Math.round(x*(x<0?32768:32767));}
function unquant(y){return y/(y<0?32768:32767);}
function rounded(x){return Number(x.toPrecision(11));}
function atomValue(a,u){const [kind,f,d,A,B]=a;if(kind==='l')return A+B*u;const th=TAU*(f*u+(kind==='c'?d*u*u/2:0)),e=kind==='d'?Math.exp(-d*u):1;return e*(A*Math.cos(th)+B*Math.sin(th));}
function evaluate(atoms,n,m=n){const p=new Float64Array(m);for(const a of atoms)for(let i=0;i<m;i++)p[i]+=atomValue(a,i/n);return p;}
function bytes64(a){if(typeof Buffer!=='undefined')return Buffer.from(a).toString('base64');let s='';for(let i=0;i<a.length;i+=8192)s+=String.fromCharCode(...a.slice(i,i+8192));return btoa(s);}
function from64(s){if(typeof Buffer!=='undefined')return Uint8Array.from(Buffer.from(s,'base64'));const a=atob(s);return Uint8Array.from(a,x=>x.charCodeAt(0));}
function put(out,x){while(x>=128){out.push((x&127)|128);x=Math.floor(x/128);}out.push(x);}
function residualEncode(q,p){const r=new Int32Array(q.length);let nonzero=false;for(let i=0;i<q.length;i++){r[i]=q[i]-quant(p[i]);nonzero||=r[i]!==0;}if(!nonzero)return '';
const enc=delta=>{const out=[delta?1:0];let prev=0,run=0;const flush=()=>{if(run){out.push(0);put(out,run);run=0;}};for(const y of r){let z=delta?y-prev:y;prev=y;if(!z){run++;continue;}flush();const fold=z<0?-2*z-1:2*z;put(out,fold+1);}flush();return bytes64(out);};const a=enc(false),b=enc(true);let best=a.length<=b.length?a:b;
if(r.every(v=>v>=-32768&&v<=32767)){const data=new Uint8Array(1+2*r.length);data[0]=2;const view=new DataView(data.buffer);for(let i=0;i<r.length;i++)view.setInt16(1+2*i,r[i],true);const z=bytes64(data);if(z.length<best.length)best=z;}return best;}
function residualDecode(s,len){const r=new Int32Array(len);if(!s)return r;if(typeof s!=='string'||s.length>len*8+16||!/^([A-Za-z0-9+/]{4})*([A-Za-z0-9+/]{2}==|[A-Za-z0-9+/]{3}=)?$/.test(s))throw Error('残差形式が不正です');const ba=from64(s);let at=1,i=0,prev=0;const delta=ba[0];if(delta===2){if(ba.length!==1+2*len)throw Error('残差の長さ不正');const view=new DataView(ba.buffer,ba.byteOffset,ba.byteLength);for(let k=0;k<len;k++)r[k]=view.getInt16(1+2*k,true);return r;}if(delta!==0&&delta!==1)throw Error('残差方式が不正');const get=()=>{let x=0,k=0;while(at<ba.length&&k<28){const b=ba[at++];x+=(b&127)*2**k;if(b<128)return x;k+=7;}throw Error('残差が途中で切れています');};while(at<ba.length&&i<len){const v=get();if(v===0){const n=get();if(n<1||n>len-i)throw Error('残差の長さ不正');for(let k=0;k<n;k++)r[i++]=delta?prev:0;}else{const x=v-1,z=x%2?-(x+1)/2:x/2;prev=delta?prev+z:z;if(Math.abs(prev)>65535)throw Error('残差値が不正');r[i++]=prev;}}if(i!==len||at!==ba.length)throw Error('残差の長さ不正');return r;}
function peak(r,offset=0,span=r.length){let n=1;while(n<span)n*=2;n=Math.max(32,n);let re=new Float64Array(n),im=new Float64Array(n);for(let i=0;i<span;i++)re[i]=(r[offset+i]||0)*(.5-.5*Math.cos(TAU*i/Math.max(1,span-1)));C.fft(re,im);let k=1,mag=i=>Math.hypot(re[i],im[i]);for(let j=2;j<=n/2;j++)if(mag(j)>mag(k))k=j;let d=0;if(k>0&&k<n/2){const a=Math.log(Math.max(1e-20,mag(k-1))),b=Math.log(Math.max(1e-20,mag(k))),c=Math.log(Math.max(1e-20,mag(k+1))),den=a-2*b+c;if(Math.abs(den)>1e-12)d=Math.max(-.5,Math.min(.5,.5*(a-c)/den));}return (k+d)*r.length/n;}
function fit(r,kind,f,d,stride=1){const n=r.length;let cc=0,ss=0,cs=0,cr=0,sr=0;for(let i=0;i<n;i+=stride){const u=i/n,th=TAU*(f*u+(kind==='c'?d*u*u/2:0)),e=kind==='d'?Math.exp(-d*u):1;const c=kind==='l'?1:e*Math.cos(th),s=kind==='l'?u:e*Math.sin(th),y=r[i];cc+=c*c;ss+=s*s;cs+=c*s;cr+=c*y;sr+=s*y;}let det=cc*ss-cs*cs,A=0,B=0;if(det>1e-12){A=(cr*ss-sr*cs)/det;B=(sr*cc-cr*cs)/det;}else if(cc>1e-12)A=cr/cc;const a=[kind,rounded(f),rounded(d),rounded(A),rounded(B)];return{a,gain:Math.max(0,A*cr+B*sr)};}
function choose(r,first){
const n=r.length,p=peak(r),stride=n>=512?4:1;let candidates=[fit(r,'l',0,0,stride)];const valid=f=>Math.max(.001,Math.min(n/2,f));
for(const x of [-.3,0,.3])candidates.push(fit(r,'s',valid(p+x),0,stride));
if(first&&n>=256){const q=Math.floor(n/4),f1=peak(r,0,q),f2=peak(r,n-q,q),d=(f2-f1)/.75,f=valid(f1-.125*d);if(Math.abs(d)>0.15&&Math.abs(d)<n/3&&f+d>0&&f+d<n/2)candidates.push(fit(r,'c',f,d,stride));let e1=0,e2=0;for(let i=0;i<q;i++){e1+=r[i]**2;e2+=r[n-q+i]**2;}const decay=Math.max(-4,Math.min(8,Math.log(Math.max(e1,1e-20)/Math.max(e2,1e-20))/.75/2));if(Math.abs(decay)>.03)candidates.push(fit(r,'d',valid(p),decay,stride));}
candidates.sort((a,b)=>b.gain-a.gain);let best=candidates[0];if(best.a[0]!=='l'){let step=.12;for(let it=0;it<4;it++){const [k,f,d]=best.a;for(const direction of [-1,1]){const b=fit(r,k,valid(f+step*direction),d,stride);if(b.gain>best.gain)best=b;}step*=.38;}}if(best.a[0]==='s'){let lo=valid(best.a[1]-.15),hi=valid(best.a[1]+.15),a,b;const g=(Math.sqrt(5)-1)/2;let x=hi-g*(hi-lo),y=lo+g*(hi-lo);a=fit(r,'s',x,0,stride);b=fit(r,'s',y,0,stride);for(let i=0;i<19;i++){if(a.gain<b.gain){lo=x;x=y;a=b;y=lo+g*(hi-lo);b=fit(r,'s',y,0,stride);}else{hi=y;y=x;b=a;x=hi-g*(hi-lo);a=fit(r,'s',x,0,stride);}}const winner=a.gain>b.gain?a:b;if(winner.gain>best.gain)best=winner;}
const[k,f,d]=best.a;return fit(r,k,f,d,1).a;
}
function energy(a){let s=0;for(const x of a)s+=x*x;return s;}
function fftAtoms(r,count){if(!count)return[];const n=r.length,re=Float64Array.from(r),im=new Float64Array(n);C.fft(re,im);const list=[];for(let k=0;k<=n/2;k++){const s=(k===0||k===n/2)?1/n:2/n,a=rounded(re[k]*s),b=(k===0||k===n/2)?0:rounded(-im[k]*s);if(a!==0||b!==0)list.push(['s',k,0,a,b]);}list.sort((a,b)=>(b[3]**2+b[4]**2)-(a[3]**2+a[4]**2));return list.slice(0,count);}
function encodeBlock(x,n,count,auto){
const y=new Float64Array(n);y.set(x);const r=Float64Array.from(y),q=Int32Array.from(x,quant),pred=new Float64Array(x.length),atoms=[];let best=null,bestSize=Infinity;const consider=()=>{const z=[atoms.map(a=>a.slice()),residualEncode(q,pred)];const s=JSON.stringify(z).length;if(s<bestSize){best=z;bestSize=s;}};if(auto)consider();
const initial=energy(r);let lastEnergy=initial;for(let i=0;i<Math.min(auto?4:count,4)&&lastEnergy>1e-15;i++){const a=choose(r,i===0),fitWave=evaluate([a],n);for(let j=0;j<n;j++)r[j]-=fitWave[j];const e=energy(r);if(e>=lastEnergy*.9999){for(let j=0;j<n;j++)r[j]+=fitWave[j];break;}atoms.push(a);for(let j=0;j<x.length;j++)pred[j]+=fitWave[j];lastEnergy=e;if(auto)consider();if(auto&&e<initial*1e-10)break;}
if(auto){return best;}
const a=atoms.concat(fftAtoms(r,Math.max(0,count-atoms.length))),b=fftAtoms(y,count);
const error=atoms=>{const p=evaluate(atoms,n,x.length);let e=0;for(let i=0;i<x.length;i++)e+=(x[i]-p[i])**2;return e;};return [error(a)<=error(b)?a:b,''];
}
// A complete real Fourier series, with coefficients only (no sample residual).
// Packed order: DC, Nyquist, Re(1), Im(1), ..., Re(N/2-1), Im(N/2-1),
// normalized by N. Float32 coefficients are verified against every PCM16
// sample, and Float64 is used only if necessary.
function packedSpectrum(re,im,n,wide=false){
 const size=wide?8:4,bytes=new Uint8Array(n*size),v=new DataView(bytes.buffer);
 const write=(i,x)=>wide?v.setFloat64(i*size,x,true):v.setFloat32(i*size,x,true);
 write(0,re[0]/n);write(1,re[n/2]/n);
 for(let k=1;k<n/2;k++){write(2*k,re[k]/n);write(2*k+1,im[k]/n);}
 return (wide?'f64:':'f32:')+bytes64(bytes);
}
function unpackSpectrum(text,n){
 const wide=text.startsWith('f64:'),size=wide?8:4,bytes=from64(text.slice(4));
 if(bytes.length!==n*size)throw Error('フーリエ係数の長さが不正です');
 const v=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength),re=new Float64Array(n),im=new Float64Array(n);
 const read=i=>{const x=wide?v.getFloat64(i*size,true):v.getFloat32(i*size,true);if(!Number.isFinite(x)||Math.abs(x)>2)throw Error('フーリエ係数が不正です');return x*n;};
 re[0]=read(0);re[n/2]=read(1);
 for(let k=1;k<n/2;k++){re[k]=re[n-k]=read(2*k);im[k]=read(2*k+1);im[n-k]=-im[k];}
 C.fft(re,im,true);return re;
}
function validPacked(a,n){
 if(typeof a!=='string'||!(/^(f32|f64):/.test(a)))return false;
 const size=a.startsWith('f64:')?8:4;
 return a.length===4+4*Math.ceil(n*size/3)&&/^[A-Za-z0-9+/]+={0,2}$/.test(a.slice(4));
}
function exactBlock(x,n,count){
 const q=Int32Array.from(x,quant),y=new Float64Array(n);for(let i=0;i<q.length;i++)y[i]=unquant(q[i]);
 const equal=p=>{for(let i=0;i<q.length;i++)if(quant(p[i])!==q[i])return false;return true;};
 // Prefer a tiny analytic equation if it is already exactly sufficient.
 const zero=energy(y)===0;if(zero)return [[],''];
 const line=[['l',0,0,rounded(x[0]),rounded(x.length>1?(x[x.length-1]-x[0])*n/(x.length-1):0)]];
 if(equal(evaluate(line,n,x.length)))return [line,''];
 const re=Float64Array.from(y),im=new Float64Array(n);C.fft(re,im);
 const atoms=[];let power=0,peakPower=0;
 for(let k=0;k<=n/2;k++){const special=k===0||k===n/2,factor=(special?1:2)/n,A=re[k]*factor,B=special?0:-im[k]*factor,p=A*A+B*B;power+=p;peakPower=Math.max(peakPower,p);if(p>0)atoms.push(['s',k,0,rounded(A),rounded(B)]);}
 atoms.sort((a,b)=>(b[3]**2+b[4]**2)-(a[3]**2+a[4]**2));
 const small=atoms.slice(0,Math.max(1,Math.min(count||4,16)));
 if(equal(evaluate(small,n,x.length)))return [small,''];
 if(peakPower>power*.96){const fit=encodeBlock(x,n,Math.min(count||4,4),false)[0];if(equal(evaluate(fit,n,x.length)))return [fit,''];}
 let packed=packedSpectrum(re,im,n);if(!equal(unpackSpectrum(packed,n))){packed=packedSpectrum(re,im,n,true);if(!equal(unpackSpectrum(packed,n)))throw Error('100%復元検証に失敗しました');}
 return [packed,''];
}
function validAtom(a,n){return Array.isArray(a)&&a.length===5&&['l','s','d','c'].includes(a[0])&&a.slice(1).every(Number.isFinite)&&a[1]>=0&&a[1]<=n/2&&Math.abs(a[2])<=n&&Math.abs(a[3])<=100&&Math.abs(a[4])<=100&&(a[0]!=='d'||Math.abs(a[2])<=8);}
function expand(m){if(!m||![FORMAT,EXACT_FORMAT].includes(m.format)||m.format===EXACT_FORMAT&&m.retainedPercent!==100||![256,512,1024,2048,4096,8192].includes(m.blockSize)||!Number.isInteger(m.sampleRate)||m.sampleRate<8000||m.sampleRate>96000||!Number.isInteger(m.length)||m.length<1||!Array.isArray(m.channels)||m.channels.length<1||m.channels.length>2||m.length*m.channels.length>C.MAX)throw Error('適応数式データが不正です');const n=m.blockSize,total=Math.ceil(m.length/n);
let rows=m.channels;if(rows.some(a=>!Array.isArray(a)||a.length!==total))throw Error('区間数が不正です');
if(m.dictionary){if(!Array.isArray(m.dictionary)||m.dictionary.length>total*rows.length)throw Error('辞書不正');rows=rows.map(row=>row.map(i=>{if(i===null)return null;if(!Number.isInteger(i)||i<0||i>=m.dictionary.length)throw Error('辞書参照不正');return m.dictionary[i];}));}
let missing=0;for(const row of rows)for(const block of row){if(block===null){missing++;continue;}if(!Array.isArray(block)||block.length!==2||!(Array.isArray(block[0])&&block[0].length<=n/2+1&&block[0].every(a=>validAtom(a,n))||m.format===EXACT_FORMAT&&validPacked(block[0],n)))throw Error('数式成分が不正です');if(block[1]===null)missing++;else if(typeof block[1]!=='string'||m.format===EXACT_FORMAT&&block[1]!=='')throw Error('残差形式不正');}
return{model:{format:m.format,formula:m.format===EXACT_FORMAT?'u = local sample / N; x(u) = DC + Nyquist cos(πNu) + Σ 2[Re(k)cos(2πku) - Im(k)sin(2πku)]; f32/f64 packed normalized Fourier coefficients, little-endian [DC, Nyquist, Re1, Im1, ...]; no residual; round to PCM16. For manual mode groupCount divides the frequency components into contiguous groups of equal index ranges, each one summed formula; no coefficients omitted. Analytic atoms [type,f,d,A,B] as in wave-formula/3.':'u = local sample / N; atom [type,f,d,A,B]: s=A cos(2πfu)+B sin(2πfu); c uses f*u+d*u²/2; d uses exp(-d*u)*sin/cos; l=A+B*u; r=PCM16 prediction residual (base64 varint).',sampleRate:m.sampleRate,blockSize:n,length:m.length,channels:rows,mode:m.mode==='auto'?'auto':m.mode==='fourier'?'fourier':'manual',...(m.format===EXACT_FORMAT&&m.mode==='manual'&&Number.isInteger(m.groupCount)&&m.groupCount>=1&&m.groupCount<=n/2+1?{groupCount:m.groupCount}:{}),...(Number.isInteger(m.retainedPercent)&&m.retainedPercent>=1&&m.retainedPercent<=100?{retainedPercent:m.retainedPercent}:{}),...(m.recovery&&Number.isInteger(m.recovery.blocks)&&Number.isInteger(m.recovery.coefficients)&&Number.isInteger(m.recovery.inferred)?{recovery:{blocks:m.recovery.blocks,coefficients:m.recovery.coefficients,inferred:m.recovery.inferred,method:'estimated'}}:{})},missing};}
// The requested count is the upper limit at 100%; retention also reduces
// coefficient precision, so even a single retained atom can get smaller.
function reducePrecision(atoms,percent){
 if(percent===100)return atoms;
 const digits=1+Math.floor(10*percent/100),freqDigits=1+Math.floor(7*percent/100);
 const amp=x=>Number(x.toPrecision(digits)),freq=x=>Number(x.toFixed(freqDigits));
 return atoms.map(([kind,f,d,A,B])=>[kind,freq(f),freq(d),amp(A),amp(B)]).filter(a=>a[3]!==0||a[4]!==0);
}
function encode(channels,rate,n,mode,count,progress=()=>{},percent=100){if(![2048].includes(n)||!Number.isInteger(rate)||channels.length<1||channels.length>2||!channels[0].length||channels[0].length*channels.length>C.MAX||channels.some(a=>a.length!==channels[0].length))throw Error('入力上限を超えました');if(!Number.isInteger(percent)||percent<1||percent>100)throw Error('保存率は1〜100%');if(!['auto','manual','fourier'].includes(mode)||mode==='manual'&&(!Number.isInteger(count)||count<1||count>n/2+1))throw Error('数式設定が不正です');const length=channels[0].length,total=Math.ceil(length/n),rows=[],auto=mode==='auto',limit=auto?0:Math.max(1,Math.ceil(count*percent/100));let done=0;for(const x of channels){const row=[];for(let i=0;i<total;i++){const part=x.subarray(i*n,Math.min(x.length,(i+1)*n));if(percent===100){row.push(exactBlock(part,n,count));if(++done%8===0)progress(done/(total*channels.length));continue;}const best=encodeBlock(part,n,limit,auto);
if(auto&&percent<100){
  // Budget against the actual lossless block size. Do not keep its exact
  // residual at lower retention: otherwise noisy material stays PCM-sized.
  const budget=Math.max(8,Math.floor(JSON.stringify(best).length*percent/100)),y=new Float64Array(n);y.set(part);
  const fit=best[0],terms=fftAtoms(y,n/2+1),within=(terms)=>{const a=[];let size=7;for(const t of terms){const extra=JSON.stringify(t).length+(a.length?1:0);if(size+extra>budget)break;a.push(t);size+=extra;}return a;};
  const candidates=[within(terms),within(fit)];
  // Minimal single coefficient for very small nonzero blocks.
  if(!candidates.some(a=>a.length)&&terms.length&&energy(y)>1e-15)candidates.push([terms[0]]);
  const error=a=>{const p=evaluate(a,n,part.length);let e=0;for(let j=0;j<part.length;j++)e+=(part[j]-p[j])**2;return e;};
  const chosen=candidates.reduce((a,b)=>error(b)<error(a)?b:a);
  row.push([chosen,'']);
}else row.push(auto?best:[reducePrecision(best[0],percent),'']);if(++done%8===0)progress(done/(total*channels.length));}rows.push(row);}progress(1);return expand({format:percent===100?EXACT_FORMAT:FORMAT,sampleRate:rate,blockSize:n,length,channels:rows,mode,retainedPercent:percent,...(percent===100&&mode==='manual'?{groupCount:count}:{})}).model;}
function decode(m,progress=()=>{},allowMissing=false){const v=expand(m);if(v.missing&&!allowMissing)throw Error('欠損があります');m=v.model;const n=m.blockSize,total=Math.ceil(m.length/n);let done=0;return m.channels.map(row=>{const y=new Float32Array(m.length);for(let i=0;i<total;i++){const block=row[i]||[[],''],len=Math.min(n,m.length-i*n),x=typeof block[0]==='string'?unpackSpectrum(block[0],n):evaluate(block[0],n,len),r=residualDecode(block[1]||'',len);for(let k=0;k<len;k++){const z=quant(x[k])+r[k];if(z< -32768||z>32767)throw Error('残差の復元値が範囲外です');y[i*n+k]=m.format===EXACT_FORMAT||m.mode==='auto'||block[1]?unquant(z):x[k];}if(++done%16===0)progress(done/(total*m.channels.length));}progress(1);return y;});}
function optimize(m){m=expand(m).model;const dict=[],seen=new Map,rows=m.channels.map(row=>row.map(b=>{const key=JSON.stringify(b);let i=seen.get(key);if(i===undefined){i=dict.length;dict.push(b);seen.set(key,i);}return i;})),p={...m,channels:rows,dictionary:dict};const a=JSON.stringify(m),b=JSON.stringify(p);return{json:a.length<=b.length?a:b};}
const api={FORMAT,EXACT_FORMAT,quant,unquant,encode,decode,expand,optimize,evaluate};if(typeof module==='object'&&module.exports)module.exports=api;else root.WaveParam=api;
})(typeof self!=='undefined'?self:globalThis);
