(function(root){
'use strict';
const MAX=16_000_000, FORMAT='wave-formula/1';
function fft(re,im,inverse=false){const n=re.length;for(let i=1,j=0;i<n;i++){let bit=n>>1;for(;j&bit;bit>>=1)j^=bit;j^=bit;if(i<j){[re[i],re[j]]=[re[j],re[i]];[im[i],im[j]]=[im[j],im[i]];}}for(let len=2;len<=n;len*=2){const t=(inverse?2:-2)*Math.PI/len,wr=Math.cos(t),wi=Math.sin(t);for(let i=0;i<n;i+=len){let ur=1,ui=0;for(let j=0;j<len/2;j++){const a=i+j,b=a+len/2,vr=re[b]*ur-im[b]*ui,vi=re[b]*ui+im[b]*ur;re[b]=re[a]-vr;im[b]=im[a]-vi;re[a]+=vr;im[a]+=vi;const x=ur*wr-ui*wi;ui=ur*wi+ui*wr;ur=x;}}}if(inverse)for(let i=0;i<n;i++){re[i]/=n;im[i]/=n;}}
function validN(n){return [256,512,1024,2048,4096,8192].includes(n)}
function encode(channels,rate,n,percent,progress=()=>{}){if(!validN(n)||!Number.isInteger(rate)||rate<8000||rate>96000||!channels.length||channels.length>2)throw Error('設定が無効です');const length=channels[0].length;if(!length||length*channels.length>MAX||channels.some(c=>c.length!==length))throw Error('サンプル数の上限は全チャンネル合計1600万です');const count=Math.ceil(length/n),blocks=[],keep=Math.max(1,Math.ceil((n/2+1)*percent/100));let done=0;for(const samples of channels){const row=[];for(let b=0;b<count;b++){const re=new Float64Array(n),im=new Float64Array(n);re.set(samples.subarray(b*n,(b+1)*n));fft(re,im);let terms=[];for(let k=0;k<=n/2;k++){const special=k===0||k===n/2,scale=(special?1:2)/n,a=re[k]*scale,v=special?0:-im[k]*scale;terms.push([k,a,v]);}if(keep<terms.length){terms.sort((x,y)=>(y[1]*y[1]+y[2]*y[2])-(x[1]*x[1]+x[2]*x[2]));terms=terms.slice(0,keep).sort((x,y)=>x[0]-y[0]);}row.push(terms);if(++done%12===0)progress(done/(count*channels.length));}blocks.push(row);}progress(1);return {format:FORMAT,formula:'x_b(t) = sum_k [a_k*cos(2*pi*k*t*sampleRate/blockSize) + b_k*sin(2*pi*k*t*sampleRate/blockSize)], t is seconds from the start of block b; coefficients are [k,a_k,b_k]. Blocks are concatenated, final zero padding discarded.',sampleRate:rate,blockSize:n,length,channels:blocks};}
function validate(m){if(!m||m.format!==FORMAT||!validN(m.blockSize)||!Number.isInteger(m.sampleRate)||m.sampleRate<8000||m.sampleRate>96000||!Number.isInteger(m.length)||m.length<1||!Array.isArray(m.channels)||m.channels.length<1||m.channels.length>2||m.length*m.channels.length>MAX)throw Error('対応していない数式データです');const n=m.blockSize,count=Math.ceil(m.length/n);for(const row of m.channels){if(!Array.isArray(row)||row.length!==count)throw Error('ブロック数が不正です');for(const terms of row){if(!Array.isArray(terms)||terms.length>n/2+1)throw Error('係数の数が不正です');const used=new Set;for(const t of terms){if(!Array.isArray(t)||t.length!==3||!Number.isInteger(t[0])||t[0]<0||t[0]>n/2||used.has(t[0])||!Number.isFinite(t[1])||!Number.isFinite(t[2])||Math.abs(t[1])>100||Math.abs(t[2])>100||((t[0]===0||t[0]===n/2)&&t[2]!==0))throw Error('係数に不正な値があります');used.add(t[0]);}}}return m;}
function decode(m,progress=()=>{}){validate(m);const n=m.blockSize, count=Math.ceil(m.length/n),out=[];let done=0;for(const row of m.channels){const samples=new Float32Array(m.length);for(let b=0;b<count;b++){const re=new Float64Array(n),im=new Float64Array(n);for(const [k,a,v] of row[b]){if(k===0||k===n/2)re[k]=a*n;else{re[k]=re[n-k]=a*n/2;im[k]=-v*n/2;im[n-k]=v*n/2;}}fft(re,im,true);samples.set(re.subarray(0,Math.min(n,m.length-b*n)),b*n);if(++done%12===0)progress(done/(count*m.channels.length));}out.push(samples);}progress(1);return out;}
function metric(a,b){let error=0,power=0,max=0,count=0;for(let c=0;c<a.length;c++)for(let i=0;i<a[c].length;i++){const e=a[c][i]-b[c][i];error+=e*e;power+=a[c][i]*a[c][i];max=Math.max(max,Math.abs(e));count++;}return {rms:Math.sqrt(error/count),max,snr:error===0?Infinity:power===0?-Infinity:10*Math.log10(power/error)};}
function wav(data,rate){const c=data.length,n=data[0].length,buf=new ArrayBuffer(44+n*c*2),v=new DataView(buf);const s=(at,text)=>{for(let i=0;i<text.length;i++)v.setUint8(at+i,text.charCodeAt(i));};s(0,'RIFF');v.setUint32(4,buf.byteLength-8,true);s(8,'WAVE');s(12,'fmt ');v.setUint32(16,16,true);v.setUint16(20,1,true);v.setUint16(22,c,true);v.setUint32(24,rate,true);v.setUint32(28,rate*c*2,true);v.setUint16(32,c*2,true);v.setUint16(34,16,true);s(36,'data');v.setUint32(40,n*c*2,true);let p=44;for(let i=0;i<n;i++)for(let ch=0;ch<c;ch++){const x=Math.max(-1,Math.min(1,data[ch][i]));v.setInt16(p,Math.round(x*(x<0?32768:32767)),true);p+=2;}return buf;}
// Lossless FLAC export (RFC 9639): fixed polynomial prediction and Rice residuals.
function flac(data,rate,progress=()=>{}){
 const c=data.length,n=data[0]?.length,block=4096;
 if(!n||c<1||c>2||n*c>MAX||!Number.isInteger(rate)||rate<8000||rate>96000||data.some(x=>x.length!==n))throw Error('音声データが不正です');
 const quant=x=>{x=Math.max(-1,Math.min(1,x));return Math.round(x*(x<0?32768:32767));};
 function table(bits,poly){let t=new Uint32Array(256),mask=2**bits-1;for(let i=0;i<256;i++){let v=i<<(bits-8);for(let j=0;j<8;j++)v=((v<<(1))^((v&(1<<(bits-1)))?poly:0))&mask;t[i]=v;}return t;}
 const crc8=table(8,7),crc16=table(16,0x8005);
 function crc(a,t,bits){let v=0;const mask=(1<<bits)-1;for(const x of a)v=((v<<8)^t[(v>>(bits-8))^x])&mask;return v;}
 function coded(x){if(x<128)return[x];let t=[];for(let count=1;;count++){t.unshift(128|(x&63));x>>>=6;if(x<(1<<(6-count)))return [((0xff<<(7-count))&255)|x,...t];}}
 // Select the shortest exact representation, including raw PCM for noise.
 function plan(a,bits){let same=true;for(let i=1;i<a.length;i++)if(a[i]!==a[0]){same=false;break;}if(same)return{type:0,a,bits,cost:8+bits};
  let best={type:1,a,bits,cost:8+bits*a.length};let d=Int32Array.from(a);
  for(let order=0;order<=4&&order<a.length;order++){
   let sum=0,count=a.length-order;const u=new Uint32Array(count);for(let i=order;i<a.length;i++){const v=d[i];u[i-order]=v<0?-2*v-1:2*v;sum+=u[i-order];}
   const k0=Math.max(0,Math.min(14,Math.floor(Math.log2(Math.max(1,sum/count)))));
   for(let k=Math.max(0,k0-2);k<=Math.min(14,k0+1);k++){let cost=8+order*bits+10+count*(1+k);for(let i=0;i<count;i++)cost+=u[i]>>>k;if(cost<best.cost)best={type:8+order,a,bits,cost,order,k,u};}
   for(let i=a.length-1;i>order;i--)d[i]-=d[i-1];
  }return best;
 }
 function bitsWriter(){let a=[],v=0,n=0;return {write(x,k){x>>>=0;while(k){const m=Math.min(k,8-n);v=(v<<m)|((x>>>(k-m))&((1<<m)-1));k-=m;n+=m;if(n===8){a.push(v);v=0;n=0;}}},finish(){if(n)a.push(v<<(8-n));return a;}};}
 function sub(w,p){w.write(p.type<<1,8);if(p.type===0){w.write(p.a[0],p.bits);return;}if(p.type===1){for(const x of p.a)w.write(x,p.bits);return;}for(let i=0;i<p.order;i++)w.write(p.a[i],p.bits);w.write(0,6);w.write(p.k,4);for(const x of p.u){let q=x>>>p.k;while(q>=24){w.write(0,24);q-=24;}w.write(0,q);w.write(1,1);w.write(x,p.k);}}
 let frames=[],minSize=Infinity,maxSize=0,total=42;const standardRates=[0,88200,176400,192000,8000,16000,22050,24000,32000,44100,48000,96000];let rc=standardRates.indexOf(rate),extra=[];if(rc<0){if(rate<=65535){rc=13;extra=[rate>>8,rate&255];}else if(rate%10===0){rc=14;extra=[(rate/10)>>8,(rate/10)&255];}else rc=0;}
 for(let start=0,idx=0;start<n;start+=block,idx++){
  const len=Math.min(block,n-start),a=data.map(x=>Int32Array.from(x.subarray(start,start+len),quant));
  let kind=c-1,plans=a.map(x=>plan(x,16));
  // Mid/side decorrelation reduces duplicated stereo information without loss.
  if(c===2){const mid=new Int32Array(len),side=new Int32Array(len);for(let i=0;i<len;i++){mid[i]=(a[0][i]+a[1][i])>>1;side[i]=a[0][i]-a[1][i];}const sp=plan(side,17),mp=plan(mid,16),cost=x=>x.reduce((z,p)=>z+p.cost,0);for(const [k,p] of [[8,[plans[0],sp]],[9,[sp,plans[1]]],[10,[mp,sp]]]){if(cost(p)<cost(plans)){kind=k;plans=p;}}}
  const h=[255,248,0x70|rc,(kind<<4)|8,...coded(idx),(len-1)>>8,(len-1)&255,...extra];h.push(crc(h,crc8,8));
  const w=bitsWriter();for(const p of plans)sub(w,p);let f=h.concat(w.finish());const check=crc(f,crc16,16);f.push(check>>8,check&255);const bytes=Uint8Array.from(f);frames.push(bytes);minSize=Math.min(minSize,bytes.length);maxSize=Math.max(maxSize,bytes.length);total+=bytes.length;if(idx%16===0)progress((start+len)/n);
 }
 const head=new Uint8Array(42),v=new DataView(head.buffer);head.set([102,76,97,67,128,0,0,34]);v.setUint16(8,block);v.setUint16(10,block);
 head.set([minSize>>16,(minSize>>8)&255,minSize&255,maxSize>>16,(maxSize>>8)&255,maxSize&255],12);
 v.setUint32(18,(rate<<12)|((c-1)<<9)|(15<<4));v.setUint32(22,n); // total samples < 2^32; zero MD5 means absent.
 const out=new Uint8Array(total);out.set(head);let at=head.length;for(const f of frames){out.set(f,at);at+=f.length;}progress(1);return out;
}
const FORMULA_MAX=160*1024*1024;
async function compressJSON(json){if(typeof CompressionStream==='undefined')throw Error('このブラウザは圧縮保存に未対応です');return new Response(new Blob([json]).stream().pipeThrough(new CompressionStream('gzip'))).blob();}
async function readFormulaFile(f){if(!f||f.size>FORMULA_MAX)throw Error('数式ファイルが大きすぎます');const sig=new Uint8Array(await f.slice(0,2).arrayBuffer());if(sig[0]!==31||sig[1]!==139)return JSON.parse(await f.text());if(typeof DecompressionStream==='undefined')throw Error('このブラウザは圧縮数式の読込に未対応です');
 const reader=f.stream().pipeThrough(new DecompressionStream('gzip')).getReader(),parts=[];let size=0;try{while(true){const {done,value}=await reader.read();if(done)break;size+=value.byteLength;if(size>FORMULA_MAX){await reader.cancel();throw Error('展開後の数式ファイルが大きすぎます');}parts.push(value);}}finally{reader.releaseLock();}return JSON.parse(await new Blob(parts).text());}
const api={MAX,FORMAT,fft,encode,decode,validate,metric,wav,flac,compressJSON,readFormulaFile};if(typeof module!=='undefined')module.exports=api;else root.WaveCore=api;
})(typeof self!=='undefined'?self:globalThis);
