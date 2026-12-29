(function(root){
'use strict';
const C=typeof module==='object'&&module.exports?require('./core.js'):root.WaveCore;
const PACKED='wave-formula/2';
function expand(m){
if(!m||!['wave-formula/1',PACKED].includes(m.format)||![256,512,1024,2048,4096,8192].includes(m.blockSize)||!Number.isInteger(m.sampleRate)||m.sampleRate<8000||m.sampleRate>96000||!Number.isInteger(m.length)||m.length<1||!Array.isArray(m.channels)||m.channels.length<1||m.channels.length>2||m.length*m.channels.length>C.MAX)throw Error('数式形式が不正です');
const count=Math.ceil(m.length/m.blockSize);
let rows=m.channels;if(rows.some(r=>!Array.isArray(r)||r.length!==count))throw Error('区間数が不正です。欠損した区間は null で指定してください。');
if(m.format===PACKED){if(!Array.isArray(m.dictionary)||m.dictionary.length>count*rows.length)throw Error('辞書形式が不正です');rows=rows.map(row=>row.map(i=>{if(i===null)return null;if(!Number.isInteger(i)||i<0||i>=m.dictionary.length)throw Error('数式辞書の参照が不正です');return m.dictionary[i];}));}
const out={format:C.FORMAT,formula:typeof m.formula==='string'?m.formula.slice(0,2048):'x_b(t) = Σ [a cos(2πk f_s t/N) + b sin(2πk f_s t/N)]',sampleRate:m.sampleRate,blockSize:m.blockSize,length:m.length,channels:rows};
if(Number.isFinite(m.retainedPercent)&&m.retainedPercent>=1&&m.retainedPercent<=100)out.retainedPercent=m.retainedPercent;
if(m.recovery&&Number.isInteger(m.recovery.blocks)&&Number.isInteger(m.recovery.coefficients)&&Number.isInteger(m.recovery.inferred))out.recovery={blocks:m.recovery.blocks,coefficients:m.recovery.coefficients,inferred:m.recovery.inferred,method:'estimated'};
return out;
}
function validateLoose(input){let m=expand(input),n=m.blockSize,missing=0;for(const row of m.channels)for(const terms of row){if(terms===null){missing++;continue;}if(!Array.isArray(terms)||terms.length>n/2+1)throw Error('係数の数が不正です');const seen=new Set;for(const t of terms){if(!Array.isArray(t)||t.length!==3||!Number.isInteger(t[0])||t[0]<0||t[0]>n/2||seen.has(t[0]))throw Error('周波数番号が不明または重複しています');seen.add(t[0]);for(let i=1;i<=2;i++){const v=t[i];if(v===null)missing++;else if(!Number.isFinite(v)||Math.abs(v)>100)throw Error('係数に不正な値があります');}if((t[0]===0||t[0]===n/2)&&t[2]!==0&&t[2]!==null)throw Error('直流またはナイキスト成分が不正です');}}return{model:m,missing};}
function baseline(raw){const{model:m}=validateLoose(raw);m.channels=m.channels.map(row=>row.map(t=>t===null?[]:t.map(([k,a,b])=>[k,a??0,b??0])));return C.validate(m);}
function repair(raw){
const{model:m,missing}=validateLoose(raw);let blocks=0,coefficients=0,inferred=0,zero=0;const cap=m.blockSize/2;
m.channels=m.channels.map(row=>{
 const maps=row.map(t=>t===null?null:new Map(t.map(v=>[v[0],v]))),good=maps.map(x=>x!==null&&[...x.values()].every(t=>t[1]!==null&&t[2]!==null));
 let last=-1,left=Array(row.length),right=Array(row.length);for(let i=0;i<row.length;i++){left[i]=last;if(good[i])last=i;}last=-1;for(let i=row.length-1;i>=0;i--){right[i]=last;if(good[i])last=i;}
 const value=(idx,k,c)=>idx<0?null:maps[idx].get(k)?.[c]??0;
 function interp(i,k,c){if(c===2&&(k===0||k===cap))return 0;const p=left[i],q=right[i],a=value(p,k,c),b=value(q,k,c);if(a===null&&b===null){zero++;return 0;}if(a===null)return b;if(b===null)return a;return a+(b-a)*(i-p)/(q-p);}
 return row.map((terms,i)=>{
 if(terms===null){blocks++;if(left[i]<0&&right[i]<0)throw Error('参照できる完全な区間がなく、補完できません。');let bins=new Set;for(const j of [left[i],right[i]])if(j>=0)for(const k of maps[j].keys())bins.add(k);return [...bins].sort((a,b)=>a-b).map(k=>[k,interp(i,k,1),interp(i,k,2)]).filter(t=>t[1]!==0||t[2]!==0);}
 let out=terms.map(([k,a,b])=>{if(a===null)coefficients++;if(b===null)coefficients++;return[k,a===null?interp(i,k,1):a,b===null?interp(i,k,2):b];});
 // Unmarked omissions are only estimated if both immediate neighbours retained that bin.
 // Never alter any known coefficient; do not infer from a previously estimated block.
 if(!missing&&m.retainedPercent!==100&&i>0&&i+1<row.length&&good[i-1]&&good[i+1]){
   const prev=maps[i-1],next=maps[i+1],cur=maps[i];for(const[k,l]of prev){if(cur.has(k)||!next.has(k))continue;const r=next.get(k),la=Math.hypot(l[1],l[2]),ra=Math.hypot(r[1],r[2]);if(la<1e-5||ra<1e-5||Math.min(la,ra)/Math.max(la,ra)<0.5)continue;const a=(l[1]+r[1])/2,b=(l[2]+r[2])/2;if(Math.hypot(a,b)<Math.min(la,ra)*0.35)continue;out.push([k,a,b]);inferred++;}
 }
 return out.sort((a,b)=>a[0]-b[0]);
 });
});
m.recovery={blocks,coefficients,inferred,method:'estimated'};
return{model:C.validate(m),blocks,coefficients,inferred,zero};
}
function optimize(raw){
const m=C.validate(expand(raw));let erased=0,seen=new Map,dict=[],rows=m.channels.map(row=>row.map(block=>{const t=block.filter(x=>{if(x[1]===0&&x[2]===0){erased++;return false;}return true;}).sort((a,b)=>a[0]-b[0]);const key=JSON.stringify(t);let i=seen.get(key);if(i===undefined){i=dict.length;seen.set(key,i);dict.push(t);}return i;}));
const packed={format:PACKED,formula:m.formula,sampleRate:m.sampleRate,blockSize:m.blockSize,length:m.length,channels:rows,dictionary:dict};
if(m.retainedPercent!==undefined)packed.retainedPercent=m.retainedPercent;if(m.recovery)packed.recovery=m.recovery;
const v1={...m,channels:rows.map(row=>row.map(i=>dict[i]))},a=JSON.stringify(v1),b=JSON.stringify(packed),original=JSON.stringify(m);
const json=[original,a,b].sort((x,y)=>x.length-y.length)[0];return{json,erased,repeated:rows.flat().length-dict.length};
}
const api={expand,validateLoose,baseline,repair,optimize};if(typeof module==='object'&&module.exports)module.exports=api;else root.WaveCodec=api;
})(typeof self!=='undefined'?self:globalThis);
