importScripts('core.js?v=13r3','codec.js?v=13r3','param.js?v=13r3');
self.onmessage=({data:d})=>{try{
const p=value=>postMessage({type:'progress',value});let model,restored,json,repaired=0;
if(d.action==='flac'){const bytes=WaveCore.flac(d.channels,d.rate,p);postMessage({type:'result',bytes},[bytes.buffer]);return;}
if(d.action==='param'||d.action==='encode'&&d.percent===100){
 model=WaveParam.encode(d.channels,d.rate,d.n,d.mode||'fourier',d.count||0,v=>p(v*.8),d.percent??100);
 restored=WaveParam.decode(model,v=>p(.8+v*.2));json=WaveParam.optimize(model).json;
}else if(d.action==='encode'){
 model=WaveCore.encode(d.channels,d.rate,d.n,d.percent,v=>p(v*.75));model.retainedPercent=d.percent;
 restored=WaveCore.decode(model,v=>p(.75+v*.25));json=WaveCodec.optimize(model).json;
}else if(d.action==='decode'&&[WaveParam.FORMAT,WaveParam.EXACT_FORMAT].includes(d.model?.format)){
 const result=WaveParam.expand(d.model);model=result.model;repaired=result.missing;
 if(repaired){
  const hasMissingBlocks=model.channels.some(row=>row.some(b=>b===null));
  if(hasMissingBlocks){
   const before=WaveParam.decode(model,()=>{},true),n=model.blockSize;
   const converted={format:WaveCore.FORMAT,formula:'recovered Fourier blocks',sampleRate:model.sampleRate,blockSize:n,length:model.length,channels:model.channels.map((row,c)=>row.map((b,i)=>b===null?null:WaveCore.encode([before[c].slice(i*n,Math.min(model.length,(i+1)*n))],model.sampleRate,n,100).channels[0][0]))};
   model=WaveCodec.repair(converted).model;restored=WaveCore.decode(model,p);json=WaveCodec.optimize(model).json;
  }else{
   model.channels=model.channels.map(row=>row.map(b=>[b[0],b[1]??'']));model.recovery={blocks:0,coefficients:repaired,inferred:0,method:'estimated'};restored=WaveParam.decode(model,p);json=WaveParam.optimize(model).json;
  }
 }else{restored=WaveParam.decode(model,p);json=WaveParam.optimize(model).json;}
}else if(d.action==='decode'){
 const result=WaveCodec.validateLoose(d.model);repaired=result.missing;
 model=repaired?WaveCodec.repair(result.model).model:WaveCore.validate(result.model);restored=WaveCore.decode(model,p);json=WaveCodec.optimize(model).json;
}else throw Error('未対応の操作です');
postMessage({type:'result',model,restored,json,repaired},restored.map(x=>x.buffer));
}catch(e){postMessage({type:'error',message:e.message});}};
