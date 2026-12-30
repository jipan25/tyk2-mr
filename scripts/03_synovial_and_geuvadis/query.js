// Public EBI origin only. Fetch the TBI and only the BGZF blocks needed for a point query.
if (location.origin !== 'https://ftp.ebi.ac.uk') throw Error('Unexpected origin');
window.qtlRecords = window.qtlRecords || {};
window.getQtl = async function getQtl(key, url, pos=10352442) {
  if (!url.startsWith(location.origin+'/pub/databases/spot/eQTL/sumstats/')) throw Error('Invalid URL');
  const stamp = new Date().toISOString();
  const read = async (name, a, b) => {
    const res = await fetch(name,{headers:a===undefined ? {}:{Range:'bytes='+a+'-'+b},signal:AbortSignal.timeout(45000)});
    if (res.status !== (a===undefined ? 200 : 206) || Number(res.headers.get('Content-Length'))>24000000) {
      await res.body.cancel(); throw Error('HTTP '+res.status+' or file too large');
    }
    const data = new Uint8Array(await res.arrayBuffer());
    if(a!==undefined && !res.headers.get('Content-Range').startsWith('bytes '+a+'-'))throw Error('range mismatch');
    return data;
  };
  async function inflate(data) {
    const stream = new Blob([data]).stream().pipeThrough(new DecompressionStream('gzip'));
    return new Uint8Array(await new Response(stream).arrayBuffer());
  }
  async function blocks(data) {
    const out=[];
    for(let i=0;i+18<=data.length;){
      if(data[i]!==31||data[i+1]!==139)throw Error('invalid block');
      let n=data[i+16]+256*data[i+17]+1;
      if(i+n>data.length)break;
      out.push([i,await inflate(data.slice(i,i+n))]);
      i+=n;
    }
    return out;
  }
  const dec = new TextDecoder();
  const index=await read(url+'.tbi');
  const parts=await blocks(index);
  const tbi=new Uint8Array(await new Blob(parts.map(p=>p[1])).arrayBuffer());
  const dv=new DataView(tbi.buffer);
  let offset=0;
  const int=()=>{offset+=4;return dv.getInt32(offset-4,true)};
  const vo=()=>{offset+=8;return Number(dv.getBigUint64(offset-8,true))};
  if (int()!==0x01494254) throw Error('not TBI');
  const [nr,fmt,seq,begin,end,meta,skip,nbytes]=Array.from({length:8},int);
  if (fmt!==0||seq!==2||begin!==3||end!==3) throw Error('not one-based point records');
  const refs=dec.decode(tbi.slice(offset,offset+nbytes)).split('\0');
  offset+=nbytes;
  const chunks=[];
  for(let ref=0;ref<nr;ref++){
    const bins=int();
    for(let j=0;j<bins;j++){
      const id=int(),count=int();
      if(refs[ref]!=='19'||id!==4681+Math.floor((pos-1)/16384)){offset+=count*16;continue}
      for(let k=0;k<count;k++)chunks.push([vo(),vo()]);
    }
    const n=int();offset+=8*n;
  }
  if(!chunks.length)throw Error('no point bin');
  const header=dec.decode((await blocks(await read(url,0,65535)))[0][1]).split('\n')[0];
  if (!header.startsWith('molecular_trait_id'))throw Error('bad header');
  const result=[];
  let min=Infinity,max=-1,scanned=0;
  for(const [start,stop] of chunks){
    const a=Math.floor(start/65536), b=Math.floor(stop/65536);
    if(b-a>20000000)throw Error('excessive span');
    const bs=await blocks(await read(url,a,b+65535));
    const seg=[];
    let reached=false;
    for(const [i,raw] of bs){
      seg.push(raw.slice(i===0?start%65536:0, a+i===b ? stop%65536 : raw.length));
      if(a+i===b){reached=true;break}
    }
    if(!reached)throw Error('truncated range');
    const text=await new Blob(seg).text();
    for(const line of text.trimEnd().split('\n')){
      const fs=line.split('\t');
      if(fs[1]!=='19')continue;
      const coord=Number(fs[2]);min=Math.min(min,coord);max=Math.max(max,coord);scanned++;
      if(coord===pos)result.push(line);
    }
  }
  return {key,url,stamp,pos,header,chunks,min,max,scanned,result};
};
window.queryBatch = async function(items) {
  for (const [key,url] of Object.entries(items)){
    if(window.qtlRecords[key]?.result)continue;
    try{window.qtlRecords[key]=await window.getQtl(key,url)}
    catch(e){window.qtlRecords[key]={url,error:String(e)}}
    await new Promise(r=>setTimeout(r,1500));
  }
};
"ready"
