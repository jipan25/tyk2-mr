// Run on the public MacroMap FTP index only. No sample or login data.
async (condition, radius) => {
  const base = "https://ftp.sanger.ac.uk/pub/project/humgen/summary_statistics/macromap_sqtl/FTP/sqtl_summary_statistics/";
  const url = base+condition+"/"+condition+".chr19.gz";
  const center = 10352442;
  const digest = async b => Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256", b)), x=>x.toString(16).padStart(2,"0")).join("");
  const inflate = async b => new Response(new Blob([b]).stream().pipeThrough(new DecompressionStream("gzip"))).arrayBuffer();
  const request = async (uri, start, end) => {
    const headers = start===undefined ? {} : {Range:"bytes="+start+"-"+end};
    const r = await fetch(uri,{headers,credentials:"omit",signal:AbortSignal.timeout(110000)});
    if(start===undefined ? !r.ok : (r.status!==206 || !r.headers.get("content-range").startsWith("bytes "+start+"-"+end+"/"))) {
      await r.body.cancel(); throw Error("unexpected HTTP "+r.status);
    }
    const b = await r.arrayBuffer();
    if(start!==undefined && b.byteLength!==end-start+1)throw Error("short");
    return b;
  };
  // TBI linear index, 16 kb bins. The inclusive query is padded with a complete BGZF block.
  const index = await request(url+".tbi");
  const unzip = async function*(b) {
    const view = new DataView(b);
    for(let i=0;i+18<=b.byteLength;) {
      if(view.getUint16(i)!==0x1f8b)throw Error("invalid BGZF");
      let n = view.getUint16(i+16,true)+1;
      if(i+n>b.byteLength)break;
      yield new Uint8Array(await inflate(b.slice(i,i+n)));
      i+=n;
    }
  };
  const buffers=[];
  for await(const b of unzip(index))buffers.push(b);
  const t = new DataView(await new Blob(buffers).arrayBuffer());
  const u = i=>t.getUint32(i,true);
  if(u(4)!==1 || u(12)!==11 || u(16)!==12 || u(20)!==13)throw Error("index mismatch");
  let i=36+u(32), count=u(i);i+=4;
  for(let j=0;j<count;j++)i+=8+16*u(i+4);
  const pos = v=>Number(t.getBigUint64(i+4+8*Math.floor(v/16384),true)>>16n);
  const left=pos(center-radius), right=pos(center+radius+16384)+65535;
  const blocks=[], dec=new TextDecoder();
  let rem="",lo=Infinity,hi=0,lines=0;
  const target=[], local=[];
  const parts=[];
  for(let start=left;start<=right;start+=1500000) {
    const end=Math.min(right,start+1499999);
    let part;
    try{part=await request(url,start,end);}
    catch(err){
      const chunks=[];
      for(let j=start;j<=end;j+=350000)chunks.push(await request(url,j,Math.min(j+349999,end)));
      part=await new Blob(chunks).arrayBuffer();
    }
    parts.push(part);
    blocks.push([start,end,await digest(part)]);
  }
  const all=await new Blob(parts).arrayBuffer();
  for await(const b of unzip(all)) {
    const rows=(rem+dec.decode(b)).split("\n");
    rem=rows.pop();
    for(const line of rows) {
      if(!line.startsWith("ENSG"))continue;
      const r=line.split("\t");
      if(r.length!==20 || r[10]!=="chr19")continue;
      const p=Number(r[11]);
      lo=Math.min(lo,p);hi=Math.max(hi,p);
      if(Math.abs(p-center)>radius)continue;
      lines++;
      if(!r[0].startsWith("ENSG00000105397."))continue;
      if(p===center && r[9]==="rs34536443")local.push(r);
      if(r[5].startsWith("19:10350968:10352434:"))target.push([r[9],p,r[13],r[15],r[16],r[18],r[19]]);
    }
  }
  if(lo>=center-radius || hi<=center+radius)throw Error("incomplete bracket "+lo+" "+hi);
  return {condition,url,radius,blocks,indexHash:await digest(index),lo,hi,lines,local,target};
}
