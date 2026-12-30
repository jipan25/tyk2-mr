async () => {
 const lines=(await (await fetch("filelist.txt",{credentials:"omit"})).text()).trim().split("\n").filter(x=>x.includes(".gtf.gz"));
 const tasks=lines.map(line=>line.split("\t"));
 window.gtf=window.gtf||{};
 const worker=async()=>{
   while(tasks.length){
     const [,name,,size]=tasks.shift();
     if(window.gtf[name]?.exons)continue;
     const url="/geo/samples/GSM6108nnn/"+name.split("_")[0]+"/suppl/"+name;
     try{
       const chunks=[];
       for(let start=0;start<+size;start+=500000){
          const end=Math.min(+size-1,start+499999);
          const r=await fetch(url,{headers:{Range:"bytes="+start+"-"+end},credentials:"omit",signal:AbortSignal.timeout(45000)});
          if(r.status!==206||!r.headers.get("Content-Range").startsWith("bytes "+start+"-"+end+"/"))throw Error("range");
          chunks.push(await r.arrayBuffer());
       }
       let data=await new Blob(chunks).arrayBuffer();
       if(data.byteLength!==+size)throw Error("size");
       const sha256=Array.from(new Uint8Array(await crypto.subtle.digest("SHA-256",data)),x=>x.toString(16).padStart(2,"0")).join("");
       let rows=(await new Response(new Blob([data]).stream().pipeThrough(new DecompressionStream("gzip"))).text()).split("\n"),exons={},near=0;
       for(let l of rows){
         if(!/^(chr)?19\t/.test(l))continue;
         const f=l.split("\t");
         if(f[2]!=="exon")continue;
         if(+f[3]<11380572&&+f[4]>9350529)near++;
         if(f[6]!=="-"||+f[3]>10380572||+f[4]<10350529)continue;
         const t=f[8].match(/transcript_id "([^"]+)"/)[1];
         (exons[t]??=[]).push([+f[3],+f[4]]);
       }
       window.gtf[name]={file:name,url,sha256,exons,near};
     }catch(e){window.gtf[name]={error:String(e)}}
   }
 };
 await Promise.all([worker(),worker()]);return true;
}
