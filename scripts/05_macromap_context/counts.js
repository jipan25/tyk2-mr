// The identifiers stay in memory. Only return aggregate counts and alignment diagnostics.
async () => {
 const one=async (c,cluster)=>{
   const url="phenotype_tables/"+c+"_perind.counts.txt";
   let size;
   const read=async(a,z)=>{
      const r=await fetch(url,{headers:{Range:"bytes="+a+"-"+z},credentials:"omit",signal:AbortSignal.timeout(50000)});
      if(r.status!==206||!r.headers.get("content-range").startsWith("bytes "+a+"-"+z+"/"))throw Error(c+" "+r.status);
      size=+r.headers.get("content-range").split("/")[1];
      return (await r.text()).split("\n").slice(a?1:0,-1).map(x=>x.trim().split(/\s+/));
   };
   const header=(await read(0,15999))[0].slice(1);
   if(header.length!==new Set(header).size)throw Error("nonunique header");
   let a=0,z=size-1,mid;
   const id=r=>+r[0].split("clu_")[1].split("_")[0];
   for(let step=0;step<14;step++){
     mid=Math.floor((a+z)/2);
     const sample=await read(mid,mid+13999);
     let k=id(sample[0]);
     if(k===cluster||z-a<100000)break;
     if(k<cluster)a=mid;else z=mid;
   }
   const rows=await read(mid-155000,mid+155000);
   const sub=rows.filter(r=>id(r)===cluster);
   if(!sub.length||id(rows[0])>=cluster||id(rows.at(-1))<=cluster)throw Error(c+" bounds "+mid);
   const target=sub.find(r=>r[0].includes("19:10350968:10352434:"));
   const inclusion=sub.find(r=>r[0].includes("19:10351162:10352434:"));
   if(!target||!inclusion||!sub.every(r=>r.length===header.length+1))throw Error("target");
   const values=header.map((h,i)=>{
     const [skip,total]=target[i+1].split("/").map(Number);
     const inc=+inclusion[i+1].split("/")[0];
     const sum=sub.reduce((s,r)=>s+Number(r[i+1].split("/")[0]),0);
     if(sum!==total||!Number.isFinite(inc))throw Error("denominator");
     return {h,skip,inc,total};
   });
   const stats=vs=>({n:vs.length,any:vs.filter(v=>v.skip>0).length,two:vs.filter(v=>v.skip>=2).length,five:vs.filter(v=>v.skip>=5).length,depth20:vs.filter(v=>v.inc>0&&v.inc+v.skip>=20).length,reads:vs.reduce((s,v)=>s+v.skip,0),total:vs.reduce((s,v)=>s+v.total,0)});
   return {values,report:{c,url,mid,cluster,keys:sub.map(r=>r[0]),stats:stats(values)}};
 };
 const [a,b]=await Promise.all([one("Ctrl_24",13401),one("sLPS_24",12983)]);
 const pairs=a.values.map(v=>[v,b.values.find(w=>w.h===v.h)]).filter(p=>p[1]);
 const eligible=pairs.filter(p=>p.every(v=>v.inc>0&&v.skip+v.inc>=20));
 const pairStats=ps=>{
   const bins=[0,0,0,0];
   for(const [v,w] of ps)bins[(v.skip>0?2:0)+(w.skip>0?1:0)]++;
   const means=[0,1].map(j=>{
     const vs=ps.map(p=>p[j]);
     const mean=f=>100*vs.reduce((s,v)=>s+f(v),0)/vs.length;
     return {six_junction_pct:mean(v=>v.skip/v.total),two_junction_pct:mean(v=>v.skip/(v.skip+v.inc))};
   });
   return {neither:bins[0],stimOnly:bins[1],controlOnly:bins[2],both:bins[3],means};
 };
 return {control:a.report,stim:b.report,exactHeaderPairs:pairs.length,both20:eligible.length,depthMatched:pairStats(eligible)};
}
