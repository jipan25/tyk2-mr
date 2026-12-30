"""Read coordinate-sorted ENCODE public BAM slices by BGZF offsets. Do not export sequences or IDs."""
from pathlib import Path
import io,gzip,struct,subprocess,json,re,time,sys,hashlib,concurrent.futures
from collections import Counter
import pysam
root=Path(__file__).resolve().parent
files={x["accession"]:x for x in json.loads((root/"encode.json").read_text())["files"]}
def analyze(acc):
    d=files[acc];url=d["cloud_metadata"]["url"]
    N=d["file_size"]
    def fetch(a,z):
        f=root/(acc+"."+str(a)+"-"+str(z)+".bgz")
        if not f.exists():
            b=b""
            for j in range(5):
                r=subprocess.run(["curl","-fsSL","--max-time","28","--range",f"{a+len(b)}-{z}","--max-filesize",str(z-a+1),url],stdout=subprocess.PIPE)
                b+=r.stdout
                if len(b)==z-a+1:
                    f.write_bytes(b);break
                time.sleep(1)
        return f.read_bytes()
    def trim(b):
        k=b.find(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC")
        if k<0:k=b.find(b"\x1f\x8b\x08\x04")
        assert k>=0
        start=k
        while k+18<=len(b):
            n=struct.unpack_from("<H",b,k+16)[0]+1
            if k+n>len(b):break
            assert n>=28 and b[k:k+4]==b"\x1f\x8b\x08\x04"
            k+=n
        return b[start:k]
    head=trim(fetch(0,139999))
    raw=gzip.decompress(head)
    assert raw[:4]==b"BAM\x01"
    print(acc,raw[:110],flush=True)
    (root/(acc+".head.bam")).write_bytes(head)
    with pysam.AlignmentFile(root/(acc+".head.bam"),"rb",ignore_truncation=True) as hh:
        print(acc,list(hh.references[:6]),[(x.reference_id,x.reference_start) for _,x in zip(range(3),hh)],flush=True)
    if b"SO:coordinate" not in raw[:200]:return
    def blocks(a,z):
        b=trim(fetch(a,z))
        tmp=root/(acc+".tmp.bam")
        tmp.write_bytes(head+b+bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000"))
        with pysam.AlignmentFile(tmp,"rb") as f:
            f.seek(len(head)<<16)
            tid=f.get_tid("chr19")
            assert tid>0
            for x in f:
                # Only use verified within-chromosome search brackets, never infer inter-chromosome order.
                chrom=x.reference_name or "~"
                yield (int(chrom>"chr19")-int(chrom<"chr19"),x)
    a,z={"ENCFF648NAR":(237219622,242491169)}[acc]
    for off in [a,z]:
        c0,x0=next(blocks(off,off+155000))
        assert c0==0 and (x0.reference_start<10352442)==(off==a)
    for _ in range(18):
        mid=(a+z)//2
        first,x=next(blocks(mid,mid+155000))
        assert first==0
        if first==0 and abs(x.reference_start-10352442)<15000:break
        if z-a<130000:break
        if (first,x.reference_start)<(0,10352442):a=mid
        else:z=mid
    left=mid-600000;right=mid+600000
    print(acc,left,right,flush=True)
    loci=[];seen=set();hits=Counter()
    for chrom,x in blocks(left,right):
        loci.append((chrom,x.reference_start))
        if chrom or x.reference_start>10380572 or x.reference_end<10350529:continue
        if x.flag & (4+256+512+1024+2048) or x.mapping_quality<20 or not x.is_reverse or x.query_name in seen:continue
        seen.add(x.query_name)
        hits["local"]+=1
        pos=x.reference_start;junc=[]
        for j,(op,l) in enumerate(x.cigartuples):
            if op==3 and 0<j<len(x.cigartuples)-1:
                before=x.cigartuples[j-1];after=x.cigartuples[j+1]
                if before[0] in [0,7,8] and after[0] in [0,7,8] and min(before[1],after[1])>=8:
                    junc.append((pos,pos+l+1))
            if op in [0,2,3,7,8]:pos+=l
        for label,pair in [("A",(10350968,10352434)),("inc23",(10351162,10352434)),("inc25",(10350968,10351052)),("B",(10352551,10352926))]:
            if pair in junc:hits[label]+=1
        if (10350968,10352434) in junc and (10352551,10352926) in junc:hits["AB"]+=1
    assert loci[0][0]==0 and loci[-1][0]==0 and loci[0]<(0,10350528) and loci[-1]>(0,10380572)
    assert [v for c,v in loci if c==0]==sorted(v for c,v in loci if c==0)
    out=dict(acc=acc,url=url,kind=d["output_type"],left=left,right=right,start=loci[0],end=loci[-1],hits=hits)
    (root/(acc+".json")).write_text(json.dumps(out,indent=2))
    print(out,flush=True)
with concurrent.futures.ThreadPoolExecutor(2) as pool:list(pool.map(analyze,sys.argv[1:]))
