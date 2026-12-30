"""TYK2 junction audit: inputs are primary genome alignments, not transcript annotations."""
import csv,sys,json
from collections import Counter
from pathlib import Path
root=Path(__file__).resolve().parent
def chain(s):
    xs=sorted(tuple(map(int,x.split("-"))) for x in s.split(";"))
    return [(a[1],b[0]) for a,b in zip(xs,xs[1:])]
def read(name):
    with (root/name).open() as f:return list(csv.DictReader(f))
target=chain(next(x["intervals_ascending_genomic"] for x in read("TYK2_grp2_Contained_Structure_Summary.csv") if x["event_id"].endswith("ENST00000525976")))
trails=chain(next(x["exons"] for x in read("TRAILS.gtf.gz.csv") if x["23to25"]=="1"))
A=(10350968,10352434);B=(10352551,10352926)
I1=(10351162,10352434);I2=(10350968,10351052);E8=(10364771,10365517)
assert len(target)==18 and trails[:18]==target and len(trails)==23 and target[:2]==[A,B]
def extract(x):
    pos=x.reference_start
    pairs=[]
    c=x.cigartuples
    for i,(op,n) in enumerate(c):
        if op==3:
            a=c[i-1] if i else (4,0)
            b=c[i+1] if i+1<len(c) else (4,0)
            anchor=min(a[1],b[1]) if a[0] in (0,7,8) and b[0] in (0,7,8) else 0
            pairs.append(((pos,pos+n+1),anchor))
        if op in (0,2,3,7,8):pos+=n
    return pairs
def has(pairs,pattern,t):
    # Never stitch junctions from different reads, or bridge an intervening weak junction.
    return any(all(j==k and n>=t for (j,n),k in zip(pairs[i:i+len(pattern)],pattern)) for i in range(len(pairs)-len(pattern)+1))
def audit(bam):
    seen=set()
    qc=Counter()
    result={k:Counter() for k in (4,8,12)}
    for x in bam:
        qc["region_alignments"]+=1
        if x.flag & (4+256+512+1024+2048):qc["excluded_flags"]+=1;continue
        if x.mapping_quality<20 or x.mapping_quality==255:qc["excluded_mapq"]+=1;continue
        pairs=extract(x)
        if not x.is_reverse:
            qc["other_strand"]+=1
            qc["other_strand_inclusion"]+=int(any(j in (I1,I2) and n>=8 for j,n in pairs))
            continue
        if x.query_name in seen:qc["repeat_read"]+=1;continue
        seen.add(x.query_name)
        qc["pass"]+=1
        for t,m in result.items():
            js={j for j,n in pairs if n>=t}
            for k,j in [("skip",A),("include23",I1),("include25",I2),("adjacent",B),("skip8",E8)]:
                m[k]+=int(j in js)
            m["A_and_B"]+=int(has(pairs,[A,B],t))
            m["both_inclusions"]+=int(has(pairs,[I2,I1],t))
            m["chain18"]+=int(has(pairs,target,t))
            m["chain23"]+=int(has(pairs,trails,t))
            m["near_not_exact"]+=int(A not in js and any(max(abs(a-A[0]),abs(b-A[1]))<=5 for a,b in js))
            m["other_from23"]+=int(any(b==A[1] and (a,b) not in (A,I1) for a,b in js))
            m["contradictory"]+=int(A in js and bool(js & {I1,I2}))
    return dict(qc=qc,counts=result)
if __name__=="__main__":
    import pysam
    with pysam.AlignmentFile(sys.argv[1],"rb") as f:
        print(json.dumps(audit(f.fetch("19",10350528,10380572)),indent=2))
