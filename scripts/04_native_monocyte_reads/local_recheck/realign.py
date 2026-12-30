"""Post-hoc, local alignment of original query bases. No sequences, read IDs or allele calls in outputs."""
import os,sys,csv,gzip,json,hashlib
from collections import Counter
from pathlib import Path
from Bio import Align
import Bio,pysam
root=Path(__file__).resolve().parent
base=root.parent
sys.path.insert(0,str(base))
from count import A,B,I1,I2,extract
paths={"skip":A,"include":I1,"alt_10351484":(10351484,A[1]),
       "extended":(10351285,A[1]),"to22":(A[0],10352926),"to_upstream":(A[0],10354042),
       "continuous23":(10352433,10352434),"continuous25":(10350968,10350969)}
ref=Path(os.environ.get("GRCH38_FASTA", "reference/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"))
def genome():
    with gzip.open(ref,"rt") as f:
        for line in f:
            if line.startswith(">19 "):break
        else:raise ValueError("19")
        s="".join(next(f).strip() for _ in range(174000))
    assert len(s)>10380572 and s[10352442-1].upper()=="G"
    return s.upper()
def panel(seq,pair,span):
    lo,hi=pair
    left=seq[lo-span:lo]
    right=seq[hi-1:hi-1+span]
    t=left+right
    assert len(t)==span*2
    k=10352442-hi
    if 0<=k<span:
        assert right[k]=="G"
        return [t,left+right[:k]+"C"+right[k+1:]]
    return [t]
def scorer(affine=False):
    a=Align.PairwiseAligner(mode="global")
    a.match_score=2 if affine else 0
    a.mismatch_score=-3 if affine else -1
    a.open_gap_score=-5 if affine else -1
    a.extend_gap_score=-1
    a.query_left_gap_score=0
    a.query_right_gap_score=0
    return a
ed=scorer()
aff=scorer(True)
def dp(text,query):
    prev=[0]*(len(text)+1)
    for i,c in enumerate(query,1):
        new=[i]
        for j,b in enumerate(text,1):
            new.append(min(prev[j]+1,new[j-1]+1,prev[j-1]+(b!=c)))
        prev=new
    return min(prev)
def rank(d):
    order=sorted(d,key=d.get)
    return (order[0] if d[order[0]]<d[order[1]] else "tie",d[order[0]],d[order[1]]-d[order[0]])
def query_offset(x):
    q=0;pos=x.reference_start
    for op,n in x.cigartuples:
        if op==3:
            if (pos,pos+n+1)==A:return "skip",q
            if (pos,pos+n+1)==I1:return "include",q
        if op in (0,2,3,7,8):pos+=n
        if op in (0,1,4,7,8):q+=n
    return "other",None
def anchors(template,query,span):
    a=ed.align(template,query)[0]
    left=right=0
    for start,end in a.aligned[0]:
        left+=max(0,min(span,end)-start)
        right+=max(0,end-max(span,start))
    return int(left),int(right)
def assigned(seq,query,w,label):
    span=w+10
    refs={k:panel(seq,p,span) for k,p in paths.items()}
    distances={k:min(int(-ed.score(t,query)) for t in v) for k,v in refs.items()}
    best,d,margin=rank(distances)
    af={k:min(int(-aff.score(t,query)) for t in v) for k,v in refs.items()}
    best_aff,_,am=rank(af)
    for k in ("skip","include"):
        assert distances[k]==min(dp(t,query) for t in refs[k])
    matched=min(refs[label],key=lambda t:-ed.score(t,query))
    left,right=anchors(matched,query,span)
    ok=best==label and best_aff==label and margin>=4 and d<=len(query)*.20 and min(left,right)>=8
    diag={}
    if w==30:
        lo,hi=paths[label]
        scores={(a,b):min(int(-ed.score(t,query)) for t in panel(seq,(lo+a,hi+b),span))
                for a in range(-5,6) for b in range(-5,6)}
        exact=scores[0,0]
        assert exact==distances[label]
        diag=dict(better_shifts=sum(x<exact for x in scores.values()),
                  tied_shifts=sum(x==exact for x in scores.values())-1,
                  best_shift_gain=exact-min(scores.values()))
    return dict(best=best,dist_skip=distances["skip"],dist_include=distances["include"],
                dist_other=min(v for k,v in distances.items() if k not in ("include","skip")),
                margin=margin,affine=best_aff,affine_margin=am,left=left,right=right,preferred=int(ok),
                **diag)
def write(name,rows):
    with (root/name).open("w",newline="") as h:
        w=csv.DictWriter(h,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        w.writeheader();w.writerows(rows)
def process():
    seq=genome()
    templates={k:panel(seq,p,30) for k,p in paths.items()}
    rows=[];scans=[];full=[]
    with (base/"libraries.csv").open() as f:libs=list(csv.DictReader(f))
    for lib in libs:
        run=lib["run"];seen=set()
        with pysam.AlignmentFile(base/run/"locus.bam","rb") as f:
            for x in f.fetch("19",10350528,10380572):
                if x.flag & 3844 or not x.is_reverse or not 20<=x.mapping_quality<255 or x.query_name in seen:continue
                seen.add(x.query_name)
                read=x.query_sequence.upper()
                label,offset=query_offset(x)
                scan={k:min(int(-ed.score(read,t)) for t in v) for k,v in templates.items()}
                name,dist,gap=rank(scan)
                hit=name if dist<=12 and gap>=4 else "unresolved"
                item=dict(run=run,donor=lib["donor"],condition=lib["condition"],original=label,
                          scan=hit,scan_best=name,scan_skip=scan["skip"],scan_include=scan["include"],scan_margin=gap)
                scans.append(item)
                if label=="other":continue
                js=extract(x)
                pos=next(i for i,(j,n) in enumerate(js) if j==paths[label])
                k=[i for i,(o,n) in enumerate(x.cigartuples) if o==3][pos]
                ops=x.cigartuples
                ins=(ops[k+1]==(0,3) and k+2<len(ops) and ops[k+2][0]==2)
                info=dict(**item,mapq=x.mapping_quality,original_anchor=js[pos][1],
                          right3M_D=int(ins),also_B=int(pos+1<len(js) and js[pos+1][0]==B))
                for w in [20,30,40]:
                    eligible=offset-w>=x.query_alignment_start and offset+w<=x.query_alignment_end
                    stats=assigned(seq,read[offset-w:offset+w],w,label) if eligible else {}
                    row=dict(**info,flank=w,eligible=int(eligible),**stats)
                    rows.append(row)
                    if w==30:full.append(row)
        print(run,len(seen),flush=True)
    write("path_scores.csv",rows)
    write("blind_scan.csv",scans)
    write("candidates.csv",[r for r in rows if r["original"]=="skip"])
    assert len(scans)==242 and len(full)==128
    for label,n in [("skip",3),("include",125)]:
        sub=[r for r in full if r["original"]==label]
        assert len(sub)==n
        print(label,"eligible",sum(r["eligible"] for r in sub),"preferred",sum(r.get("preferred",0) for r in sub),"scan",Counter(r["scan"] for r in sub),flush=True)
    print("raw label vs independent window search",Counter((r["original"],r["scan"]) for r in scans))
    (root/"version.json").write_text(json.dumps(dict(Bio=Bio.__version__,pysam=pysam.__version__,python=sys.version,
        reference_window_sha256=hashlib.sha256(seq[10350528:10380572].encode()).hexdigest())))
if __name__=="__main__":process()
