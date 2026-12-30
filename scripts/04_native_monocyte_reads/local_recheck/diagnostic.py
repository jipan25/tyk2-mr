"""Secondary diagnostic only; do not select a new primary endpoint."""
from realign import *
import random
def canonical(s,pair):
    a,b=pair
    # Minus strand: reverse complement of GT-AG, GC-AG, AT-AC in genomic order.
    return (s[a:a+2],s[b-3:b-1]) in {("CT","AC"),("CT","GC"),("GT","AT")}
def selftest(s):
    rng=random.Random(4517)
    for _ in range(150):
        a="".join(rng.choices("ACGT",k=rng.randint(6,22)))
        b="".join(rng.choices("ACGT",k=rng.randint(3,18)))
        assert dp(a,b)==-ed.score(a,b)
    assert dp("XXACDEFYY","ABCDEF")==1 and dp("CAT","CATA")==1
    assert rank({"x":1,"y":1})[0]=="tie"
    tests=[]
    for name,pair in paths.items():
        for refi,t in enumerate(panel(s,pair,30)):
            for deletion in (0,1,2):
                q=t[:33]+t[33+deletion:]
                distances={k:min(int(-ed.score(v,q)) for v in panel(s,p,40)) for k,p in paths.items()}
                win,d,gap=rank(distances)
                if name in ("skip","include"):
                    assert win==name and gap>=4
                tests.append(dict(model=name,template=refi,deleted=deletion,winner=win,margin=gap))
    write("synthetic_controls.csv",tests)
def run():
    s=genome()
    selftest(s)
    rows=[]
    with (base/"libraries.csv").open() as h:libs=list(csv.DictReader(h))
    for lib in libs:
        seen=set()
        with pysam.AlignmentFile(base/lib["run"]/"locus.bam","rb") as f:
            for x in f.fetch("19",10350528,10380572):
                if x.flag & 3844 or not x.is_reverse or not 20<=x.mapping_quality<255 or x.query_name in seen:continue
                seen.add(x.query_name)
                label,offset=query_offset(x)
                if label=="other":continue
                q=x.query_sequence.upper()[offset-30:offset+30]
                lo,hi=paths[label]
                d={(i,j):min(int(-ed.score(t,q)) for t in panel(s,(lo+i,hi+j),40)) for i in range(-5,6) for j in range(-5,6)}
                cand=[score for (i,j),score in d.items() if (i or j) and canonical(s,(lo+i,hi+j))]
                # Exclude coding-site choice as a source of preference, without calling genotypes.
                margins=[]
                for ix in [0,1]:
                    margins.append(int(ed.score(panel(s,A,40)[ix],q)-ed.score(panel(s,I1,40)[ix],q)))
                rows.append(dict(run=lib["run"],label=label,canonical_reference=canonical(s,(lo,hi)),canonical_alternatives=len(cand),
                      better_or_equal=sum(v<=d[0,0] for v in cand),min_skip_advantage=min(margins),max_skip_advantage=max(margins)))
    assert len(rows)==128
    write("motif.csv",rows)
    print([r for r in rows if r["label"]=="skip"])
    print(Counter((r["label"],r["canonical_reference"],r["canonical_alternatives"],r["better_or_equal"]) for r in rows))
if __name__=="__main__":run()
