"""Post hoc assess identical genomic-side interruptions in the inclusion control."""
import csv,pysam
from count import root,extract,A,I1
rows=[]
for lib in csv.DictReader((root/"libraries.csv").open()):
    with pysam.AlignmentFile(root/lib["run"]/"locus.bam","rb") as bam:
        for x in bam.fetch("19",10350528,10380572):
            if x.flag & (4+256+512+1024+2048) or not x.is_reverse or not 20<=x.mapping_quality<255:continue
            ops=x.cigartuples
            for (pair,n),k in zip(extract(x),[k for k,(op,length) in enumerate(ops) if op==3]):
                if pair not in (A,I1):continue
                rows.append(dict(run=lib["run"],path="skip" if pair==A else "include23",min_anchor=n,
                                 right3M_D=int(ops[k+1]==(0,3) and k+2<len(ops) and ops[k+2][0]==2)))
for path in ("skip","include23"):
    vals=[x for x in rows if x["path"]==path]
    print(path,len(vals),sum(x["right3M_D"] for x in vals),sum(x["min_anchor"]>=8 for x in vals))
with (root/"anchor_diagnostic.csv").open("w",newline="") as out:
    w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
