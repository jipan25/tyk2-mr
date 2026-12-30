from pathlib import Path
import csv, pysam
from count import root,extract,A,B,has,target,trails
rows=[]
for lib in csv.DictReader((root/"libraries.csv").open()):
    with pysam.AlignmentFile(root/lib["run"]/"locus.bam","rb") as bam:
        for x in bam.fetch("19",10350528,10380572):
            pairs=extract(x)
            if not any(j==A for j,n in pairs):continue
            idx=[j for j,(a,n) in enumerate(pairs) if a==A][0]
            cig=x.cigartuples
            k=[i for i,(op,n) in enumerate(cig) if op==3][idx]
            row=dict(run=lib["run"],donor=lib["donor"],condition=lib["condition"],flag=x.flag,mapq=x.mapping_quality,
                     left_CIGAR=str(cig[k-1]),right_CIGAR=str(cig[k+1]),min_anchor=pairs[idx][1],
                     local_ops="".join(str(n)+"MIDNSHP=X"[op] for op,n in cig[max(0,k-6):k+7]),
                     adjacent=has(pairs,[A,B],0),n_join=len(pairs),chain18_raw=has(pairs,target,0),chain23_raw=has(pairs,trails,0))
            rows.append(row)
with (root/"candidates.csv").open("w",newline="") as out:
    w=csv.DictWriter(out,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(rows)
