"""Second calculation from CIGAR strings using 1-based flanking bases, not count.extract."""
import json,re,sys
from pathlib import Path
import pysam
from count import target,trails,root
def verify(run):
    d=root/run
    report=json.loads((d/"audit.json").read_text())
    for t in (4,8,12):
        scores=[0]*7;seen=set()
        with pysam.AlignmentFile(d/"locus.bam","rb") as fp:
            for x in fp.fetch("19",10350528,10380572):
                if not x.is_reverse or x.flag&3844 or not 20<=x.mapping_quality<255 or x.query_name in seen:continue
                seen.add(x.query_name)
                # get_blocks omits D and I, so reconstruct junctions directly from text.
                tokens=[(int(n),kind) for n,kind in re.findall(r"(\d+)([MIDNSHP=X])",x.cigarstring)]
                pos=x.reference_start+1
                js=[]
                for i,(n,kind) in enumerate(tokens):
                    if kind=="N":
                        adjacent=[tokens[i-1],tokens[i+1]] if i and i+1<len(tokens) else []
                        ok=len(adjacent)==2 and all(op in "M=X" and count>=t for count,op in adjacent)
                        js.append((pos-1,pos+n) if ok else None)
                    if kind in "MDN=X":pos+=n
                assert pos==x.reference_end+1
                for k,pairs in enumerate([[(10350968,10352434)],[(10351162,10352434)],[(10350968,10351052)],[(10352551,10352926)],[(10350968,10352434),(10352551,10352926)],target,trails]):
                    scores[k]+=int(any(js[j:j+len(pairs)]==pairs for j in range(len(js))))
        m=report["counts"][str(t)]
        assert scores==[m.get(k,0) for k in ["skip","include23","include25","adjacent","A_and_B","chain18","chain23"]]
    (d/"recheck.json").write_text(json.dumps({"run":run,"thresholds":[4,8,12],"sha256":report["sha256"],"cigar_check":"pass"}))
if __name__=="__main__":verify(sys.argv[1])
