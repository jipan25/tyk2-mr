"""Aggregate checks for possible discarded or shifted junctions. No read identifiers exported."""
from pathlib import Path
import csv,json,collections,pysam
root=Path(__file__).resolve().parent
rows=[]
for lib in csv.DictReader((root/"libraries.csv").open()):
    path=root/lib["run"]
    a=json.loads((path/"audit.json").read_text())
    chk=json.loads((path/"recheck.json").read_text())
    done=json.loads((path/"complete.json").read_text())
    assert chk["cigar_check"]=="pass" and chk["sha256"]==a["sha256"]==done["sha256"]
    assert int(lib["reads"])==a["reads"] and lib["run"]==a["run"]
    raw=collections.Counter()
    with pysam.AlignmentFile(path/"locus.bam","rb") as bam:
        for x in bam.fetch("19",10350528,10380572):
            raw["all"]+=1
            js=list(bam.find_introns(iter([x])))
            for l,r in js:
                gap=max(abs(l-10350968),abs(r+1-10352434))
                if gap==0:raw["exact"]+=1
                elif gap<=5:raw["shift"]+=1
                if (l,r+1)==(10351162,10352434):raw["inc"]+=1
    rows.append(dict(run=lib["run"],n_reads=a["reads"],bytes=done["size"],passed=chk["cigar_check"],
                     all_local_alignments=raw["all"],unfiltered_exact=raw["exact"],unfiltered_shift_1_5=raw["shift"],
                     unfiltered_include23=raw["inc"],opposite=a["qc"].get("other_strand",0)))
assert len(rows)==6
with (root/"final_qc.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(rows)
