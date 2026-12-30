"""Validate splice chains directly from GRCh38 annotation coordinates, not transcript labels."""
from pathlib import Path
import csv,json,re,gzip
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
root=Path(__file__).resolve().parent
prior=root.parent/"TYK2_nine_paper_review_2026-12-15"
def read(p):return json.loads(p.read_text())
def table(p):
    with p.open() as h:return list(csv.DictReader(h))
def chain(ex):
    ex=sorted(ex)
    return [(a[1],b[0]) for a,b in zip(ex,ex[1:])]
def parse(s):return [tuple(map(int,r.split("-"))) for r in s.split(";")]
def contains(a,b):return any(a[i:i+len(b)]==b for i in range(len(a)-len(b)+1))
A=(10350968,10352434)
inc1=(10351162,10352434)
inc2=(10350968,10351052)
B=(10352551,10352926)
known=table(root.parent/"molecular_validation_2026-12-13/TYK2_grp2_Contained_Structure_Summary.csv")
model=chain(parse(next(r["intervals_ascending_genomic"] for r in known if r["event_id"].endswith("ENST00000525976"))))
ref=next(r for r in table(prior/"TRAILS.gtf.gz.csv") if r["23to25"]=="1")
refex=parse(ref["exons"])
refj=chain(refex)
assert refj[:18]==model and len(refj)==23 and model[0]==A
d=read(root/"GSE202327.json")["value"]
assert len(d)==8 and all(r["near"]>0 for r in d.values())
checks=[]
for f in root.glob("GSM*.gz.json"):
    r=read(f)
    assert r["sha256"]==d[r["file"]]["sha256"] and r["exons"]==d[r["file"]]["exons"]
    checks.append(r["file"])
assert any("_NK_" in f for f in checks)
rows=[]; summary=[];ch={}
for name,r in sorted(d.items()):
    cell=name.split("_")[2]
    tier="SR-filtered" if "FilteredBySR" in name else "Reduced"
    found=[]
    for tx,ex in r["exons"].items():
        ex=sorted(ex);js=chain(ex)
        assert all(a<b for a,b in js)
        if not any(p in js for p in [A,B,inc1,inc2]):continue
        rec=[cell,tier,tx,len(ex),int(A in js),int(inc1 in js),int(inc2 in js),int(B in js),int(contains(js,model)),int(js==refj),ex[0][0],ex[-1][1]]
        rows.append(rec);found.append(rec)
        if A in js:ch[cell+"_"+tier]=js
    summary.append([cell,tier,len(found),*[sum(r[i] for r in found) for i in range(4,10)],name,r["sha256"],name in checks])
ens=read(root/"ens.json")
assert (ens["assembly_name"],ens["Parent"],ens["id"],ens["version"],ens["strand"])==("GRCh38","ENSG00000105397","ENST00000699361",1,-1)
ex=sorted([(x["start"],x["end"]) for x in ens["Exon"]])
assert chain(ex)==[inc2,inc1]
raw=read(prior/"geo_check.json")["value"]["GSE297994_Native_long-read_RNASeq_raw_count.txt.gz"]
assert len(raw["hits"])==1 and raw["hits"][0].split("\t")[1]==ens["id"]+".1"
cols=raw["header"].split("\t");vals=raw["hits"][0].split("\t")
monos=[[cols[i],int(vals[i]),vals[1],ens["biotype"],0,1,1] for i in range(2,len(cols))]
assert len(monos)==6
with (root/"ena.tsv").open() as f:runs=[r for r in csv.DictReader(f,delimiter="\t") if r["instrument_platform"]=="OXFORD_NANOPORE"]
assert len(runs)==6
assert set(ch)=={"NK_SR-filtered","NK_Reduced","BC_Reduced"} and all(v==refj for v in ch.values())
bk=Workbook();bk.remove(bk.active)
def write(file,head,body):
    ws=bk.create_sheet(file)
    with (root/(file+".csv")).open("w",newline="") as f:
        writer=csv.writer(f)
        for r in [head]+body:writer.writerow(r);ws.append(r)
    ws.freeze_panes="C2";ws.auto_filter.ref=ws.dimensions
    for c in ws[1]:
        c.font=Font(bold=True,color="FFFFFF")
        c.fill=PatternFill("solid",fgColor="18574D")
    for i,col in enumerate(ws.columns,1):
        ws.column_dimensions[get_column_letter(i)].width=max(13,min(76,3+max(len(str(c.value)) for c in col)))
labels=["A_23to25","23to24","24to25","22to23","model_18","TRAILS_23"]
write("GSE202327",["cell","tier","near_junction_models"]+labels+["file","sha256","two_routes"],summary)
write("models",["cell","tier","id","exons_in_window"]+labels+["low_end","high_end"],rows)
write("junctions",["transcription_order","TRAILS","txrevise_segment",*ch.keys()],[[23-i,str(refj[i]),str(model[i]) if i<18 else "",*[str(v[i]) for v in ch.values()]] for i in reversed(range(23))])
write("monocytes",["sample","raw_count","transcript","biotype","A_23to25","23to24","24to25"],monos)
write("ENA",["run","experiment","reads","bytes","url"],[[r["run_accession"],r["experiment_accession"],int(r["read_count"]),int(r["fastq_bytes"]),"https://"+r["fastq_ftp"]] for r in runs])
bam=read(root/"ENCFF648NAR.json")["hits"]
write("GM12878",["file","overlap_region","A_23to25","23to24","24to25","22to23"],[["ENCFF648NAR",bam["local"],bam.get("A",0),bam["inc23"],bam["inc25"],bam["B"]]])
bk.save(root/"TYK2_long_read.xlsx")
assert load_workbook(root/"TYK2_long_read.xlsx")["junctions"].max_row==24
print("Reference",ref["id"],"TRAILS end positions", refex[0][0],refex[-1][1])
print("Model rows",len(rows), "two-route checks",len(checks))
for r in summary:print(r[:9])
