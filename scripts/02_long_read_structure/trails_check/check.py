"""Check GRCh38 splice chains and generate the PI workbook. GTF source labels do not define platform."""
import csv,json,hashlib,gzip,re
from collections import defaultdict
from pathlib import Path
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter
root=Path(__file__).resolve().parent
prior=root.parent/"molecular_validation_2026-12-13"
tid="ENST00000525976"
target="ENSG00000105397.grp_2.contained."+tid
def chain(xs):
    return tuple((a[1],b[0]) for a,b in zip(xs,xs[1:]))
def readfile(path):
    with path.open() as h:return list(csv.DictReader(h))
def exons(r):return sorted(tuple(map(int,v.split("-"))) for v in r["intervals_ascending_genomic"].split(";"))
def contains(x,y):return any(x[i:i+len(y)]==y for i in range(len(x)-len(y)+1))
models=readfile(prior/"TYK2_grp2_Contained_Structure_Summary.csv")
model=next(exons(r) for r in models if r["event_id"]==target)
j=chain(model)
A=(10350968,10352434)
assert len(j)==18 and j[0]==A and sum(A in chain(exons(r)) for r in models)==1
resources=[prior/"TYK2_Ensembl105.gtf",root/"TRAILS.gtf.gz",root/"male_PBMC.gtf.gz",root/"Validated_TRAILS_by_PBMC.gtf.gz"]
summary=[];details=[]
for path in resources:
    d=defaultdict(list)
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as h:
        for line in h:
            if not line.startswith(("chr19\t","19\t")):continue
            fs=line.split("\t")
            if fs[2]!="exon" or fs[6]!="-" or not re.search(r'gene_id "ENSG00000105397(?:\.\d+)?"',fs[8]):continue
            k=re.search('transcript_id "([^"]+)"',fs[8])[1]
            d[k].append((int(fs[3]),int(fs[4])))
    assert d
    hits=[]
    for k,x in d.items():
        xs=sorted(set(x));js=chain(xs)
        hits.append([path.name,k,len(xs),int(A in js),len(set(j)&set(js)),int(contains(js,j)),int(xs==model)])
        if k==tid:assert len(xs)==2
    details.extend(hits)
    summary.append([path.name,len(hits),sum(r[3] for r in hits),sum(r[5] for r in hits),sum(r[6] for r in hits)])
print(summary)
assert sum(r[5] for r in details)==1
hit=next(r for r in details if r[5])
matrix=json.loads((root/"TRAILS_target.json").read_text())["value"]
lib=matrix["h"].split("\t")[1:]
id_,*nums=matrix["r"][0].split("\t")
assert id_.split("_")[0]==hit[1] and len(lib)==len(nums)==29
nums=list(map(int,nums))
print(hit, sum(nums),sum(v>0 for v in nums))
with (root/"Chain_check.csv").open("w",newline="") as h:
    w=csv.writer(h);w.writerow(["resource","transcript","exons","23to25","shared_junctions","consecutive_18","identical_model"]);w.writerows(details)
book=Workbook();book.remove(book.active)
def sheet(title,head,rows,widths):
    s=book.create_sheet(title);s.append(head)
    for row in rows:s.append(row)
    s.freeze_panes="B2";s.auto_filter.ref=s.dimensions
    for i,width in enumerate(widths,1):s.column_dimensions[get_column_letter(i)].width=width
    for i,row in enumerate(s.rows,1):
        s.row_dimensions[i].height=88 if i>1 and title=="九篇对照" else 38
        for c in row:
            c.alignment=Alignment(wrap_text=True,vertical="center")
            link=str(c.value).startswith("https:")
            if link:c.hyperlink=c.value
            c.fill=PatternFill("solid",fgColor="1F555B" if i==1 else ("EFF6F5" if i%2==0 else "FFFFFF"))
            c.font=Font(name="Arial",size=11,bold=i==1,color="FFFFFF" if i==1 else "005283" if link else "183238")
with (root/"nine.csv").open() as f:rows=list(csv.reader(f))
assert len(rows)==10 and all(len(x)==8 for x in rows)
sheet("九篇对照",rows[0],rows[1:],[23,28,38,38,41,38,25,41])
sheet("结构核对",["注释文件","TYK2 模型数","含 23→25","含连续 18 条连接","全部外显子区间相同"],summary,[42,18,17,20,24])
sheet("逐转录本",["文件","转录本","外显子数","23→25","共同连接数","连续18","完全相同"],details,[40,46,15,14,15,14,15])
sheet("TRAILS单供者",["原始列名","作者矩阵计数","同一模型 ID"],list(zip(lib,nums,[hit[1]]*29)),[32,18,46])
sheet("连接坐标",["基因组升序","左侧外显子末端","右侧外显子起始","GRCh38 负链"],[[i,*pair,"23→25" if pair==A else ""] for i,pair in enumerate(j,1)],[18,25,25,20])
book.save(root/"TYK2_nine_papers.xlsx")
assert load_workbook(root/"TYK2_nine_papers.xlsx")["九篇对照"].max_row==10
