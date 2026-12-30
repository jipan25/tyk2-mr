"""Reconcile GRCh38 adjacencies and the five event-ID matching effects."""
from pathlib import Path
import csv,hashlib,math,json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook,load_workbook
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
root=Path(__file__).resolve().parent
old=root.parent/"molecular_validation_2026-12-13"
def data(p):
    with p.open() as f:return list(csv.DictReader(f))
def save(p,items):
    with (root/p).open("w",newline="") as h:
        w=csv.DictWriter(h,fieldnames=list(items[0]));w.writeheader();w.writerows(items)

coverage=data(root/"coverage.csv")
assert len(coverage)==12 and all(x["status"]=="ok" for x in coverage)
for item in coverage:
    f=root/(item["dataset"]+".csv")
    j=json.loads(f.with_suffix(".json").read_text())
    assert j["marker_rows"]==len(data(f))
    assert all(int(x["position"]) in [10352442,10364976] and x["chromosome"]=="19" for x in data(f))
assert len(data(root/"fixed_tests.csv"))==8
structure=[]
for r in data(old/"TYK2_grp2_Contained_Structure_Summary.csv"):
    ex=[tuple(map(int,x.split("-"))) for x in r["intervals_ascending_genomic"].split(";")]
    junctions={(a[1],b[0]) for a,b in zip(ex,ex[1:])}
    structure.append(dict(model=r["event_id"],A_23_25=int((10350968,10352434) in junctions),
                          B_22_23=int((10352551,10352926) in junctions),has_exon24=int((10351052,10351162) in ex)))
for x in structure:x["exact_111bp_exon24"]=x.pop("has_exon24")
save("junction_identity.csv",structure)
print("models, A, B:",len(structure),sum(x["A_23_25"] for x in structure),sum(x["B_22_23"] for x in structure))
trait="ENSG00000105397.grp_2.contained.ENST00000525976"
assert len(structure)==15 and [x["model"] for x in structure if x["A_23_25"]]==[trait]
source=data(old/"results/Discovery_direction.csv")
g=[r for r in data(root/"QTD001274.csv") if r["molecular_trait_id"]==trait and r["variant"]=="chr19_10352442_G_C"]
assert len(g)==1 and g[0]["rsid"]=="rs34536443"
cs=[r for r in data(root/"GAinS_credible_sets.csv") if r["molecular_trait_id"]==trait]
assert len(cs)==1 and int(cs[0]["cs_size"])==1 and float(cs[0]["pip"])>0.99
assert all(cs[0][k]==g[0][k] for k in ["variant","beta","se","pvalue","r2","rsid","ref","alt"])
source.append(dict(**g[0],dataset_id="QTD001274",study="GAinS",context="leukocytes"))
effects=[]
for i,r in enumerate(source):
    assert r["variant"]=="chr19_10352442_G_C" and r["alt"]=="C" and r["molecular_trait_id"]==trait
    b,s,p=map(float,(r["beta"],r["se"],r["pvalue"]))
    assert b<0 and s>0 and p<1
    effects.append(dict(dataset=r["dataset_id"],study=r["study"],cell=r["context"],effect="C",beta=b,se=s,
                        lo=b-1.96*s,hi=b+1.96*s,p_nominal=p,an=int(r["an"]),imputation_r2=r.get("r2",""),role="external exploratory" if i==4 else "discovery"))
save("event_effects.csv",effects)
assert len(effects)==5
# Narrow descriptive interval check: this is not a test of equality across tissues.
print("GAinS: ",effects[-1])
window={}
for row in data(root/"GAinS_window.csv"):
    assert row["molecular_trait_id"]==trait and abs(int(row["position"])-10352442)<=100000
    if row["variant"] in window:
        assert all(window[row["variant"]][k]==row[k] for k in ["se","pvalue","beta","r2"])
    window[row["variant"]]=row
sensitivity=[]
for floor in [0,0.8,0.9]:
    keep=[r for r in window.values() if float(r["r2"])>=floor]
    lead=min(keep,key=lambda x:float(x["pvalue"]))
    sensitivity.append(dict(imputation_floor=floor,n_unique=len(keep),lead=lead["rsid"],
                            variant=lead["variant"],r2=float(lead["r2"]),beta=float(lead["beta"]),
                            se=float(lead["se"]),p=float(lead["pvalue"]),P1104A_included=g[0]["variant"] in {r["variant"] for r in keep}))
save("GAinS_sensitivity.csv",sensitivity)
plt.rcParams.update({"font.family":"Arial","pdf.fonttype":42,"svg.fonttype":"none","text.color":"#1A303B","font.size":9})
fig=plt.figure(figsize=(7.6,3.9),facecolor="white")
ax=fig.add_axes([.35,.34,.34,.43])
fig.text(.035,.924,"P1104A and relative TYK2 RNA-event usage",weight="bold",size=13)
fig.text(.035,.862,"txrevise   /   grp_2.contained.ENST00000525976     •     rs34536443 C versus G",size=9,color="#36576A")
for x,t in [(.035,"Source"),(.164,"Sample"),(.73,"Beta (95% CI)")]:fig.text(x,.79,t,weight="bold")
ax.set(xlim=(-1.95,.12),ylim=(-.5,4.5),yticks=[],xticks=[-1.8,-1.2,-.6,0])
ax.axvline(0,lw=.9,color="#667882",ls="--")
ax.spines[:].set_visible(False)
ax.tick_params(colors="#3D5663",length=2)
for i,r in enumerate(effects):
    y=4-i
    color="#945042" if i==4 else "#305C70"
    ax.errorbar(r["beta"],y,xerr=1.96*r["se"],fmt="D" if i==4 else "o",color=color,capsize=3,lw=1.3,ms=5)
    yy=.34+.43*(y+.5)/5
    for x,t in [(.035,r["study"]),(.164,["Monocytes","CD4 T cells","Spleen","Whole blood","Leukocytes"][i]),
                (.73,"{beta:.2f} ({lo:.2f}, {hi:.2f})".format(**r))]:
        fig.text(x,yy,t,va="center",color=color,weight="bold" if i==4 else "normal")
fig.text(.035,.192,f"GAinS: external sepsis cohort, nominal P = {effects[-1]['p_nominal']:.2e}, imputation quality r² = {float(g[0]['r2']):.3f}.",size=8.7,color="#823D32")
fig.text(.035,.132,"Discovery contexts share study sources. Estimates use study-specific scales; no pooled effect.",size=8.6)
fig.text(.035,.074,"Matching event IDs do not establish exon 24 skipping or mediation of rheumatoid arthritis risk.",size=8.6)
for ext in ["pdf","svg","png","preview.png"]:
    fig.savefig(root/("TYK2_event."+ext),dpi=180 if ext.startswith("preview") else 600)
book=Workbook();book.remove(book.active)
for name in ["event_effects","junction_identity","coverage","fixed_tests","junctions","local_traits","GAinS_sensitivity","GAinS_permuted","GAinS_credible_sets"]:
    f=root/(name+".csv")
    if not f.exists():continue
    ws=book.create_sheet(name)
    with f.open() as h:
        for i,row in enumerate(csv.reader(h)):
            clean=[]
            for val in row:
                try:clean.append(float(val))
                except ValueError:clean.append(val)
            ws.append(clean)
    for c in ws[1]:
        c.font=Font(color="FFFFFF",bold=True)
        c.fill=PatternFill("solid",fgColor="21536A")
    for j,column in enumerate(ws.columns,1):
        ws.column_dimensions[get_column_letter(j)].width=min(75,4+max(len(str(x.value)) for x in column))
    ws.freeze_panes="B2";ws.auto_filter.ref=ws.dimensions
book.save(root/"Evidence.xlsx")
assert load_workbook(root/"Evidence.xlsx")["event_effects"].max_row==6
with (root/"SHA256.txt").open("w") as f:
    for p in sorted(root.iterdir()):
        if p.is_file() and p.name!="SHA256.txt" and p.stat().st_size>0:
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep="  ",file=f)
