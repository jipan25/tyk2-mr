"""Run locally after copying QTD*.csv and QTD*.json from the public-marker extraction."""
from pathlib import Path
import csv, json, math, re
from collections import defaultdict
root=Path(__file__).resolve().parent
prior=root.parent/"TYK2_gap_review_2026-12-13"
meta={r['dataset_id']:r for r in csv.DictReader(json.loads((prior/"Dataset_R8.json").read_text())['value'].splitlines(),delimiter="\t")}
panel=[1237,1252,1215,1234]
markers={"chr19_10352442_G_C":"rs34536443","chr19_10364976_C_A":"rs2304256"}
B="ENSG00000105397:s:10352926-10353256:10352551-10352926"
exons={}
for line in (root.parent/"molecular_validation_2026-12-13/TYK2_Ensembl105.gtf").read_text().splitlines():
    f=line.split("\t")
    if len(f)>8 and f[2]=="exon" and 'transcript_id "ENST00000525621"' in line:
        assert f[6]=="-"
        exons[int(re.search('exon_number "(\\d+)"',line)[1])]=(int(f[3]),int(f[4]))
coord={(exons[y][1],exons[x][0]):label for x,y,label in [(23,25,"A"),(22,23,"B_other"),(23,24,"23_24"),(24,25,"24_25"),(7,9,"control")]}
assert coord[10350968,10352434]=="A" and coord[10352551,10352926]=="B_other"
def write(path,rows):
    if not rows: return
    with (root/path).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
def classify(t):
    if t=="ENSG00000105397.grp_2.contained.ENST00000525976":return "direct"
    if t.startswith("ENSG00000105397."):return "other"
    if t==B: return "B"
    pair=t.split(":")
    if pair[0]=="19":
        return coord.get((int(pair[1]),int(pair[2])),"other")
    return coord.get(tuple(map(int,pair[-1].split("-"))),"other")

rows,inventory,tests=[],[],[]
for num in [1002,1005,1001,1004]+panel+[1274,1033,1276,1035]:
    key=f"QTD{num:06d}"
    data=meta[key]
    rec=dict(dataset=key,study=data["study_label"],sample=data["sample_group"],N_meta=data["sample_size"],method=data["quant_method"])
    log=root/(key+".json")
    status=json.loads(log.read_text()) if log.exists() else {"status":"pending"}
    selected={}
    count=defaultdict(int)
    if status["status"]=="ok":
        hits=list(csv.DictReader((root/(key+".csv")).open()))
        assert len(hits)==status["marker_rows"]
        for r in hits:
            m=r["variant"]
            if m not in markers: continue
            assert m=="chr19_"+r["position"]+"_"+r["ref"]+"_"+r["alt"]
            count[m]+=1
            t=r["molecular_trait_id"]
            if not (t.startswith("ENSG00000105397") or (t.startswith("19:") and 10350529<=int(t.split(":")[1])<=10380572)):continue
            if (m,t) in selected:
                assert all(selected[m,t][k]==r[k] for k in ["beta","se","pvalue"])
                continue
            selected[m,t]=r
    this=[]
    for (m,t),r in selected.items():
        b,se,p=map(float,(r["beta"],r["se"],r["pvalue"]))
        assert math.isfinite(b) and se>0 and 0<=p<=1
        this.append(dict(**rec,marker=markers[m],effect=r["alt"],event=classify(t),trait=t,
                         beta=b,se=se,lo=b-1.96*se,hi=b+1.96*se,p=p,maf=r["maf"],
                         ma_samples=r["ma_samples"],an=r["an"],r2=r["r2"]))
    rows.extend(this)
    target=[r for r in this if r["marker"]=="rs34536443"]
    control=[r for r in this if r["marker"]=="rs2304256" and r["event"]=="control"]
    inventory.append(dict(**rec,status=status["status"],marker_rows=count['chr19_10352442_G_C'],local_traits=len(target),
        **{lab:sum(r["event"]==lab for r in target) for lab in ["direct","A","B","B_other","23_24","24_25"]},control=len(control)))
    if status["status"]!="ok":
        for k in list(inventory[-1])[6:]:inventory[-1][k]=""
    if num in panel:
        for label in ["A","B"]:
            matches=[r for r in target if r["event"]==label]
            reason=status['status'] if status["status"]!="ok" else ("no_marker_row" if not count['chr19_10352442_G_C'] else "trait_not_returned")
            best=min(matches,key=lambda x:x["p"]) if matches else None
            tests.append(dict(**rec,event=label,n=len(matches),status="returned" if best else reason,
                              beta=best["beta"] if best else "",p_family=min(1,best["p"]*len(matches)) if best else "",holm=""))
previous=0
for j,r in enumerate(sorted([r for r in tests if r["n"]],key=lambda x:x["p_family"])):
    previous=max(previous,min(1,(8-j)*r["p_family"]))
    r["holm"]=previous
write("coverage.csv",inventory)
write("fixed_tests.csv",tests)
write("local_traits.csv",rows)
write("junctions.csv",[r for r in rows if (r["event"]!="other" and ((r["marker"]=="rs2304256")== (r["event"]=="control")))])
print((root/"coverage.csv").read_text())
