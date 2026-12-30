"""Preserve every dataset, including structurally untestable rows."""
from pathlib import Path
import csv,json,math
from collections import defaultdict
root=Path(__file__).resolve().parent
meta=json.loads((root.parent/"TYK2_gap_review_2026-12-13/Dataset_R8.json").read_text())["value"]
datasets={r["dataset_id"]:r for r in csv.DictReader(meta.splitlines(),delimiter="\t")}
planned=[767,1009,542,412,417,422,427,432,1033,1039,1045,482,487,492,497,1070,1082,1094,1190]
extra=[376,552,39,387,59,522]
controls=[24,34]
assert len(set(planned))==19
trait="ENSG00000105397.grp_2.contained.ENST00000525976"
variant="chr19_10352442_G_C"
def write(name,rows):
    with (root/name).open("w",newline="") as handle:
        w=csv.DictWriter(handle,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
out=[]
other=[]
for n in planned+extra+controls:
    key=f"QTD{n:06d}"
    ds=datasets[key]
    assert ds["quant_method"]=="txrev"
    group="planned" if n in planned else "post_hoc" if n in extra else "discovery_recheck"
    log=json.loads((root/(key+".json")).read_text())
    assert log["status"]=="ok" and log["id"]==key
    with (root/(key+".csv")).open() as handle: rows=list(csv.DictReader(handle))
    assert log["marker_rows"]==len(rows)
    vrows=[r for r in rows if r["variant"]==variant]
    assert all(r["alt"]=="C" and r["ref"]=="G" and int(r["position"])==10352442 for r in vrows)
    trows=[r for r in rows if r["molecular_trait_id"]==trait]
    exact=[r for r in vrows if r["molecular_trait_id"]==trait]
    assert len({(r['pvalue'],r['beta'],r['se'],r['r2']) for r in exact})<=1
    status="exact" if exact else ("other_trait_only" if vrows else "marker_not_returned")
    item=dict(dataset=key,group=group,study=ds["study_label"],sample=ds["sample_group"],condition=ds["condition_label"],
              N_meta=ds["sample_size"],status=status,other_marker_has_event=any(r["variant"]!=variant for r in trows),
              quality="",reported_ma="",beta="",se="",lo="",hi="",p="",holm19="",quality_pass=False)
    if vrows:
        assert len({r["r2"] for r in vrows})==1
        item.update(quality=vrows[0]["r2"],reported_ma=vrows[0]["ma_samples"])
    if exact:
        r=exact[0]
        b,s,p=map(float,(r["beta"],r["se"],r["pvalue"]))
        item.update(beta=b,se=s,p=p,lo=b-1.96*s,hi=b+1.96*s,
                    quality_pass=r["r2"] not in ("NA","") and float(r["r2"])>=.8)
    out.append(item)
    for t in sorted({r["molecular_trait_id"] for r in vrows if r["molecular_trait_id"].startswith("ENSG00000105397.")}):
        r=next(x for x in vrows if x["molecular_trait_id"]==t)
        other.append(dict(dataset=key,trait=t,exact=t==trait,beta=r["beta"],se=r["se"],p=r["pvalue"],quality=r["r2"]))
running=0
for i,r in enumerate(sorted([r for r in out if r["group"]=="planned" and r["status"]=="exact"],key=lambda r:r["p"])):
    running=max(running,min(1,r["p"]*(19-i)))
    r["holm19"]=running
write("screen.csv",out)
write("other_models.csv",other)
groups=defaultdict(list)
for r in out:
    groups[r["group"]].append(r)
    if r["status"]=="exact":print(r)
    else:print(r["dataset"],r["status"],r["quality"])
for k,ds in groups.items():
    print(k,len(ds),sum(r["status"]=="exact" for r in ds),sum(r["quality_pass"] for r in ds))
