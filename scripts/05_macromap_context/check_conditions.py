from pathlib import Path
import json,csv
import pandas as pd
from scipy.stats import binomtest
root=Path(__file__).resolve().parent
old=root.parent/"TYK2_novelty_audit_2026-12-15"
external=pd.read_csv(old/"variant_A.csv")
rows=[]
for rec in external.itertuples():
    f=root/(rec.condition+"_1000.json")
    if f.is_file():
        raw=json.loads(f.read_text())["value"]
        assert raw["lo"]<10351442 and raw["hi"]>10353442
        local=raw["local"]
        if rec.condition=="Ctrl_24":
            assert local==json.loads((old/"Ctrl_24.json").read_text())["tyk2"]
    else:local=json.loads((old/(rec.condition+".json")).read_text())["tyk2"]
    assert local and all(r[9]=="rs34536443" and r[11]=="10352442" and r[0].startswith("ENSG00000105397.") for r in local)
    target=[r for r in local if r[5].startswith("19:10350968:10352434:")]
    assert len(target)==int(pd.notna(rec.H4_RA))
    item=dict(condition=rec.condition,source="new" if rec.status=="not_retrieved" else "previous",H4_published=rec.H4_RA,
        n=int(local[0][18]),maf=float(local[0][19]),target_returned=bool(target),traits=len(local))
    if target:
        r=target[0]
        item.update(intron=r[5],p=float(r[13]),slope_original=float(r[15]),se=float(r[16]))
    rows.append(item)
out=pd.DataFrame(rows).sort_values("p")
assert len(out)==24 and out.p.count()==20
out["holm24"]=(out.p*(24-pd.Series(range(len(out)),index=out.index))).cummax().clip(upper=1)
out.to_csv(root/"conditions.csv",index=False)
print(out[["condition","p","holm24"]].head())
d=json.loads((root/"paired_details.json").read_text())["value"]
assert {k:v for k,v in d.items() if k!="depthMatched"}==json.loads((root/"paired_counts.json").read_text())["value"]
stats=d["depthMatched"]
assert sum(stats[k] for k in ("neither","stimOnly","controlOnly","both"))==d["both20"]
assert {r.split(":clu")[0] for r in d["control"]["keys"]}=={r.split(":clu")[0] for r in d["stim"]["keys"]}
print("paired detection, exploratory exact McNemar",binomtest(stats['stimOnly'],stats["stimOnly"]+stats["controlOnly"]).pvalue)
pd.DataFrame([dict(sample=d[s]["c"],**d[s]["stats"],paired=d["exactHeaderPairs"],matched_depth20=d["both20"],**stats["means"][i]) for i,s in enumerate(["control","stim"])]).to_csv(root/"counts.csv",index=False)
