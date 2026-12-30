"""Local re-audit of retrieved reports, study supplements and public results."""
from pathlib import Path
import re,json,csv,hashlib,collections
import openpyxl as ox
import pandas as pd
root=Path(__file__).resolve().parent
search={};entries={}
for key in ["event","variant","mechanism","RA","stim","direct"]:
    d=json.loads((root/(key+".json")).read_text())
    assert len(d["resultList"]["result"])==d["hitCount"]
    search[key]=[d["hitCount"],d["request"]["queryString"]]
    for r in d["resultList"]["result"]:
        rid=r["source"]+":"+r["id"]
        entries.setdefault(rid,dict(id=rid,year=r.get("pubYear"),title=r.get("title"),doi=r.get("doi"),pmcid=r.get("pmcid"),queries=[]))["queries"].append(key)
for v in entries.values():v["queries"]=";".join(v["queries"])
print("Records",len(entries),sum(r[0] for r in search.values()))
pd.DataFrame(entries.values()).to_csv(root/"Literature_records.csv",index=False)
pd.DataFrame([[k,*v] for k,v in search.items()],columns=["tag","records","query"]).to_csv(root/"Search.csv",index=False)
a=pd.read_csv(root/"MacroMap_RA_local.tsv",sep="\t")
a=a[a.gene_intron.str.startswith("ENSG00000105397.")].copy()
a["junction"]=a.gene_intron.str.split("|",regex=False).str[-1].str.split(":").str[1:3].str.join("-")
assert a.gwas_trait.eq("RA").all() and abs(a[["H0","H1","H2","H3","H4"]].sum(axis=1)-1).max()<1e-7
a.groupby("junction").H4.agg(["count","min","median","max"]).to_csv(root/"MacroMap_summary.csv")
b=a[a.junction=="10350968-10352434"].copy()
assert b.condition.is_unique and b.shape[0]==20
print(len(a),a.junction.nunique(),b.H4.describe(),b.H3.max())
b.sort_values("condition").to_csv(root/"MacroMap_A.csv",index=False)
terms=re.compile(r"\bTYK2\b|ENSG00000105397|ENST00000525976|rs34536443|P1104A|10350968[\-:]10352434|10350969[\-:]10352433",re.I)
found=[];counts=[]
for path in sorted(root.glob("41467*.xlsx")):
    wb=ox.load_workbook(path,read_only=True,data_only=True)
    for sh in wb:
        sh.reset_dimensions()
        n=0
        i=-1
        for i,row in enumerate(sh.values):
            if not i:header=list(row)
            txt="|".join(str(v or "") for v in row)
            matches=terms.findall(txt)
            if not matches:continue
            n+=1
            if "_63624_" in path.name:
                found.append([path.name,sh.title,i+1,";".join(sorted(set(matches))),str(dict(zip(header,row)))[:1300]])
        counts.append([path.name,sh.title,i+1,n])
        if n:print(path.name,sh.title,n)
    wb.close()
pd.DataFrame(counts,columns=["file","sheet","rows","matched_rows"]).to_csv(root/"supplement_inventory.csv",index=False)
pd.DataFrame(found,columns=["file","sheet","row","matches","context"]).to_csv(root/"Nassiri_hits.csv",index=False)
