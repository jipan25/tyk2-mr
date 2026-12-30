from pathlib import Path
import pandas as pd
import hashlib,json
from openpyxl import load_workbook
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
root=Path(__file__).resolve().parent
read=lambda name:pd.read_csv(root/(name+".csv"))
scores=read("path_scores")
candidates=read("candidates")
scan=read("blind_scan")
motifs=read("motif")
synth=read("synthetic_controls")
primary=pd.read_csv(root.parent/"completed_6of6/samples.csv")
prior=pd.read_csv(root.parent/"completed_6of6/candidates.csv")
assert len(primary)==6 and primary.skip.sum()==0 and primary.depth.max()==3
assert len(scan)==242 and len(scores)==384 and len(motifs)==128
assert len(candidates)==9 and candidates.preferred.eq(1).all()
assert set(candidates.run)==set(prior.run)==set(scan.loc[scan.scan=="skip","run"])
assert (scan.scan.eq("skip")==scan.original.eq("skip")).all()
core=scores[scores.flank==30]
assert len(core)==128 and core.right3M_D.sum()==100
assert core.loc[core.original=="include","preferred"].sum()==111
assert not motifs.canonical_alternatives.any() and motifs.canonical_reference.all()
assert synth.loc[synth.model.isin(["skip","include"])].apply(lambda r:r.winner==r.model,axis=1).all()
ct=pd.crosstab(scan.original,scan.scan).reset_index()
window=scores.groupby(["original","flank"],as_index=False)[["eligible","preferred"]].sum()
cand=candidates.loc[candidates.flank==30].merge(motifs[motifs.label=="skip"],on="run",validate="one_to_one")
assert (cand.min_skip_advantage>0).all()
den=primary[["run","donor","condition","depth","skip","include23","include25"]].copy()
for label,sub in [("local_skip",core[(core.original=="skip")&(core.preferred==1)]),("local_include",core[(core.original=="include")&(core.preferred==1)]),("scan_skip",scan[scan.scan=="skip"]),("scan_include",scan[scan.scan=="include"])]:
    den[label]=den.run.map(sub.groupby("run").size()).fillna(0).astype(int)
den.to_csv(root/"by_sample.csv",index=False)
file=root/"TYK2_path_check.xlsx"
with pd.ExcelWriter(file,engine="openpyxl") as w:
    for name,table in [("by_sample",den),("candidates_30",cand),("windows",window),("scan_summary",ct),("all_scores",scores),("scan",scan),("boundary",motifs),("synthetic_only",synth)]:
        table.to_excel(w,sheet_name=name,index=False)
        ws=w.sheets[name];ws.auto_filter.ref=ws.dimensions;ws.freeze_panes="B2"
        for c in ws[1]:
            c.font=Font(color="FFFFFF",bold=True);c.fill=PatternFill("solid",fgColor="165655")
        for j,col in enumerate(ws.columns,1):
            ws.column_dimensions[get_column_letter(j)].width=max(14,max(len(str(c.value)) for c in col)+3)
assert load_workbook(file)["candidates_30"].max_row==4
with (root/"SHA256.txt").open("w") as f:
    for p in sorted(root.iterdir()):
        if p.is_file() and p.name!="SHA256.txt":print(hashlib.sha256(p.read_bytes()).hexdigest(),p.name,sep="  ",file=f)
print(den.to_string(index=False))
