"""Run the two existing analysis programs in a temporary read-only-input copy, not in the prior version."""
import hashlib, json, shutil, subprocess, sys, tempfile, zipfile
from pathlib import Path
import pandas as pd
import numpy as np
import fitz
from docx import Document
from collections import Counter
import re
from docx.oxml.ns import qn
root=Path(__file__).resolve().parent
r7=root.parent
base=r7.parent
snap=r7/"snapshot"
r6=base/"TYK2_RA_r6_2026-12-15"
src=r6/"Full_draft"
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(src/"TYK2_r6_full_PI.zip")==sha(base.parent/"backups/2026-12-15_before_r7_TYK2_r6_full_PI.zip")
for key,m in json.loads((r7/"freeze.json").read_text())["inputs"].items():
    assert sha(snap/(key+".csv"))==sha(base/m["source"])==m["sha256"]
log={}
sig="TYK2_RA_signal_followup_2026-12-15"
match="TYK2_topic_decision_2026-12-15"
raw="TYK2_raw_reads_2026-12-15"
def eq(a,b):
    pd.testing.assert_frame_equal(a.reset_index(drop=True),b.reset_index(drop=True),check_dtype=False,rtol=1e-10,atol=1e-14)
with tempfile.TemporaryDirectory() as tmp:
    d=Path(tmp)
    for folder,mask in [(sig,["analyse.py","GAinS_cc.csv","GAinS_lbf_variable.csv"]),
               ("TYK2_independent_validation_2026-12-15",["GAinS_credible_sets.csv"]),
               ("source_results/molecular_qtl_followup/derived_finemap",["finngen_R13*gz"]),
               ("post_rejection_2026-11-06/results/external_ra_2022",["GCST*Mb*gz"]),
               (match,["matched.py","*100000.json","conditions.csv"])]:
        dest=d/folder;dest.mkdir(parents=True,exist_ok=True)
        for pat in mask:
            for f in (base/folder).glob(pat):
                shutil.copyfile(f,dest/f.name)
                assert sha(f)==sha(dest/f.name)
    for folder,exe,out in [(sig,"analyse.py",{"coloc":"gains","overlap":"retention","GAinS_top":"quality"}),
                          (match,"matched.py",{"coloc":"matched","coverage":"coverage"})]:
        subprocess.run([sys.executable,d/folder/exe],cwd=d/folder,stdout=subprocess.PIPE,check=True)
        for name,old in out.items():
            a=pd.read_csv(d/folder/(name+".csv"))
            eq(a,pd.read_csv(snap/(old+".csv")))
            log[old+"_reproduced"]=len(a)
w=pd.read_excel(root/"Supplementary_Tables.xlsx",sheet_name=None,keep_default_na=False)
old=pd.read_excel(src/"Supplementary_Tables.xlsx",sheet_name=None,keep_default_na=False)
assert len(w)==37
for k in list(old)[1:]:
    a=w[k]; b=old[k]
    if k=="S31":
        a=pd.concat([a,w["S31D"]])
        a=a.sort_values(["comparison","p12"]);b=b.sort_values(["comparison","p12"])
    if k=="S1":a=a.iloc[:len(b)]
    if k=="S34":a=a.rename(columns={"reported_imputation_threshold_met":"quality_pass"})
    aa=a[b.columns].copy()
    for name in b.columns:
        if b[name].eq("").any():
            def normalize(col):
                v=col.replace("",np.nan)
                vals=pd.to_numeric(v,errors="coerce")
                return vals if vals.notna().sum()==v.notna().sum() else col
            aa[name]=normalize(aa[name]);b[name]=normalize(b[name])
    eq(aa,b)
assert len(w["S31D"])==84 and not w["S31D"].pass90.any() and w["S31"].pass90.all()
assert len(w["S31D"].query('readout!="GAinS"'))==72
assert w["S6"].H1_only.eq("RA").all() and all(w[k].H1_only.eq("RNA").all() for k in ["S16","S31","S31D"])
assert len(w["S34"].query("group=='planned' and status=='exact'"))==1
assert not w["S34"].reported_imputation_threshold_met.any()
assert len(w["S23"])==6 and w["S23"].depth.max()==3 and w["S23"].include23.sum()==8
assert w["S20"].iloc[5:].txrevise_segment.eq(w["S20"].iloc[5:].TRAILS).all()
assert w["S29"].target_returned.sum()==20 and w["S30"].matched_depth20.eq(106).all()
assert abs(pd.to_numeric(w["S29"].query("target_returned==True").p).min()-.0536663)<1e-9
checked=pd.read_csv(root/"https_check.csv")
assert len(checked)==15 and checked.match.all() and checked.HTTPS_hash.eq(checked.original_hash).all()
ledger=pd.read_csv(root/"Claim_review.csv").set_index("id")
for row in ledger.itertuples():
    assert Counter(re.findall(r"[+−]?\d+\.\d+",row.en))==Counter(re.findall(r"[+−]?\d+\.\d+",row.zh)),row.Index
    assert re.findall(r"\[[0-9, ]+\]",row.en)==re.findall(r"\[[0-9, ]+\]",row.zh)
def binding(key,terms):
    for t in terms:
        for field in ("en","zh"):assert str(t) in ledger.loc[key,field],(key,t)
binding("R42",[f"{v:.3f}%" for field in ["six_junction_pct","two_junction_pct"] for v in w["S30"][field]])
binding("R13",[f"{v:.{digits}f}" for v,digits in zip(w["S16"].query("p12==1e-5").H4,[6,8,6,8,4,4])])
binding("R43",[f"{v:.2%}" for v in w["S32"].query("n_match==388 and comparison.str.endswith('_0.15') and pass90==False",engine="python").within_qtl])
binding("R32",[f"{w['S23'].reads.sum():,}","94"])
binding("R41",["+0.005","−0.344","+0.365","0.983"])
binding("A3",["0.503","0.0537","+0.005","−0.344","+0.365"])
assert len(w["S28"].query("original=='include' and flank==30 and preferred==1"))==111
for lang in ("EN","ZH"):
    stem="Manuscript_"+lang
    doc=Document(root/(stem+".docx"))
    assert len(doc.inline_shapes)==0 and doc.sections[0]._sectPr.find(qn("w:lnNumType")) is not None
    assert doc.styles["Normal"].paragraph_format.line_spacing==2.0
    assert not any("w:type=\"page\"" in p._p.xml for p in doc.paragraphs)
    assert len([p for p in doc.paragraphs if p.text.startswith(("Figure ","图 ")) and p.style.name=="Normal"])==4
    with fitz.open(root/(stem+".pdf")) as pdf:
        assert all(p.get_images() for p in list(pdf)[-4:])
        assert not any("�" in p.get_text() for p in pdf)
for i in range(1,5):
    title=ledger.loc["F"+str(i),"en"].split("**")[1].split(". ",1)[1]
    assert len(title.split())<=15
    with fitz.open(r7/"figures"/f"Figure_{i}.pdf") as fig:
        assert len(fig)==1
        for font in fig[0].get_fonts():assert len(fig.extract_font(font[0])[-1])>0
md=(root/"Manuscript_EN.md").read_text()
assert all("### "+x in md for x in ["Ethics approval and consent to participate","Consent for publication","Availability of data and materials","Competing interests","Funding","Authors' contributions","Acknowledgements"])
assert "http" not in md.split("## References")[0]
assert "initial molecular weight" not in md and "lymphoblastoid donors" not in md
assert set(re.findall(r"\*\*([A-Za-z]+):",md.split("## Abstract")[1].split("**Keywords")[0]))=={"Background","Results","Conclusions"}
log.update(verified_legacy_tables=35,screened_out_diagnostics=84,source_checks=len(checked),bilingual_entries=len(ledger),
    evidence_scope="Frozen outputs and archived inputs, not raw read reruns or independent human approval")
print(log)
(root/"QA_report.json").write_text(json.dumps(log,indent=2))
