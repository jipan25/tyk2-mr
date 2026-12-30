"""Matched-SNP sensitivity analysis. H1=molecular only, H2=RA only. Not conditional fine mapping."""
from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.special import logsumexp,softmax
root=Path(__file__).resolve().parent
earlier=root.parent/"TYK2_RA_signal_followup_2026-12-15"
ext=root.parent/"post_rejection_2026-11-06/results/external_ra_2022"
center=10352442
key=["pos","rsid"]
def select(df):
    df=df[df.pos.between(center-100000,center+100000)].copy()
    df=df[~df.pos.duplicated(False)&~df.rsid.duplicated(False)&df.rsid.str.fullmatch("rs[0-9]+",na=False)]
    assert df.se.gt(0).all() and np.isfinite(df.beta).all()
    return df.set_index(key).sort_index()
def get_macro(c):
    d=json.loads((root/(c+"_100000.json")).read_text())["value"]
    assert d["lo"]<center-100000 and d["hi"]>center+100000
    df=pd.DataFrame(d["target"],columns=["rsid","pos","p","beta","se","N","maf"])
    assert all(str(r[9])=="rs34536443" for r in d["local"])
    for k in ["p","beta","se"]:df[k]=pd.to_numeric(df[k])
    target=df.loc[df.pos==center].iloc[0]
    s=pd.read_csv(root/"conditions.csv").set_index("condition").loc[c]
    assert target.rsid=="rs34536443" and np.isclose(target.beta,s.slope_original) and np.isclose(target.p,s.p)
    return select(df)
def snps(df):
    return df[df.ref.str.fullmatch("[ACGT]",na=False)&df.alt.str.fullmatch("[ACGT]",na=False)]
g=pd.read_csv(earlier/"GAinS_cc.csv").rename(columns={"position":"pos"})
assert g.molecular_trait_id.nunique()==1 and g.molecular_trait_id.iloc[0]=="ENSG00000105397.grp_2.contained.ENST00000525976"
indel_ids=set(g.loc[g.type=="INDEL","rsid"].dropna())
g=select(snps(g))
inputs={"GAinS":g,"Ctrl_24":get_macro("Ctrl_24"),"sLPS_24":get_macro("sLPS_24")}
disease={}
for code in ("GCST90132223","GCST90132226"):
    a=pd.read_csv(ext/f"{code}_chr19_8_12Mb_GRCh37.tsv.gz",sep="\t").rename(columns={"variant_id":"rsid",
      "base_pair_location_grch38":"pos","standard_error":"se","other_allele":"ref","effect_allele":"alt"})
    a=a.dropna(subset=["pos"]);a.pos=a.pos.astype(int)
    indel_ids.update(a.loc[(a.ref.str.len()>1)|(a.alt.str.len()>1),"rsid"].dropna())
    disease[code]=select(snps(a))
def bf(d,sd):
    r=sd**2/(d.se**2+sd**2)
    return .5*(np.log1p(-r)+r*(d.beta/d.se)**2)
def post(x,y,p12):
    a=np.r_[-np.inf,np.logaddexp.accumulate(y)[:-1]]
    b=np.r_[np.logaddexp.accumulate(y[::-1])[::-1][1:],-np.inf]
    return softmax(np.array([0,logsumexp(x)+np.log(1e-4),logsumexp(y)+np.log(1e-4),
        logsumexp(x+np.logaddexp(a,b))+np.log(1e-8),logsumexp(x+y)+np.log(p12)]))
rows=[];matched=[];diagnostics=[]
for radius in [100000,50000]:
    for code,full in disease.items():
        view=lambda d:d[abs(d.index.get_level_values(0)-center)<=radius]
        ra=view(full)
        ix=ra.index
        for d in inputs.values():ix=ix.intersection(view(d).index)
        ix=ix[(g.loc[ix].ref==ra.loc[ix].ref)&(g.loc[ix].alt==ra.loc[ix].alt)]
        assert (center,"rs34536443") in ix
        for name,d in inputs.items():
            q=view(d)
            for sd in [.075,.15,.3]:
                f=bf(q,sd);h=bf(ra,.2)
                label=f"{code}_{radius}_{name}_{sd}"
                x=f.loc[ix].values;y=h.loc[ix].values
                mq=np.exp(logsumexp(x)-logsumexp(f));mg=np.exp(logsumexp(y)-logsumexp(h))
                eligible=f[~f.index.get_level_values(1).isin(indel_ids)]
                assert len(ix.difference(eligible.index))==0
                mq_snp=np.exp(logsumexp(x)-logsumexp(eligible))
                passed=min(mq,mg)>=.9
                diagnostics.append(dict(comparison=label,n_qtl=len(q),known_indels=len(f)-len(eligible),n_RA=len(ra),n_match=len(ix),within_qtl=mq,within_RA=mg,pass90=passed,posthoc_nonindel_mass=mq_snp,posthoc_pass=min(mq_snp,mg)>=.9,
                    lead_qtl=f.idxmax()[1],lead_RA=h.idxmax()[1],max_qtl_bf=np.exp(max(x)),max_RA_bf=np.exp(max(y))))
                matched.append(pd.DataFrame(dict(comparison=label,variant=ix.get_level_values(1),position=ix.get_level_values(0),qtl=x,ra=y)))
                for prior in (1e-6,5e-6,1e-5):
                    prob=post(x,y,prior)
                    rows.append(dict(comparison=label,study=code,radius=radius,readout=name,priorSD=sd,p12=prior,shared=len(ix),
                       pass90=passed,posthoc_pass=min(mq_snp,mg)>=.9,**dict(zip(["H0","H1","H2","H3","H4"],prob))))
ans=pd.DataFrame(rows)
ans.to_csv(root/"coloc.csv",index=False)
pd.concat(matched).to_csv(root/"matched.csv.gz",index=False,compression={"method":"gzip","mtime":0})
cov=pd.DataFrame(diagnostics)
cov.to_csv(root/"coverage.csv",index=False)
print(cov[cov.comparison.str.endswith("_0.15")].to_string(index=False))
print(ans.query("p12==1e-5 & priorSD==0.15")[["study","radius","readout","pass90","H1","H2","H3","H4"]].to_string(index=False))
