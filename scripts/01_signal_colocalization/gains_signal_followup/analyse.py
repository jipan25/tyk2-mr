"""Frozen GAinS L1 vs previously audited disease signals. All log BFs are natural logs."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp, softmax
root=Path(__file__).resolve().parent
prev=root.parent/"TYK2_independent_validation_2026-12-15"
fg=root.parent/"source_results/molecular_qtl_followup/derived_finemap"
eu=root.parent/"post_rejection_2026-11-06/results/external_ra_2022"
target="ENSG00000105397.grp_2.contained.ENST00000525976"
p="chr19_10352442_G_C"
q=pd.read_csv(root/"GAinS_lbf_variable.csv")
assert q.molecular_trait_id.eq(target).all() and q.variant.is_unique and len(q)==7190
q=q.set_index("variant").lbf_variable1
assert q.idxmax()==p
cs=pd.read_csv(prev/"GAinS_credible_sets.csv").query("molecular_trait_id==@target")
assert len(cs)==1 and cs.cs_id.iloc[0].endswith("_L1")
assert abs(softmax(q)[q.index.get_loc(p)]-cs.pip.iloc[0])<1e-7
outcomes={}
for code in ["M13_RHEUMA","RHEUMA_SEROPOS_STRICT"]:
    d=pd.read_csv(fg/f"finngen_R13_{code}.SUSIE.TYK2_region.tsv.gz",sep="\t").set_index("rsid")
    assert len(d)==22289 and d.index.is_unique and d.region.nunique()==1
    for i in (1,2):
        l=d[f"lbf_variable{i}"]
        assert np.max(abs(softmax(l)-d[f"alpha{i}"].values))<1e-7
        outcomes[f"{code}_CS{i}"]=l
for code in ["GCST90132223","GCST90132226"]:
    d=pd.read_csv(eu/f"{code}_chr19_8_12Mb_GRCh37.tsv.gz",sep="\t")
    d=d[d.base_pair_location_grch38.between(9380572,11380572)].copy()
    # Preserve unresolved copy-number alleles in total mass, never match them to molecular variants.
    d.index="chr19_"+d.base_pair_location_grch38.astype(int).astype(str)+"_"+d.other_allele+"_"+d.effect_allele.fillna("UNRESOLVED")
    assert d.index.is_unique and d.standard_error.gt(0).all() and d.loc[p,"variant_id"]=="rs34536443"
    r=.2**2/(d.standard_error**2+.2**2)
    outcomes[code+"_marginal"]=.5*(np.log1p(-r)+r*(d.beta/d.standard_error)**2)

def calc(x,y,prior):
    # H3 excludes every same-variant pairing, without subtracting nearly equal numbers.
    prefix=np.logaddexp.accumulate(y)
    suffix=np.logaddexp.accumulate(y[::-1])[::-1]
    distinct=logsumexp(x+np.logaddexp(np.r_[-np.inf,prefix[:-1]],np.r_[suffix[1:],-np.inf]))
    logh=[0,np.log(1e-4)+logsumexp(x),np.log(1e-4)+logsumexp(y),
          np.log(1e-8)+distinct,np.log(prior)+logsumexp(x+y)]
    return softmax(logh)
masks={"all":q.index,"omit_P1104A":q.index.drop(p)}
if (root/"GAinS_cc.csv").exists():
    cc=pd.read_csv(root/"GAinS_cc.csv")
    assert cc.molecular_trait_id.eq(target).all() and cc.groupby("variant").r2.nunique().max()==1
    cc=cc.drop_duplicates("variant").set_index("variant")
    assert set(cc.index)==set(q.index) and abs(cc.loc[p,"r2"]-.50285)<1e-6
    for floor in [.8,.9]:
        masks["quality_"+str(floor)]=cc.index[cc.r2>=floor]
    top=cc.loc[q.nlargest(10).index,["rsid","r2","beta","se","pvalue"]].copy()
    top["alpha"]=np.exp(q.loc[top.index]-logsumexp(q))
    top.to_csv(root/"GAinS_top.csv")
coverage=[];results=[];merged=[]
for label,y in outcomes.items():
    assert p in y.index and np.isfinite(y).all()
    for mask,ids in masks.items():
        ix=ids.intersection(y.index)
        x1=q.loc[ix].to_numpy();y1=y.loc[ix].to_numpy()
        mq=np.exp(logsumexp(x1)-logsumexp(q));mg=np.exp(logsumexp(y1)-logsumexp(y))
        valid=min(mq,mg)>=.9
        coverage.append(dict(comparison=label,mask=mask,n_qtl=len(q),n_ra=len(y),n_eligible=len(ids),
                      shared=len(ix),mass_qtl=mq,mass_ra=mg,qualified=valid))
        if not valid:continue
        assert mask=="all"
        merged.append(pd.DataFrame(dict(comparison=label,variant=ix,qtl=x1,ra=y1)))
        for p12 in [1e-6,5e-6,1e-5]:
            h=calc(x1,y1,p12)
            assert abs(sum(h)-1)<1e-10
            results.append(dict(comparison=label,p12=p12,**{f"H{i}":v for i,v in enumerate(h)},
                P1104A_given_H4=softmax(x1+y1)[ix.get_loc(p)]))
pd.DataFrame(coverage).to_csv(root/"overlap.csv",index=False)
pd.DataFrame(results).to_csv(root/"coloc.csv",index=False)
pd.concat(merged).to_csv(root/"matched.csv.gz",index=False,compression={"method":"gzip","mtime":0})
print(pd.DataFrame(coverage).query("mask=='all'").to_string(index=False))
print(pd.DataFrame(results).query("p12==1e-5").to_string(index=False))
