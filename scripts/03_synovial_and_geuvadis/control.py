"""Post hoc positive control, overlap audit and limited precision checks."""
from validate import data,tsv,root,out,coords,contrast,df,eur,syn
import numpy as np
import pandas as pd
import gzip

cf=data("rs2304256")
assert cf["name"]=="rs2304256" and cf["mappings"][0]["allele_string"]=="C/A"
gen={k.split(":")[-1]:g for k,g in cf["records"] if k.startswith('1000GENOMES:phase_3:')}
assert len(gen)==2504
runs=df[['run','donor']].copy()
ids={r['external_id']:r['rail_id'] for r in tsv(gzip.open(root/'geu.tsv.gz','rt').read())}
for name,up,down in [('skip',7,9),('inc23',7,8),('inc25',8,9)]:
    a,b=coords[down][1]+1,coords[up][0]-1
    path,code,text=data('exon8')[f'{a}-{b}']
    r,=tsv(text)
    assert code==200 and r['strand']=='-' and int(r['start'])==a and int(r['end'])==b
    reads=dict((key,int(n)) for key,n in (s.split(':') for s in r['samples'].split(',') if s))
    assert len(reads)==int(r['samples_count']) and sum(reads.values())==int(r['coverage_sum'])
    runs[name]=runs.run.map(ids).map(reads).fillna(0).astype(int)
control=runs.groupby('donor',as_index=False)[['skip','inc23','inc25']].sum().merge(eur[['donor','population']],validate='one_to_one')
assert len(control)==len(eur) and control.donor.map(gen).str.fullmatch('[CA][|/][CA]').all()
control['carrier']=control.donor.map(gen).str.contains('A')
c=contrast(control,"inc23",20,True,diagnostic="Exon8")
c['junction']='inc7_to_8'
print("Positive control",c)
pd.DataFrame([c]).to_csv(out/'Exon8_Control.csv',index=False)

def series_rows(key):
    subjects=tsv(next(v[2] for k,v in data(key).items() if 'sra.sra.' in k))
    return pd.DataFrame([dict(run=r['external_id'],spots=r['run_total_spots'],bases=r['sample_bases']) for r in subjects]).merge(syn,on='run',validate='one_to_one')
s1,s2=series_rows('synovial'),series_rows('extra')
same=s1.merge(s2,on=['spots','bases'],suffixes=['_A','_B'])
same['identical_3_junctions']=np.logical_and.reduce([same[k+'_A']==same[k+'_B'] for k in ['skip','inc23','inc25']])
same[['gsm_A','gsm_B','run_A','run_B','spots','bases','identical_3_junctions']].to_csv(out/'Possible_Overlap.csv',index=False)
base=s2.query("group=='Baseline' and run not in @same.run_B")
print("Overlaps",len(same),same.identical_3_junctions.sum(),"After flags",len(base),base.skip.sum(),(base.skip>0).sum())
agg=[]
for label, sub in [('all_baseline',s2.query("group=='Baseline'")),('exclude_matching_fingerprints',base)]:
    agg.append(dict(rule=label,n=len(sub),ge1=(sub.skip>0).sum(),ge2=(sub.skip>=2).sum(),ge5=(sub.skip>=5).sum(),reads=sub.skip.sum()))
pd.DataFrame(agg).to_csv(out/'Baseline_Fingerprint_Check.csv',index=False)

# Descriptive attrition experiment: reduce the common control allele to the
# target carrier count per population. Hold the available control noncarriers.
def enough(f):
    return f[(f.skip+f.inc23>=20)&(f.inc23>0)].copy()

target= enough(eur)
reference=enough(control)
sizes=target[target.carrier].population.value_counts()
rng=np.random.default_rng(144120)
draws=2000
null=np.zeros((draws,999))
observed=np.zeros(draws)
total_w=0.
for pop,n in sizes.items():
    group=reference[reference.population==pop]
    frac=100*group.skip/(group.skip+group.inc23)
    yes=frac[group.carrier].to_numpy()
    no=frac[~group.carrier].to_numpy()
    m=len(no)
    assert len(yes)>=n and m>0
    weight=n*m/(n+m)
    total_w+=weight
    taken=np.argsort(rng.random((draws,len(yes))),axis=1)[:,:n]
    sampled=yes[taken]
    observed+=weight*(sampled.mean(axis=1)-no.mean())
    pool=np.c_[sampled,np.broadcast_to(no,(draws,m))]
    # A new stratified permutation sample is drawn inside each subsample.
    for i in range(0,draws,40):
        v=pool[i:i+40]
        picked=np.argpartition(rng.random((len(v),999,n+m)),n-1,axis=2)[:,:,:n]
        s=np.take_along_axis(v[:,None,:],picked,axis=2).sum(axis=2)
        null[i:i+40]+=weight*(s/n-(v.sum(axis=1)[:,None]-s)/m)
pvals=(1+(np.abs(null)>=np.abs(observed[:,None])-1e-12).sum(axis=1))/1000
print('Reduced control:',sum(sizes),len(reference[~reference.carrier]),(pvals<.05).sum(),np.quantile(observed/total_w,[.025,.5,.975]))
pd.DataFrame(dict(difference_pp=observed/total_w,p_perm=pvals)).to_csv(out/'Carrier_Subsets.csv',index=False)

# Linear-model equivalence and two sensitivity checks on experimental sampling.
checks=[]
for label,frame in [('P1104A_ex24',eur),('rs2304256_ex8',control)]:
    d=enough(frame)
    x=pd.get_dummies(d.population,dtype=float)
    x["carrier"]=d.carrier.astype(float)
    y=100*d.skip/(d.skip+d.inc23)
    for method in ['base','depth','one_run']:
        design=x.copy()
        if method=='depth':
            design['log_depth']=np.log(d.skip+d.inc23)
        elif method=='one_run':
            design=design[d.donor.map(df.donor.value_counts())==1]
        assert np.linalg.matrix_rank(design.values)==design.shape[1]
        b=np.linalg.lstsq(design.values,y.loc[design.index].values,rcond=None)[0]
        val=b[design.columns.get_loc('carrier')]
        if method=='base':
            expected=pd.read_csv(out/'GEUVADIS_Contrasts.csv').iloc[0].difference_pp if label.startswith('P1104A') else c['difference_pp']
            assert abs(val-expected)<1e-10
        checks.append(dict(variant=label,method=method,n=len(design),carriers=int(design.carrier.sum()),difference_pp=val))
pd.DataFrame(checks).to_csv(out/'Model_Checks.csv',index=False)
print(pd.DataFrame(checks))
