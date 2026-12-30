"""Donor-level exploratory assay and source audits. Export aggregates, not genotypes."""
from collections import Counter
import csv
import gzip
import io
import json
from pathlib import Path
import re
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
out = root / "results"
out.mkdir(exist_ok=True)
csv.field_size_limit(6000000)
def data(key):
    return json.loads((root/(key+'.json')).read_text())['value']

def tsv(text):
    return list(csv.DictReader(io.StringIO(text),delimiter='\t',quoting=csv.QUOTE_NONE))

def attrs(row):
    return dict(item.split(';;',1) for item in row['sample_attributes'].split('|') if ';;' in item)

coords = {}
for line in (root/'TYK2_Ensembl105.gtf').read_text().splitlines():
    f=line.split('\t')
    if len(f)==9 and f[2]=='exon' and 'transcript_id "ENST00000525621"' in f[8]:
        assert f[6]=='-'
        coords[int(re.search(r'exon_number "(\d+)"',f[8])[1])]=(int(f[3]),int(f[4]))
events=pd.read_csv(root/'TYK2_grp2_Contained_Structure_Summary.csv')
junctions={}
info=[]
for tag,up,down in [('skip',23,25),('inc23',23,24),('inc25',24,25)]:
    left,right=coords[down][1],coords[up][0]
    key=f"{left+1}-{right-1}"
    url,code,text=data("junctions")[key]
    row,=tsv(text)
    assert code==200 and row['chromosome']=='chr19' and row['strand']=='-'
    assert (int(row['start']),int(row['end']))==(left+1,right-1)
    pairs=[x.split(':') for x in row['samples'].split(',') if x]
    counts={i:int(n) for i,n in pairs}
    assert len(pairs)==len(counts)==int(row['samples_count']) and sum(counts.values())==int(row['coverage_sum'])
    check,=tsv(data('snap_summary')[key][2])
    assert all(check[c]==row[c] for c in check)
    junctions[tag]=counts
    model_ids=[x.event_id for x in events.itertuples() if f"-{left};{right}-" in x.intervals_ascending_genomic]
    info.append(dict(junction=tag,intron=key,negative_strand=True,models=len(model_ids),
                     model_names='|'.join(model_ids),records=len(counts),reads=sum(counts.values())))
assert any(x.endswith('ENST00000525976') for x in info[0]['model_names'].split('|'))
pd.DataFrame(info).to_csv(out/'Junction_Definitions.csv',index=False)

def tally(row):
    return {k:v.get(row['rail_id'],0) for k,v in junctions.items()}

# Source metadata and full sample lists are checked before grouping.
all_syn=[]
coverage=[]
for key,series,project in [('synovial','GSE89408','SRP092408'),('extra','GSE97165','SRP102685')]:
    soft=data('geo_samples')[series][2]
    geo={x.splitlines()[0].strip():x for x in soft.split('^SAMPLE = ')[1:]}
    assert set(geo)==set(re.findall(r'!Series_sample_id = (GSM\d+)',data('series')[series]))
    sample_rows=tsv(next(v[2] for k,v in data(key).items() if 'sra.sra.' in k))
    assert len({r['sample_acc'] for r in sample_rows})==len(sample_rows)
    for r in sample_rows:
        gsm=r['experiment_title'].split(':')[0]
        assert r['study']==project and r['experiment_acc'] in geo[gsm]
        a=attrs(r)
        assert a['disease'] in geo[gsm] and 'synovial biopsy' in geo[gsm]
        group=a['disease']
        if series=='GSE97165':
            group=a['time point']
            assert group in geo[gsm]
        elif group.startswith('Rheumatoid arthritis'):
            group='RA'
        all_syn.append(dict(series=series,gsm=gsm,run=r['external_id'],subject=a.get("subject number",gsm),
                            group=group,**tally(r)))
    coverage.append(dict(series=series,geo=len(geo),represented=len(sample_rows)))
syn=pd.DataFrame(all_syn)
assert not syn.duplicated(['series','subject','group']).any()
syn.to_csv(out/'Synovial_Libraries.csv',index=False)
summary=[]
for (series,group),g in syn.groupby(['series','group']):
    for key in junctions:
        v=g[key]
        summary.append(dict(series=series,group=group,junction=key,n=len(v),reads=v.sum(),
                            ge1=(v>=1).sum(),ge2=(v>=2).sum(),ge5=(v>=5).sum(),max=v.max()))
pd.DataFrame(summary).to_csv(out/'Synovial_Support.csv',index=False)
pd.DataFrame(coverage).to_csv(out/'Synovial_Coverage.csv',index=False)
t=syn.query("series=='GSE97165'").pivot(index='subject',columns='group',values='skip').dropna()
pairs=pd.crosstab(t['Baseline']>0,t['6 mo tDMARD']>0)
pairs.to_csv(out/'Paired_Detection.csv')
print('Synovial paired counts:',pairs)
print(pd.DataFrame(summary).query("junction=='skip'").to_string(index=False))

# Never use another tissue/event as a replacement for a missing row.
meta=pd.read_csv(root/'datasets.tsv',sep='\t').set_index('dataset_id')
audit=[]
fixed=[]
for key,d in data('qtl').items():
    assert d['url']==meta.loc[key,'ftp_path'].replace('ftp://','https://')
    assert d['min']<=10352442<=d['max']
    matches=tsv('\n'.join([d['header']]+d['result']))
    assert all(x['variant']=='chr19_10352442_G_C' and x['alt']=='C' and x['ref']=='G' for x in matches)
    subset=[x for x in matches if 'ENSG00000105397' in x['gene_id'] or
            any(str(edge) in x['molecular_trait_id'] for edge in range(10350966,10350971)) or
            re.search('1035116[1-3]|1035243[3-5]',x['molecular_trait_id'])]
    for r in subset:
        fixed.append(dict(dataset=key,**r))
    target=[x for x in matches if x["molecular_trait_id"]=="ENSG00000105397.grp_2.contained.ENST00000525976"]
    audit.append(dict(dataset=key,study=meta.loc[key,'study_label'],sample=meta.loc[key,'sample_group'],
                      method=meta.loc[key,'quant_method'],n_meta=meta.loc[key,'sample_size'],
                      point_rows=len(matches),related_rows=len(subset),same_event_rows=len(target)))
assert len(audit)==15
pd.DataFrame(audit).to_csv(out/'QTL_Coverage.csv',index=False)
pd.DataFrame(fixed).to_csv(out/'Retrieved_TYK2_Rows.csv',index=False)

# GEUVADIS: one observation per cell-line donor. Phase 3 genotypes are not inferred from RNA.
g=data("rs34536443")
assert g['name']=='rs34536443' and g['mappings'][0]['allele_string']=='G/C'
gen={key.split(':')[-1]:gt for key,gt in g['records'] if key.startswith('1000GENOMES:phase_3:')}
panel=pd.read_csv(root/'panel.tsv',sep='\t').set_index("sample")
assert len(gen)==2504 and panel.index.is_unique
raw=[]
for r in tsv(gzip.open(root/'geu.tsv.gz','rt').read()):
    donor=r['sample_title'].split(':')[1]
    a=attrs(r)
    assert r['study']=='ERP001942' and donor==a["Title"]
    if donor in gen:
        assert a['population']==panel.loc[donor,'pop']
    raw.append(dict(donor=donor,run=r['external_id'],population=a['population'],**tally(r)))
df=pd.DataFrame(raw)
assert df.run.is_unique and df.groupby("donor").population.nunique().max()==1
donors=df.groupby(['donor','population'],as_index=False)[list(junctions)].sum()
donors['gt']=donors.donor.map(gen)
donors['ancestry']=donors.donor.map(panel.super_pop)
print('runs, donors, genotyped',len(df),len(donors),donors['gt'].notna().sum())
print(pd.crosstab(donors.population,donors['gt'].fillna('missing')))
eur=donors[donors.ancestry.eq('EUR') & donors['gt'].notna()].copy()
assert eur['gt'].str.fullmatch(r'[GC][|/][GC]').all()
eur['carrier']=eur['gt'].str.contains("C")
pd.crosstab(eur.population,eur.carrier).to_csv(out/'EUR_Donor_Groups.csv')
def contrast(frame,y,depth,main=False,diagnostic="Group"):
    den=frame['skip']+frame[y]
    eligible=frame.loc[(den>=depth)&(frame[y]>0)].copy()
    eligible['score']=100*eligible.skip/den.loc[eligible.index]
    strata=[]; groups=[]
    for pop,sub in eligible.groupby("population"):
        v=sub.score.values
        a=v[sub.carrier.values]; b=v[~sub.carrier.values]
        if not len(a) or not len(b):continue
        strata.append((len(a)*len(b)/len(v),a,b))
        groups.append(sub)
    if not groups: return dict(status='no_informative_strata')
    actual=pd.concat(groups)
    weights=np.array([s[0] for s in strata])
    weights/=weights.sum()
    delta=sum(w*(a.mean()-b.mean()) for w,(_,a,b) in zip(weights,strata))
    res=dict(junction=y,depth=depth,eligible=len(eligible),included=len(actual),strata=len(groups),
             carriers=int(actual.carrier.sum()),carrier_skip_positive=int((actual.carrier & actual.skip.gt(0)).sum()),
             other_skip_positive=int((~actual.carrier & actual.skip.gt(0)).sum()),difference_pp=delta)
    if main:
        rng=np.random.default_rng(121326)
        null=np.zeros(99999); boot=np.zeros(20000)
        for w,(_,a,b) in zip(weights,strata):
            v=np.r_[a,b]
            for i in range(0,len(null),1000):
                index=np.argpartition(rng.random((min(len(null)-i,1000),len(v))),len(a)-1,axis=1)[:,:len(a)]
                total=v[index].sum(axis=1)
                null[i:i+1000]+=w*(total/len(a)-(v.sum()-total)/len(b))
            boot+=w*(rng.choice(a,(len(boot),len(a))).mean(axis=1)-rng.choice(b,(len(boot),len(b))).mean(axis=1))
        res.update(p_perm=(1+sum(abs(null)>=abs(delta)-1e-12))/100000,
                   lo=np.quantile(boot,.025),hi=np.quantile(boot,.975))
        actual['canonical_balance']=actual.inc23/(actual.inc23+actual.inc25)
        actual['depth']=actual.skip+actual.inc23
        actual.groupby("carrier")[['score','depth','canonical_balance']].agg(['mean','median','count']).to_csv(out/(diagnostic+'_Diagnostics.csv'))
    return res
results=pd.DataFrame([contrast(eur,j,k,j=='inc23' and k==20) for j in ['inc23','inc25'] for k in [20,10,50]])
results.to_csv(out/'GEUVADIS_Contrasts.csv',index=False)
print(results.to_string(index=False))
print(eur.groupby('carrier')[['skip','inc23','inc25']].sum())
