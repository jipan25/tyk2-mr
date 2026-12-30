"""Alternate reconstruction from the raw public files, not the first analysis tables."""
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path
import io
import numpy as np
import pandas as pd


r=Path(__file__).resolve().parent
out=r/"results"
def data(f):return json.loads((r/f).read_text())["value"]
def vector(filename,interval):
    text=data(filename)[interval][2]
    x=text.splitlines()[1].split("\t")
    assert x[2:5]==["chr19",*interval.split("-")] and x[6]=="-"
    return pd.Series({int(p.split(":")[0]):int(p.split(":")[1]) for p in x[12].strip(",").split(",")})
geo=pd.read_csv(r/"geu.tsv.gz",sep="\t",usecols=["rail_id","sample_title","library_name","study","external_id"])
geo["sample"]=geo.sample_title.str.replace("GEUV:","",regex=False)
assert geo["sample"].eq(geo.library_name.str.split(".").str[0]).all()
panel=pd.read_csv(r/"panel.tsv",sep="\t").query("super_pop=='EUR'").set_index("sample")
checks=[]
for snp,al,file,sk,inc in [('rs34536443','C','junctions.json','10350969-10352433','10351163-10352433'),
                           ('rs2304256','A','exon8.json','10364772-10365516','10365049-10365516')]:
    raw=data(snp+'.json')
    gen=pd.Series({k.split(':')[2]:int(al in g) for k,g in raw['records'] if k.startswith('1000GENOMES:phase_3:')})
    assert len(gen)==2504
    v=geo.copy()
    for col,j in [('skip',sk),('inc',inc)]:v[col]=v.rail_id.map(vector(file,j)).fillna(0)
    d=v.groupby('sample')[['skip','inc']].sum().join(panel[['pop']],how='inner').join(gen.rename("carrier"),how='inner')
    d=d.query('skip+inc>=20 and inc>0').copy()
    d['ratio']=100*d.skip/(d.skip+d.inc)
    design=np.c_[pd.get_dummies(d['pop'],dtype=float),d.carrier]
    slope=np.linalg.solve(design.T@design,design.T@d.ratio)[-1]
    ref=pd.read_csv(out/'Donor_tests.csv').query('variant==@snp').iloc[0]
    assert abs(slope-ref.difference_pp)<1e-10 and len(d)==ref.included and d.carrier.sum()==ref.carriers
    # Independently randomize the score residuals within population; labels are fixed.
    rng=np.random.default_rng(132612)
    null=np.zeros(19999)
    centered=(d.carrier-d.groupby('pop').carrier.transform('mean')).to_numpy()
    for pop in d['pop'].unique():
        keep=(d['pop']==pop).values
        z=d.loc[keep,'ratio'].to_numpy()
        perm=rng.permuted(np.broadcast_to(z,(len(null),len(z))),axis=1)
        null+=perm@centered[keep]
    null/=centered@centered
    p=(1+np.sum(abs(null)>=abs(slope)-1e-12))/20000
    assert abs(p-ref.p_perm)<.01
    checks.append(dict(variant=snp,n=len(d),effect=slope,verification_p=p))
print(checks)
for name,series in [('synovial','GSE89408'),('extra','GSE97165')]:
    text=next(v[2] for k,v in data(name+'.json').items() if 'sra.sra.' in k)
    x=pd.read_csv(io.StringIO(text),sep='\t',usecols=['rail_id','experiment_title','external_id'])
    x['gsm']=x.experiment_title.str.split(':').str[0]
    d=pd.read_csv(out/'Synovial_Libraries.csv').query("series==@series")
    assert set(x.gsm)==set(d.gsm)
    for field,j in [('skip','10350969-10352433'),('inc23','10351163-10352433'),('inc25','10350969-10351051')]:
        counts=x.set_index('gsm').rail_id.map(vector('junctions.json',j)).fillna(0)
        np.testing.assert_array_equal(d[field].values,counts.loc[d.gsm].values)
qtl=data('qtl.json')
assert len(qtl)==15
for key,source in qtl.items():
    if key in ['QTD000376','QTD000552']:
        assert not any(row.startswith('ENSG00000105397.grp_2.contained.ENST00000525976\t') for row in source['result'])
    if key in ['QTD000377','QTD000553']:
        for row in source['result']:
            coords=row.split('\t')[0].split(':')
            assert not (10350960<=int(coords[1])<=10351170)
s=json.loads((r/'interval.json').read_text())
assert len(s['data'])==s['recordsTotal']==29514
assert not any(x[0]=='TYK2' or 'ENSG00000105397' in str(x) for x in s['data'])
(out/'Independent_check.json').write_text(json.dumps(dict(alternate_recalculation=checks,donor_counts='pass',
     synovial_counts='pass',same_event_tests_available=0,genotype_file_in_release=False),indent=2))
