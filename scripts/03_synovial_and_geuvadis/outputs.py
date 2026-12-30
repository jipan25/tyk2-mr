"""Assemble aggregate-only molecular tables and a result figure from derived records."""
import os
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
out=root/"results"
ref=pd.read_csv(root/"reference.csv")
ref=ref[ref.dataset_id.isin(["QTD000024","QTD000034","QTD000329","QTD000359"]) &
        ref.molecular_trait_id.eq("ENSG00000105397.grp_2.contained.ENST00000525976")]
assert len(ref)==4 and (ref.alt=="C").all() and (ref.beta<0).all()
ref[['dataset_id','study','context','molecular_trait_id','variant','alt','beta','se','pvalue','an']].to_csv(out/'Discovery_direction.csv',index=False)
reg=pd.read_csv(out/'QTL_Coverage.csv')
raw=pd.read_csv(out/'Retrieved_TYK2_Rows.csv')
g=raw[raw.molecular_trait_id=='ENSG00000105397']
reg=reg.merge(g[['dataset','beta','se','pvalue','an','r2']],how='left',on='dataset',validate='one_to_one')
reg['interpretation']=np.where(reg.method=="ge","Total expression only, not a splice test",
    "No exact target row returned; not a negative test")
reg.to_csv(out/'QTL_Lookups.csv',index=False)
target=pd.read_csv(out/"GEUVADIS_Contrasts.csv")
target['variant']="rs34536443"
target['allele']="C"
target['role']="sensitivity"
target.loc[0,'role']="exploratory junction test"
ctrl=pd.read_csv(out/"Exon8_Control.csv")
ctrl['variant']="rs2304256"
ctrl['allele']="A"
ctrl['role']="post hoc positive control"
pd.concat([target,ctrl],ignore_index=True).to_csv(out/'Donor_tests.csv',index=False)

syn=pd.read_csv(out/"Synovial_Support.csv")
assert len(syn)==21
fig=plt.figure(figsize=(8.4,7.2))
ink,primary,second,neutral='#19384a','#007d76','#a64d2c','#607685'
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,
                     'axes.spines.right':False,'axes.spines.left':False,'pdf.fonttype':42,
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink})
fig.text(.025,.963,"A   TYK2 splice junctions in synovial RNA",fontsize=13,weight='bold')
fig.text(.025,.920,"GSE89408   /   41 rheumatoid arthritis biopsies represented in recount3",fontsize=10)
ax=fig.add_axes([.06,.60,.47,.29])
ax.set(xlim=(0,10),ylim=(-1.3,2.1))
ax.axis('off')
for i,x in enumerate([1.4,5.,8.6]):
    ax.add_patch(plt.Rectangle((x-.82,-.24),1.64,.48,color=ink if i!=1 else primary))
    ax.text(x,0,'Exon '+str(23+i),ha='center',va='center',size=9,color='white',weight='bold')
for l,r,y,txt in [(2.22,7.78,1.15,"23 to 25"),(2.22,4.18,-.69,"23 to 24"),(5.82,7.78,-.69,"24 to 25")]:
    ax.plot([l,(r+l)/2,r],[0,y,0],color=second if y>0 else primary,lw=2)
    ax.text((r+l)/2,y+(.22 if y>0 else -.25),txt,ha='center',va='center',size=9)
ax.plot([2.00,2.00],[.27,.72],color=second,lw=1.4)
ax.text(2,.81,'P1104A',ha='center',size=9)
ax.text(5,1.83,'Transcript order (not to scale)',ha='center',size=9,color=neutral)
s=syn[(syn.series=='GSE89408')&(syn.group=='RA')].set_index('junction')
ax=fig.add_axes([.565,.62,.419,.256]);ax.axis('off')
tb=ax.table(cellText=[[n,*[int(s.loc[k,'ge'+str(m)]) for m in (1,2,5)]] for n,k in
                        [('23 to 25','skip'),('23 to 24','inc23'),('24 to 25','inc25')]],
            colLabels=['Junction','>=1','>=2','>=5'],cellLoc='center',colWidths=[.34,.21,.21,.21],
            bbox=[0,.03,1,.80])
tb.auto_set_font_size(False);tb.set_fontsize(10)
for (i,j),cell in tb.get_celld().items():
    cell.set_edgecolor('white')
    cell.set_facecolor(ink if i==0 else '#faede8' if i==1 else '#e2f0ef')
    if i==0:cell.get_text().set_color('white')
ax.text(.50,.935,'Biopsies by supporting read count',ha='center',size=9)
fig.text(.025,.536,"B   Carrier differences in lymphoblastoid cell lines",fontsize=13,weight='bold')
fig.text(.025,.491,"GEUVADIS   /   population-stratified difference in local skipping fraction",fontsize=10)
ax=fig.add_axes([.34,.19,.60,.238])
for i,(d,col) in enumerate([(target.iloc[0],primary),(ctrl.iloc[0],second)]):
    ax.errorbar(d.difference_pp,i,xerr=[[d.difference_pp-d.lo],[d.hi-d.difference_pp]],
                color=col,fmt='o',lw=2,ms=7,capsize=4)
    ax.text(d.difference_pp,i+.21,f'{d.difference_pp:+.3f} [{d.lo:+.3f}, {d.hi:+.3f}]',ha='center',color=col,size=9)
ax.axvline(0,lw=.9,color=neutral,ls='--',zorder=0)
ax.set(yticks=[0,1],yticklabels=['Exon 24: rs34536443\n21 carriers / 359 donors','Exon 8: rs2304256\n164 carriers / 349 donors'],
       xlabel='Carrier minus noncarrier difference (percentage points)',xlim=(-.93,.63),ylim=(1.5,-.5))
ax.tick_params(axis='y',length=0)
fig.text(.025,.065,'Intervals: stratified donor bootstrap (95%). Exon 8 was a post hoc assay control.',size=9)
fig.text(.025,.030,'The panels use different studies. The synovial samples were not linked to genotypes.',size=9)
for ext in ['pdf','png','tiff']:
    fig.savefig(out/('Figure_4_Junctions.'+ext),dpi=350,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
plt.close(fig)
