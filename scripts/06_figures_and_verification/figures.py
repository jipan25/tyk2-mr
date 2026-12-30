"""Build four review figures from the checksum-locked aggregate tables."""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,PathPatch
from matplotlib.path import Path as Curve
from matplotlib.backends.backend_pdf import PdfPages
ROOT=Path(__file__).resolve().parent
out=ROOT/"figures"
out.mkdir(exist_ok=True)
inputs=json.loads((ROOT/"freeze.json").read_text())["inputs"]
def data(key):
    p=ROOT/"snapshot"/(key+".csv")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==inputs[key]["sha256"]
    return pd.read_csv(p)
ink="#172F39";teal="#286B63";red="#964831";blue="#466A84";soft="#E7F1F0";gray="#516671"
plt.rcParams.update({"font.family":"Arial","pdf.fonttype":42,"svg.fonttype":"none","font.size":9,
"text.color":ink,"axes.labelcolor":ink,"xtick.color":gray,"ytick.color":gray,
"axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,"axes.edgecolor":"#B4C2C7",
"axes.axisbelow":True,"axes.grid.axis":"x","grid.color":"#DFE6E7","ytick.major.size":0,"xtick.major.size":3})
bundle=PdfPages(ROOT/"Figures_for_PI.pdf")
def canvas():
    return plt.figure(figsize=(7.45,6.3),facecolor="white")
def label(f,y,s,x=.042,sz=10.8,color=ink,bold=True):
    f.text(x,y,s,fontsize=sz,color=color,weight="bold" if bold else "normal",va="center")
def note(f,y,s,**kwargs):label(f,y,s,sz=8.6,bold=False,color=gray,**kwargs)
def save(f,num):
    f.canvas.draw()
    for t in f.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text():continue
        box=t.get_window_extent(f.canvas.get_renderer()).transformed(f.transFigure.inverted())
        assert box.x0>=-.002 and box.x1<=1.002 and box.y0>=-.002 and box.y1<=1.002,(t.get_text(),box)
    bundle.savefig(f)
    for ext in ["pdf","svg","png","preview.png"]:
        f.savefig(out/f"Figure_{num}.{ext}",dpi=180 if ext.startswith("preview") else 600,facecolor="white")
    plt.close(f)
def forest(ax,d,labels,colors):
    for i,(r,c) in enumerate(zip(d,colors)):
        v,lo,hi=r
        ax.errorbar(v,i,xerr=[[v-lo],[hi-v]],fmt="o",color=c,capsize=3,lw=1.5,ms=5)
        ax.text(1.06,i,f"{v:+.3f}  ({lo:+.3f}, {hi:+.3f})",fontsize=8.4,transform=ax.get_yaxis_transform(),va="center")
    ax.set(yticks=range(len(d)),yticklabels=labels,ylim=(len(d)-.5,-.5))
    ax.axvline(0,color=gray,ls="--",lw=.8)
    ax.grid(True)
    ax.text(1.06,1.02,"Estimate (95% interval)",fontsize=8.5,weight="bold",transform=ax.transAxes)
f=canvas()
label(f,.953,"A   Relative TYK2 event usage per rs34536443 C allele")
d=data("effects")
a=f.add_axes([.326,.647,.334,.229])
a.set(xlim=(-1.85,.08),xticks=[-1.8,-1.2,-.6,0])
forest(a,d[["beta","lo","hi"]].values,["BLUEPRINT  /  Monocytes","BLUEPRINT  /  CD4 T cells","GTEx  /  Spleen","GTEx  /  Whole blood","GAinS  /  Leukocytes"],[blue,blue,blue,blue,teal])
note(f,.565,"Source-specific beta scales. GAinS is an external sepsis cohort, not a rheumatoid arthritis cohort.")
label(f,.493,"B   GAinS event and individual FinnGen disease signals")
q=data("gains").query("p12==1e-5").set_index("comparison")
for j,head in enumerate(["FinnGen endpoint","Primary signal (H4)","Second signal (H4)"]):
    label(f,.431,head,[.045,.405,.7][j],9,gray)
for i,(code,s) in enumerate([("M13_RHEUMA","Broad RA"),("RHEUMA_SEROPOS_STRICT","Strict seropositive RA")]):
    y=.37-i*.064
    label(f,y,s,.045,9.3,ink,False)
    for x,h in [(.405,1),(.70,2)]:
        v=q.loc[code+"_CS"+str(h),"H4"]
        f.add_artist(Rectangle((x-.008,y-.026),.23,.05,transform=f.transFigure,facecolor=soft if h==1 else "#EFF2F5"))
        label(f,y,f"{v:.6f}" if v>.5 else f"{v:.2e}",x,9.6,teal if h==1 else blue)
label(f,.227,"C   Imputation quality of the leading GAinS variants")
for i,r in data("quality").head(3).iterrows():
    x=.046+i*.311
    label(f,.166,r.rsid,x,9.4,red)
    note(f,.122,f"Weight {r.alpha:.5f}    r² {r.r2:.3f}",x=x)
note(f,.048,"At r² ≥ 0.80 the retained variants fail the 90% overlap criterion. H4 does not estimate RNA mediation.")
save(f,1)

f=canvas()
label(f,.951,"A   The event model omits the 111-base segment annotated as exon 24")
note(f,.898,"Schematic in transcription order  /  ENST00000525621 numbering  /  not to scale")
ax=f.add_axes([.04,.577,.93,.295]);ax.axis("off");ax.set(xlim=(0,1),ylim=(0,1))
xs=[.30,.49,.68,.87]
for j,(name,y,c) in enumerate([("Comparator",.66,blue),("Selected event",.24,teal)]):
    ax.text(.005,y,name,weight="bold",va="center")
    ax.plot([xs[0],xs[-1]],[y,y],lw=1,color=c,zorder=0)
    for i,x in enumerate(xs):
        if j==1 and i==2:continue
        ax.add_patch(Rectangle((x-.06,y-.094),.12,.188,facecolor=red if i==2 else c))
        ax.text(x,y,str(22+i),color="white",va="center",ha="center",weight="bold")
ax.add_patch(Rectangle((.55,.214),.26,.053,facecolor="white",edgecolor="none"))
ax.add_patch(PathPatch(Curve([(.55,.24),(.62,.47),(.74,.47),(.81,.24)],[1,4,4,4]),fill=False,lw=1.7,color=teal))
ax.text(.68,.066,"23 to 25",ha="center",color=teal,weight="bold")
ax.text(.49,.898,"P1104A",va="center",ha="center",weight="bold",color=red)
ax.plot([.49,.49],[.82,.76],color=red)
label(f,.54,"B   Junctions within the same txrevise group")
identity=data("identity")
for j,(name,key) in enumerate([("23 to 25","A_23_25"),("22 to 23","B_22_23")]):
    y=.473-j*.061
    label(f,y,name,.045,9)
    for i,v in enumerate(identity[key]):
        f.add_artist(Rectangle((.21+i*.043,y-.015),.034,.031,transform=f.transFigure,facecolor=teal if v else "#DDE5E8"))
    label(f,y,f"{identity[key].sum()} / {len(identity)}",.875,9.5)
note(f,.355,"Each column is one model; green indicates a matching junction. These are not donor frequencies.")
label(f,.29,"C   Ordered junctions in the TRAILS splice chain")
chain=data("chains")
assert chain.txrevise_segment.notna().tolist()==[False]*5+[True]*18
for i,(name,col) in enumerate([("Selected event","txrevise_segment"),("NK  /  retained after filtering","NK_SR-filtered"),("B  /  before filtering only","BC_Reduced")]):
    y=.231-i*.049
    matches=chain[col]==chain.TRAILS
    for k,val in enumerate(matches):
        color=red if k==22 else (teal if i==0 else blue)
        f.add_artist(Rectangle((.393+.02*k,y-.013),.016,.026,transform=f.transFigure,facecolor=color if val else "#E5EBEE"))
    label(f,y,name,.045,8.7,ink,False)
    label(f,y,f"{sum(matches)} / {chain[col].count()}",.875,9)
note(f,.077,"Red: terminal junction (23 to 25), exempt from short-read filtering. Grey: outside the model.")
note(f,.037,"NK and B cells came from the same donor. Transcript ends differ from TRAILS.")
save(f,2)

f=canvas()
label(f,.951,"A   Synovial samples with reads supporting each junction")
s=data("synovium")
sub=s[((s.series=="GSE89408") & (s.group=="RA"))|((s.series=="GSE97165")&(s.group=="Baseline"))]
for i,(name,df) in enumerate(sub.groupby("series",sort=True)):
    x=.045+i*.48
    label(f,.879,name+("  /  RA subset" if i==0 else "  /  Baseline"),x,9.8)
    for k,h in enumerate(["Reads","≥1","≥2","≥5"]):
        label(f,.822,h,x+[0,.144,.246,.35][k],9,gray)
    for j,(typ,desc) in enumerate([("skip","23 to 25"),("inc23","23 to 24"),("inc25","24 to 25")]):
        row=df[df.junction==typ].iloc[0]
        y=.765-.064*j
        label(f,y,desc,x,9,red if j==0 else blue)
        for k,key in enumerate(["ge1","ge2","ge5"]):
            xp=x+.144+.103*k
            f.add_artist(Rectangle((xp-.009,y-.026),.088,.05,transform=f.transFigure,facecolor="#FAEDE7" if j==0 else soft))
            label(f,y,f"{row[key]}/{row.n}",xp,9,ink,False)
note(f,.572,"Nested thresholds; samples were not genotyped here. Counts do not establish RA specificity.")
label(f,.494,"B   Direct RNA sequencing of primary monocytes")
note(f,.443,"Three healthy donors. Each side of the junction required ≥8 consecutive aligned bases.")
d=data("direct")
for x,h in zip([.047,.203,.42,.615,.81],["Donor","Condition","23 to 25","23 to 24","24 to 25"]):label(f,.384,h,x,9,gray)
for i,r in d.iterrows():
    y=.331-.044*i
    if i%2==0:
        f.add_artist(Rectangle((.04,y-.022),.92,.043,transform=f.transFigure,facecolor="#F1F5F6"))
    for j,(x,h) in enumerate(zip([.047,.203,.42,.615,.81],[r.donor,"Ex vivo" if r.condition=="Ex_vivo" else "LPS, 3 h",r.skip,r.include23,r.include25])):
        label(f,y,str(h),x,9,red if j==2 else ink,j==2)
note(f,.047,"Skipping fraction not estimated: 0 to 3 informative reads per library, below the 20-read requirement.")
save(f,3)

f=canvas()
label(f,.951,"A   Difference in skipping fraction by carrier status in GEUVADIS")
g=data("geuvadis").dropna(subset=["lo"])
ax=f.add_axes([.28,.704,.383,.135])
ax.set(xlim=(-.82,.48),xticks=[-.8,-.6,-.4,-.2,0,.2,.4],xlabel="Carrier minus noncarrier (percentage points)")
forest(ax,g[["difference_pp","lo","hi"]].values,["Exon 24  /  P1104A","Exon 8  /  rs2304256"],[teal,blue])
note(f,.576,"Exon 24: 21 carriers of 359 donors. Exon 8: 164 of 349; post hoc control, not a power calculation.")
label(f,.50,"B   Mean skipping fraction in matched MacroMap samples")
paired=data("paired")
assert paired.matched_depth20.tolist()==[106,106]
note(f,.444,"Same 106 sample pairs and skipping counts; only the denominator changes.")
ax=f.add_axes([.238,.158,.65,.236])
ax.set(xlim=(0,2.25),xticks=[0,.5,1,1.5,2],yticks=[.5,3.1],yticklabels=["Control, 24 h","LPS, 24 h"],ylim=(4.05,-.53),xlabel="Mean of individual fractions (%)")
ax.grid(True)
for j,(col,c,tag) in enumerate([("six_junction_pct",blue,"Six junctions"),("two_junction_pct",teal,"Two junctions")]):
    for i,v in enumerate(paired[col]):
        y=i*2.6+j*.81+.12
        ax.barh(y,v,height=.62,color=c,label=tag if not i else "")
        ax.text(v+.045,y,f"{v:.3f}%",va="center",size=9)
ax.legend(loc="lower left",bbox_to_anchor=(-.05,.97),frameon=False,ncol=2,fontsize=8.5,borderaxespad=0)
note(f,.035,"No genotype-by-stimulus effect was estimated. Marker associations are listed in Table S29.")
save(f,4)
bundle.close()
