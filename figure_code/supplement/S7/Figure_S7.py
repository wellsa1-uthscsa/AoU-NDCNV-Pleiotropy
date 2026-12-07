from pathlib import Path
import csv,json,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm
from matplotlib.patches import Patch
R=Path(__file__).resolve().parent; I=R/'inputs'; O=R/'outputs'; O.mkdir(exist_ok=True)
def read(n):
 with (I/n).open() as f: return list(csv.reader(f))
l,a,c=[read(n) for n in ['literature_scores.csv','aou_scores.csv','carrier_annotations.csv']]; labels=[r[0] for r in l[1:]]; assert labels==[r[0] for r in a[1:]]==[r[0] for r in c[1:]]
L=np.array([[int(v) for v in r[1:]] for r in l[1:]]); A=np.array([[np.nan if v=='NA' else int(v) for v in r[1:]] for r in a[1:]])
assert L.shape==A.shape==(20,6); assert np.isin(L,[0,1,2]).all(); assert np.isin(A[np.isfinite(A)],[0,1,2]).all()
for r in c[1:]:
 if r[1]: assert int(r[1])>=20 and abs(float(r[2])-100*int(r[1])/71992)<.00051
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':10,'svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(12.5,9.2)); gs=fig.add_gridspec(1,3,width_ratios=[6,6,1.55],left=.19,right=.98,top=.89,bottom=.22,wspace=.13)
colors=['#eaf0f4','#84b5c7','#235a80']; cmap=ListedColormap(colors); cmap.set_bad('#d0d0d0'); norm=BoundaryNorm([-.5,.5,1.5,2.5],3)
xt=['DD/ID','ASD','ADHD/tic','Psychosis','Mood/mania','Epilepsy']
for i,(mat,title) in enumerate([(L,'Prior literature'),(A,'All of Us')]):
 ax=fig.add_subplot(gs[i]); ax.imshow(np.ma.masked_invalid(mat),cmap=cmap,norm=norm,aspect='auto'); ax.set_title(title,fontsize=13,fontweight='bold',pad=12); ax.set_xticks(range(6),xt,rotation=40,ha='right'); ax.set_yticks(range(20),labels if i==0 else ['']*20); ax.tick_params(length=0,pad=5); ax.set_xticks(np.arange(-.5,6,1),minor=True); ax.set_yticks(np.arange(-.5,20,1),minor=True); ax.grid(which='minor',color='white',linewidth=.75); ax.tick_params(which='minor',bottom=False,left=False); [sp.set_visible(False) for sp in ax.spines.values()]
 for y in range(20):
  for x in range(6):
   v=mat[y,x]; ax.text(x,y,'—' if np.isnan(v) else str(int(v)),ha='center',va='center',color='white' if v==2 else '#222222',fontsize=10)
ax=fig.add_subplot(gs[2]); ax.set_ylim(19.5,-.5); ax.set_xlim(0,1); ax.axis('off'); ax.set_title('AoU carriers\nro30',fontsize=11,fontweight='bold',pad=7)
for y,r in enumerate(c[1:]): ax.text(.02,y,r[3] if r[1] else '—',ha='left',va='center',fontsize=9)
fig.text(.025,.955,'A',fontsize=19,fontweight='bold'); fig.text(.57,.955,'B',fontsize=19,fontweight='bold')
# Two distinct score keys avoid suggesting that evidence scores and association scores are equivalent.
for x,heading,desc in [(.19,'Literature score',['Unclear / not established','Reported / variable','Strong / canonical']),(.58,'AoU score',['No positive enrichment','Positive estimate','Positive, nominal P < 0.05'])]:
 fig.text(x,.12,heading,weight='bold',fontsize=11)
 for j,t in enumerate(desc):
  fig.text(x,.095-j*.025,str(j),ha='center',va='center',color='white' if j==2 else '#222',bbox=dict(facecolor=colors[j],edgecolor='none',boxstyle='square,pad=.2'),fontsize=9); fig.text(x+.022,.095-j*.025,t,va='center',fontsize=9)
fig.text(.58,.02,'—  Not evaluable / suppressed (gray cells); — in carrier column = suppressed',fontsize=8.5)
for ext in ['png','svg','pdf']: fig.savefig(O/f'Figure_S7_NDCNV.{ext}',dpi=600,facecolor='white')
fig.savefig(O/'Figure_S7_preview.png',dpi=120,facecolor='white'); plt.close(fig)
valid=np.isfinite(A); audit={'matrix_shape':list(A.shape),'evaluable_cells':int(valid.sum()),'unavailable_cells':int((~valid).sum()),'evaluable_regions':int(valid.any(axis=1).sum()),'literature_positive_evaluable_cells':int(((L>0)&valid).sum()),'both_positive_cells':int(((L>0)&(A>0)&valid).sum()),'aou_positive_evaluable_cells':int(((A>0)&valid).sum()),'aou_nominal_positive_cells':int((A==2).sum()),'scope':'Workbook score reproduction; no independent validation of literature curation or AoU aggregation rule. No formal concordance test. Carrier annotations below 20 omitted.'}
(O/'Figure_S7_audit.json').write_text(json.dumps(audit,indent=2)); print(audit)
