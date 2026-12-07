from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde
R=Path(__file__).resolve().parent;I=R/'inputs';O=R/'outputs';O.mkdir(exist_ok=True)
manifest=json.loads((I/'source_manifest.json').read_text());assert all(hashlib.sha256((I/n).read_bytes()).hexdigest()==v['sha256'] for n,v in manifest.items())
exposures=['nd_any','nd_del_any','nd_dup_any']; labels=['ND-CNV','ND-DEL','ND-DUP'];colors=['#C52222','#358456','#4477AA'];obs=pd.read_csv(I/'observed_global_statistics.csv').set_index('exposure'); null=[pd.read_csv(I/f'permutation_null_{e}.csv') for e in exposures]; metrics=['sum_z','sum_signed_neglog10p','prop_positive_beta']; audit={}
for e,d in zip(exposures,null):
 assert len(d)==1000 and d.permutation.nunique()==1000 and np.isfinite(d[metrics]).all().all();audit[e]={'observed_n':int(obs.loc[e,'n_models']),'null_n_range':[int(d.n_models.min()),int(d.n_models.max())],'metrics':{m:{'observed':float(obs.loc[e,m]),'p':float((1+(d[m]>=obs.loc[e,m]).sum())/1001),'min':float(d[m].min()),'max':float(d[m].max())} for m in metrics}}
assert [[round(audit[e]['metrics'][m]['p'],3) for e in exposures] for m in metrics]==[[.002,.008,.016],[.002,.013,.018],[.002,.011,.039]]
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':10,'svg.fonttype':'none','pdf.fonttype':42})
fig=plt.figure(figsize=(11,7.8));gs=fig.add_gridspec(2,2,left=.10,right=.975,bottom=.10,top=.93,hspace=.42,wspace=.25,height_ratios=[1,1.25]);
for j,(m,xlim,title,xlab) in enumerate(zip(metrics[:2],[(-50,65),(-33,43)],['Summed Z statistic (ΣZ)','Signed enrichment statistic'],['Sum of Z-scores across phenotypes','Sum of signed −log₁₀(P) across phenotypes'])):
 ax=fig.add_subplot(gs[0,j]);xx=np.linspace(*xlim,600);ax.axvline(0,color='#555',ls='--',lw=.8)
 for e,d,col,lab in zip(exposures,null,colors,labels):
  y=gaussian_kde(d[m])(xx);ax.plot(xx,y,color=col,lw=1.8,label=f'{lab} (n={int(obs.loc[e,"n_models"])})');ax.axvline(obs.loc[e,m],color=col,lw=1.5)
 ax.set(xlim=xlim,xlabel=xlab,ylabel='Density');ax.legend(loc='upper left',frameon=False,fontsize=9);ax.set_title(title,loc='left',fontweight='bold',fontsize=12);ax.text(-.15,1.10,'AB'[j],transform=ax.transAxes,weight='bold',fontsize=19);ax.spines[['top','right']].set_visible(False)
ax=fig.add_subplot(gs[1,:]);xx=np.linspace(0,100,600);ax.axvline(50,color='#555',ls='--',lw=.8);ax.set_title('Positive-effect proportion across phenotypes',loc='left',fontweight='bold',fontsize=12);ax.text(-.075,1.06,'C',transform=ax.transAxes,weight='bold',fontsize=19)
for i,(e,d,col,lab) in enumerate(zip(exposures,null,colors,labels)):
 base=2-i;y=gaussian_kde(d.prop_positive_beta*100)(xx);y=y/y.max()*.66; ax.fill_between(xx,base,base+y,color=col,alpha=.13);ax.plot(xx,base+y,color=col,lw=1.7);ax.hlines(base,0,100,color='#555',lw=.6);x=obs.loc[e,'prop_positive_beta']*100;ax.vlines(x,base,base+.73,color=col,lw=1.6);ax.scatter(x,base+.73,color=col,s=25);ax.text(-2,base+.32,f'{lab}\n(n={int(obs.loc[e,"n_models"])})',color=col,ha='right',va='center',weight='bold',fontsize=9)
ax.set(xlim=(0,100),ylim=(-.08,2.88),xlabel='Phenotypes with positive effect estimates (%)');ax.set_yticks([]);ax.spines[['top','right','left']].set_visible(False)
for ext in ['png','svg','pdf']:fig.savefig(O/f'Figure_S8_NDCNV.{ext}',dpi=600,facecolor='white')
fig.savefig(O/'Figure_S8_preview.png',dpi=130,facecolor='white');plt.close(fig);(O/'Figure_S8_audit.json').write_text(json.dumps(audit,indent=2));print('Verified nine empirical P values')
