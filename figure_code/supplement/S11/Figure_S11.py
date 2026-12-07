from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
R=Path(__file__).resolve().parent; I=R/'inputs'; O=R/'outputs';O.mkdir(exist_ok=True)
m=json.loads((I/'source_manifest.json').read_text());assert all(hashlib.sha256((I/n).read_bytes()).hexdigest()==h for n,h in m['inputs'].items())
l=json.loads((I/'layout.json').read_text());d=pd.read_csv(I/'displayed_estimates.csv'); regions=l['regions']; phenotypes=l['phenotypes'];a=d.pivot(index='phenotype',columns='region',values='beta').reindex(index=phenotypes,columns=regions);p=d.pivot(index='phenotype',columns='region',values='p_value').reindex_like(a); assert a.notna().sum().sum()==80 and (p<.05).sum().sum()==14
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':12,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.8})
fig=plt.figure(figsize=(10.4,7.4)); ax=fig.add_axes([.31,.20,.66,.64]); cmap=mpl.colormaps['PuOr_r'].copy();cmap.set_bad('#d9d9d9');lim=3
im=ax.imshow(np.ma.masked_invalid(a.values),cmap=cmap,norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim),aspect='auto',interpolation='none');ax.set_xticks(range(len(regions)),regions,fontsize=11.3);ax.xaxis.tick_top();ax.tick_params(axis='x',length=0,pad=8);ax.set_yticks(range(len(phenotypes)),phenotypes,fontsize=12);ax.tick_params(axis='y',length=0,pad=7);ax.set_xticks(np.arange(-.5,len(regions),1),minor=True);ax.set_yticks(np.arange(-.5,len(phenotypes),1),minor=True);ax.grid(which='minor',color='white',lw=.65);ax.tick_params(which='minor',bottom=False,top=False,left=False);ax.spines[:].set_visible(False)
rr,cc=np.where(p.values<.05); ax.scatter(cc,rr,c='black',s=20,edgecolors='white',linewidths=.45,zorder=3);fig.text(.31,.97,'Recurrent genomic region',fontsize=13,weight='bold',va='top')
cax=fig.add_axes([.40,.125,.48,.023]);cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=np.arange(-3,4));cb.set_label('Locus-specific log odds ratio (β)',fontsize=12);cb.outline.set_visible(False)
fig.legend(handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor='black',markeredgecolor='black',markersize=5,label='Nominal P < 0.05'),mpl.patches.Patch(facecolor='#d9d9d9',label='Not displayed in original analysis')],loc='lower center',bbox_to_anchor=(.64,.02),ncol=2,frameon=False,fontsize=10.5)
for ext in ['png','svg','pdf']:fig.savefig(O/f'Figure_S11_NDCNV.{ext}',dpi=600,facecolor='white')
fig.savefig(O/'Figure_S11_preview.png',dpi=135,facecolor='white');plt.close(fig)
a.rename(columns=lambda x:x.replace('\n',' ')).to_csv(O/'S11_log_or_matrix.csv')
(O/'Figure_S11_audit.json').write_text(json.dumps({'regions':len(regions),'phenotypes':len(phenotypes),'displayed':int(a.notna().sum().sum()),'not_displayed':int(a.isna().sum().sum()),'nominal_p_lt_0_05':int((p<.05).sum().sum()),'min_beta':float(a.min().min()),'max_beta':float(a.max().max()),'color_limits':[-lim,lim],'scope':'Original panel B display mask retained; archived G11 coefficients and nominal P values; region flags versus everyone without that region flag, not versus all ND-CNV noncarriers.'},indent=2))
