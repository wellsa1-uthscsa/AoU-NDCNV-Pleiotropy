#!/usr/bin/env python3
"""S5: adjusted threshold burden associations and domain–burden correlation matrix."""
from pathlib import Path
import argparse, json, hashlib
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter
ROOT=Path(__file__).resolve().parent
ORDER=['COG','NV','PV','ARO','SOC','SM','Domain count','≥2 domains','≥3 domains']
DOMAIN={'COG':'#D62828','NV':'#2468A2','PV':'#438D38','ARO':'#008E9B','SOC':'#7450A5','SM':'#E76F21'}
EXPOSURE={'nd_any':('#C52222','o','ND-CNV'),'nd_del_any':('#358456','s','ND-DEL'),'nd_dup_any':('#4477AA','^','ND-DUP')}
def main():
 p=argparse.ArgumentParser(); p.add_argument('--input-dir',type=Path,default=ROOT/'inputs');p.add_argument('--output-dir',type=Path,default=ROOT/'outputs');a=p.parse_args();a.output_dir.mkdir(exist_ok=True,parents=True)
 manifest=json.loads((a.input_dir/'source_manifest.json').read_text());assert all(hashlib.sha256((a.input_dir/n).read_bytes()).hexdigest()==v['sha256'] for n,v in manifest.items())
 d=pd.read_csv(a.input_dir/'df_g6_burden.csv');c=pd.read_csv(a.input_dir/'figure_C6_domain_and_burden_correlation_matrix.csv',index_col=0);c2=pd.read_csv(a.input_dir/'domain_burden_corr_mat_export.csv');c2.index=c2.columns
 assert len(d)==6 and d.status.eq('ok').all() and not d.duplicated(['burden_outcome','exposure']).any()
 assert d.n.eq(71992).all() and np.allclose(d.odds_ratio,np.exp(d.beta)) and np.allclose(d.ci_low,np.exp(d.beta-1.95996398454*d.se)) and np.allclose(d.ci_high,np.exp(d.beta+1.95996398454*d.se))
 assert np.allclose(c,c2.loc[c.index,c.columns]) and np.allclose(c,c.T) and np.allclose(np.diag(c),1)
 c3=pd.read_csv(a.input_dir/'domain_corr_mat_export.csv');c3.index=c3.columns;assert np.allclose(c.loc[c3.index,c3.columns],c3)
 c=c.loc[ORDER,ORDER];arr=c.values
 mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':10,'axes.linewidth':.8,'svg.fonttype':'none','pdf.fonttype':42})
 fig=plt.figure(figsize=(11.4,5.7),facecolor='white');ax=fig.add_axes([.125,.23,.285,.61]);heat=fig.add_axes([.55,.19,.415,.63]);fig.text(.025,.95,'A',fontsize=19,fontweight='bold',va='top');fig.text(.125,.945,'Multidomain burden',fontsize=12,fontweight='bold',va='top');fig.text(.455,.95,'B',fontsize=19,fontweight='bold',va='top');fig.text(.55,.945,'Domain and burden correlations',fontsize=12,fontweight='bold',va='top')
 for i,out in enumerate(['has_2plus_domains_any','has_3plus_domains_any']):
  ax.axhspan(i*3-.46,i*3+2.46,color='#F3F5F6',zorder=0)
  for j,(e,(col,m,l)) in enumerate(EXPOSURE.items()):
   r=d[(d.burden_outcome==out)&(d.exposure==e)].iloc[0];y=i*3+j
   ax.errorbar(r.odds_ratio,y,xerr=[[r.odds_ratio-r.ci_low],[r.ci_high-r.odds_ratio]],fmt=m,color=col,markerfacecolor='white',markeredgewidth=1.35,markersize=6,lw=1.5,capsize=2.5,zorder=3)
 ax.axvline(1,color='#727B83',ls='--',lw=1.1);ax.set_ylim(5.5,-.5);ax.set_yticks([1,4],['≥2 domains','≥3 domains']);ax.set_xscale('log');ax.set_xlim(.80,1.40);ax.xaxis.set_major_locator(FixedLocator([.8,.9,1,1.1,1.2,1.3,1.4]));ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:.1f}'));ax.minorticks_off();ax.set_xlabel('Odds ratio (95% CI)',labelpad=9);ax.tick_params(axis='y',length=0,pad=8);ax.spines[['top','right','left']].set_visible(False);ax.grid(axis='x',color='#E1E5E8',lw=.7);ax.set_axisbelow(True)
 ax.legend(handles=[Line2D([],[],color=col,marker=m,markerfacecolor='white',lw=1.2,label=l) for col,m,l in EXPOSURE.values()],loc='upper center',bbox_to_anchor=(.5,-.18),ncol=3,frameon=False,fontsize=9,handlelength=1.3,columnspacing=1)
 masked=np.ma.masked_where(np.triu(np.ones_like(arr,dtype=bool)),arr);cmap=LinearSegmentedColormap.from_list('corr',['#2166AC','#FFFFFF','#9E253B']);cmap.set_bad('white');im=heat.imshow(masked,vmin=-1,vmax=1,cmap=cmap,interpolation='none',aspect='equal')
 for i in range(9):
  for j in range(i):
   heat.add_patch(plt.Rectangle((j-.5,i-.5),1,1,fill=False,edgecolor='white',lw=1.2));heat.text(j,i,f'{arr[i,j]:.2f}',ha='center',va='center',fontsize=9,color='white' if arr[i,j]>.7 else '#26313B')
 heat.set_xticks(range(9),['COG','NV','PV','ARO','SOC','SM','Count','≥2','≥3'],fontsize=9);heat.set_yticks(range(9),ORDER,fontsize=9);heat.xaxis.tick_top();heat.tick_params(length=0,pad=5)
 for ticks in [heat.get_xticklabels(),heat.get_yticklabels()]:
  for t,k in zip(ticks,ORDER):t.set_color(DOMAIN.get(k,'#34404A'));t.set_fontweight('bold')
 heat.spines[:].set_visible(False);heat.axhline(5.5,xmin=0,xmax=6/9,color='#929BA2',lw=.9);heat.plot([5.5,5.5],[5.5,8.5],color='#929BA2',lw=.9)
 cax=fig.add_axes([.665,.095,.22,.025]);cb=fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-1,-.5,0,.5,1]);cb.outline.set_linewidth(.6);cb.ax.tick_params(labelsize=8,length=2);cb.set_label('Pearson r',fontsize=9,labelpad=3)
 for ext in ['png','svg','pdf']:fig.savefig(a.output_dir/f'Figure_S5_NDCNV.{ext}',dpi=600,facecolor='white')
 fig.savefig(a.output_dir/'Figure_S5_preview.png',dpi=150,facecolor='white');plt.close(fig)
 audit={'source_files':manifest,'regression_records':d[['burden_outcome','exposure','odds_ratio','ci_low','ci_high','p_value']].to_dict('records'),'nominal_significant':int(d.p_value.lt(.05).sum()),'correlation_matrix':c.to_dict(orient='index'),'checks':['source checksums match','OR and Wald CI agree with coefficients and SE','two independent archived correlation exports agree','domain-only submatrix agrees with Figure 6 source']};(a.output_dir/'Figure_S5_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
if __name__=='__main__':main()
