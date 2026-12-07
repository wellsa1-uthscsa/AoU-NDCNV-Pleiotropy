from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,FuncFormatter
R=Path(__file__).resolve().parent; I=R/'inputs'; O=R/'outputs'; O.mkdir(exist_ok=True)
manifest=json.loads((I/'source_manifest.json').read_text()); assert all(hashlib.sha256((I/n).read_bytes()).hexdigest()==v['sha256'] for n,v in manifest.items())
d=pd.read_csv(I/'df_g10_utilization_sensitivity.csv'); c=pd.read_csv(I/'df_g10_utilization_compare.csv'); assert len(d)==140
v=d[(d.status=='ok')&np.isfinite(d.beta)&np.isfinite(d.se)&(d.se>0)&(d.ci_low>0)&np.isfinite(d.ci_high)]
w=v[v.covariate_set.str.startswith('base')].merge(v[v.covariate_set.str.startswith('full')],on='outcome',suffixes=('_base','_full'),validate='one_to_one'); assert len(w)==68
for k,cl in [('base','base_without_utilization'),('full','full_with_utilization')]:
 a=w.merge(c,on='outcome',validate='one_to_one'); assert np.allclose(a['odds_ratio_'+k],a['odds_ratio_'+cl]) and np.allclose(a['p_value_'+k],a['p_value_'+cl]); assert np.allclose(w['odds_ratio_'+k],np.exp(w['beta_'+k]))
w['delta']=w.beta_full-w.beta_base
w['group']=w.rdoc_primary_full; w.loc[w.outcome.str.startswith('domain_'),'group']='Domain outcomes'; w.loc[w.outcome.str.startswith('has_'),'group']='Burden outcomes'
q=w[~w.group.isin(['Domain outcomes','Burden outcomes'])].sort_values('p_value_full').head(17).copy(); assert len(q)==17 and (q.p_value_full<.05).sum()==11
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':10,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.8})
fig=plt.figure(figsize=(11.6,7.5)); a=fig.add_axes([.25,.16,.285,.73]); b=fig.add_axes([.68,.16,.29,.73]); fig.text(.025,.955,'A',weight='bold',fontsize=19,va='top'); fig.text(.25,.945,'Selected phenotype estimates',weight='bold',fontsize=12,va='top'); fig.text(.58,.955,'B',weight='bold',fontsize=19,va='top'); fig.text(.68,.945,'Change after adjustment',weight='bold',fontsize=12,va='top')
labels=q.display_name_full.str.replace(r' \(broad\)','',regex=True).str.replace(' (DID, DDS)','',regex=False).str.capitalize().str.replace('Bipolar ii','Bipolar II').str.replace('Bipolar i disorder','Bipolar I disorder'); labels=labels.replace({'Posttraumatic stress disorder':'Posttraumatic stress disorder','Psychotic disorder (broad)':'Psychotic disorder'})
for j,r in enumerate(q.itertuples()):
 a.plot([r.odds_ratio_base,r.odds_ratio_full],[j-.13,j+.13],color='#888888',lw=1,zorder=1); a.scatter(r.odds_ratio_base,j-.13,marker='s',s=35,facecolor='white',edgecolor='#D47B24',linewidth=1.25,zorder=3); a.scatter(r.odds_ratio_full,j+.13,marker='o',s=35,facecolor='#4477AA',edgecolor='white',linewidth=.45,zorder=3)
a.axvline(1,color='#777',ls='--',lw=.8);a.axhline(10.5,color='#aaa',lw=.7,ls=':');a.set_yticks(range(len(q)),labels);a.invert_yaxis();a.set_xscale('log');a.set_xlim(.9,6.4);a.set_xticks([1,1.5,2,3,4,6]);a.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'));a.xaxis.set_minor_formatter(plt.NullFormatter());a.set_xlabel('Odds ratio');a.grid(axis='x',alpha=.18);a.set_axisbelow(True)
a.legend(handles=[Line2D([],[],marker='s',mfc='white',mec='#D47B24',ls='none',label='Reduced model'),Line2D([],[],marker='o',mfc='#4477AA',mec='white',ls='none',label='Fully adjusted model')],loc='upper left',bbox_to_anchor=(-.02,-.09),frameon=False,fontsize=9,ncol=1)
colors={'COG':'#D62828','NV':'#2468A2','PV':'#438D38','ARO':'#008E9B','SOC':'#7450A5','SM':'#E76F21','Domain outcomes':'#777777','Burden outcomes':'#333333'}
order=list(colors); group_labels=[]
for j,g in enumerate(order):
 t=w[w.group==g].sort_values('outcome'); ys=j+np.random.default_rng(42+j).permutation(np.linspace(-.24,.24,len(t))) if len(t)>1 else [j]; b.scatter(t.delta,ys,s=22,c=colors[g],edgecolors='white',linewidth=.35,zorder=3); b.plot([t.delta.median()]*2,[j-.32,j+.32],color='#222222',lw=1.35,zorder=4);group_labels.append(f'{g} ({len(t)})')
b.axvline(0,color='#777',ls='--',lw=.8); b.set_yticks(range(len(order)),group_labels);b.set_ylim(len(order)-.5,-.5);b.set_xlim(-.012,.047);b.set_xlabel('Change in log(OR)\n(fully adjusted − reduced)');b.grid(axis='x',alpha=.18);b.set_axisbelow(True);b.text(.02,-.14,'Vertical ticks: group medians',transform=b.transAxes,fontsize=9,color='#555555')
for ax in (a,b):ax.spines[['top','right']].set_visible(False);ax.tick_params(axis='y',length=0,pad=5)
for ext in ['png','svg','pdf']: fig.savefig(O/f'Figure_S9_NDCNV.{ext}',dpi=600,facecolor='white')
fig.savefig(O/'Figure_S9_preview.png',dpi=130,facecolor='white');plt.close(fig)
audit={'attempted_outcomes':70,'paired_outcomes':68,'phenotypes':60,'domains':6,'burden':2,'excluded':sorted(set(d.outcome)-set(w.outcome)),'selection':q.outcome.tolist(),'nominal_selected':11,'median_delta_log_or':float(w.delta.median()),'min_delta_log_or':float(w.delta.min()),'max_delta_log_or':float(w.delta.max()),'pearson_log_or':float(w.beta_full.corr(w.beta_base)),'group_counts':w.group.value_counts().to_dict(),'scope':'Descriptive change in coefficient estimates; no formal test of differences. Two original aggregate exports cross-checked.'};(O/'Figure_S9_audit.json').write_text(json.dumps(audit,indent=2));print(audit)
