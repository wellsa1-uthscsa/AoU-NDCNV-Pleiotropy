from pathlib import Path
import json,hashlib
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
R=Path(__file__).resolve().parent; I=R/'inputs'; O=R/'outputs'; O.mkdir(exist_ok=True)
manifest=json.loads((I/'source_manifest.json').read_text()); assert all(hashlib.sha256((I/n).read_bytes()).hexdigest()==v['sha256'] for n,v in manifest.items())
l=pd.read_csv(I/'df_g11_leave_one_locus_out.csv'); p=pd.read_csv(I/'section_g_primary_nd_vs_none_ro30.csv').rename(columns={'phenotype':'outcome'})
def valid(d):
 return d[(d.status=='ok')&np.isfinite(d.beta)&np.isfinite(d.se)&(d.se>0)&(d.ci_low>0)&np.isfinite(d.ci_high)].copy()
v=valid(l).merge(valid(p)[['outcome','beta','se']],on='outcome',suffixes=('_lolo','_full'),validate='many_to_one'); ids=sorted(l.excluded_target_locus_id.unique()); common=set.intersection(*(set(v.loc[v.excluded_target_locus_id==i,'outcome']) for i in ids)); assert len(common)==21
v=v[v.outcome.isin(common)].copy(); v['delta_log2_or']=(v.beta_lolo-v.beta_full)/np.log(2); v['delta_z']=v.beta_lolo/v.se_lolo-v.beta_full/v.se_full
m=v.pivot(index='outcome',columns='excluded_target_locus_id',values='delta_log2_or'); mz=v.pivot(index='outcome',columns='excluded_target_locus_id',values='delta_z'); counts=l.groupby('excluded_target_locus_id').n_excluded.first(); groups={}
for i in ids:
 k=next((k for k in groups if np.allclose(m[k],m[i],rtol=0,atol=1e-10) and np.allclose(mz[k],mz[i],rtol=0,atol=1e-10) and counts[k]==counts[i]),None)
 if k is None:groups[i]=[i]
 else:groups[k].append(i)
assert len(groups)==8 and sorted(map(len,groups.values()))==[1]+[2]*7
cols=sorted(groups,key=lambda k: -counts[k]); names={'2q13 del (NPHP1)':'2q13\nNPHP1','15q13.3 del BP4-BP5':'15q13.3\nBP4–BP5','9p24.3 del':'9p24.3','15q11.2 del BP1-BP2':'15q11.2\nBP1–BP2','TAR del':'TAR','15q11q13 del BP3-BP5':'15q11–q13\nBP3–BP5','17p13.3 del (YWHAE)':'17p13.3\nYWHAE','17p13.3 del (PAFAH1B1)':'17p13.3\nPAFAH1B1'}
order=['mania','bipolar_disorder2','bipolar_disorder1','paranoid_schizophrenia','schizophrenia','delusions','psychotic_disorder','schizoaffective','dyslexia_speech','numbness','developmental_disorder','disturbance_thinking','developmental_delay','hallucinations','intellectual_disability','reactive_psychosis','adhd','autism','epilepsy','tic_disorder','cerebral_palsy']; assert set(order)==common
labels=['Mania','Bipolar II disorder','Bipolar I disorder','Paranoid schizophrenia','Schizophrenia','Delusional disorder','Psychotic disorder','Schizoaffective disorder','Dyslexia/speech dysfunction','Numbness','Developmental mental disorder','Disturbance in thinking','Developmental delay','Hallucinations','Intellectual disability','Reactive psychosis','ADHD','Autism spectrum disorder','Epilepsy','Tic disorder','Cerebral palsy']
a=m.loc[order,cols]; assert np.isfinite(a.values).all(); lim=.3
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':12,'svg.fonttype':'none','pdf.fonttype':42,'axes.linewidth':.8})
fig=plt.figure(figsize=(10.4,9.1)); ax=fig.add_axes([.31,.145,.66,.73]); im=ax.imshow(a.values,cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim),aspect='auto',interpolation='none'); ax.set_xticks(np.arange(len(cols)),[names[k] for k in cols],fontsize=11.3);ax.xaxis.tick_top();ax.tick_params(axis='x',length=0,pad=8);ax.set_yticks(range(len(order)),labels,fontsize=12);ax.tick_params(axis='y',length=0,pad=7);ax.set_xticks(np.arange(-.5,len(cols),1),minor=True);ax.set_yticks(np.arange(-.5,len(order),1),minor=True);ax.grid(which='minor',color='white',lw=.65);ax.tick_params(which='minor',bottom=False,top=False,left=False);ax.spines[:].set_visible(False)
fig.text(.31,.968,'Excluded genomic region',fontsize=13,weight='bold',va='top');fig.text(.31,.937,'Ordered by number of excluded carriers',fontsize=10.5,color='#555555',va='top')
cax=fig.add_axes([.43,.075,.42,.023]); cb=fig.colorbar(im,cax=cax,orientation='horizontal',extend='both' if a.values.min()<-lim and a.values.max()>lim else ('min' if a.values.min()<-lim else ('max' if a.values.max()>lim else 'neither')),ticks=[-.3,-.2,-.1,0,.1,.2,.3]);cb.set_label(r'$\log_2(\mathrm{OR}_{\mathrm{LOLO}}/\mathrm{OR}_{\mathrm{full}})$',fontsize=12);cb.outline.set_visible(False)
for ext in ['png','svg','pdf']:fig.savefig(O/f'Figure_S10_NDCNV.{ext}',dpi=600,facecolor='white')
fig.savefig(O/'Figure_S10_preview.png',dpi=135,facecolor='white');plt.close(fig)
a.rename(columns={k:names[k].replace('\n',' ') for k in cols}).to_csv(O/'S10_log2_or_ratio_matrix.csv')
audit={'original_export_labels':len(ids),'unique_profiles':len(groups),'grouped_labels':groups,'common_phenotypes':order,'excluded_positive_control_phenotypes':sorted(set(l.outcome).intersection(set(p.outcome))-common),'min_log2_or_ratio':float(a.min().min()),'max_log2_or_ratio':float(a.max().max()),'color_limits':[-lim,lim],'n_below_color_range':int((a.values<-lim).sum()),'n_above_color_range':int((a.values>lim).sum()),'mean_delta_z':{k:float(mz[k].mean()) for k in cols},'scope':'G11 archived participant-exclusion estimates, same common phenotype and region profiles as main Figure 5C. The old artwork shows additional region labels unavailable in current G11 export; not reconstructed.'};(O/'Figure_S10_audit.json').write_text(json.dumps(audit,indent=2));print(json.dumps(audit,indent=2))
