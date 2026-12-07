#!/usr/bin/env python3
"""Figure S4: source-derived dictionary structure; no participant-level data."""
from pathlib import Path
import argparse,json,hashlib
import pandas as pd
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap
ROOT=Path(__file__).resolve().parent
ORDER=['COG','NV','PV','ARO','SOC','SM']
COLORS={'COG':'#D62828','NV':'#2468A2','PV':'#438D38','ARO':'#008E9B','SOC':'#7450A5','SM':'#E76F21'}
LABELS={'COG':'Cognitive','NV':'Negative valence','PV':'Positive valence','ARO':'Arousal/regulatory','SOC':'Social processes','SM':'Sensorimotor'}
def main():
 p=argparse.ArgumentParser();p.add_argument('--input-dir',type=Path,default=ROOT/'inputs');p.add_argument('--output-dir',type=Path,default=ROOT/'outputs');a=p.parse_args();a.output_dir.mkdir(exist_ok=True,parents=True)
 d=pd.read_csv(a.input_dir/'phenotype_dict_df.csv');c=pd.read_csv(a.input_dir/'phenotype_concepts_df.csv');m=pd.read_csv(a.input_dir/'domain_membership_df.csv')
 assert d.phenotype_name.is_unique and m.outcome.is_unique and set(d.phenotype_name)==set(m.outcome)
 assert (m.rdoc_primary==m.paper_domain).all()
 for col in ['rdoc_primary','rdoc_secondary']: assert d.set_index('phenotype_name')[col].sort_index().equals(m.set_index('outcome')[col].sort_index())
 assert set(c.phenotype_name)==set(d.phenotype_name)
 mat=pd.crosstab(d.rdoc_primary,d.rdoc_secondary).reindex(index=ORDER,columns=ORDER,fill_value=0);counts=mat.sum(axis=1); pairs=len(c.drop_duplicates());unique=c.condition_concept_id.nunique();anchors=d.OMOP_concept_id.nunique();n=len(d);groups=d.group1.nunique()
 assert mat.values.sum()==n
 mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':10,'axes.labelsize':10,'axes.linewidth':.8,'svg.fonttype':'none','pdf.fonttype':42})
 fig=plt.figure(figsize=(10.4,7.1));gs=fig.add_gridspec(2,2,height_ratios=[1,1.65],width_ratios=[1,1.12],left=.17,right=.97,top=.95,bottom=.09,wspace=.43,hspace=.40)
 ax=fig.add_subplot(gs[0,:]);ax.set_position([.045,.665,.925,.285]);ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off');ax.text(0,1.0,'A',transform=ax.transAxes,fontsize=18,fontweight='bold',va='top')
 boxes=[(.012,.29,.24,.53,'OMOP anchor concepts',f'{anchors:,}','Curated condition concepts'),(.365,.29,.27,.53,'Concept expansion',f'{unique:,}','Distinct condition concepts'),(.745,.29,.24,.53,'Phenotype dictionary',f'{n:,}','Binary phenotype definitions')]
 for x,y,w,h,title,num,desc in boxes:
  ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.012,rounding_size=.025',facecolor='#F2F5F7',edgecolor='#A8B4BE',lw=1))
  ax.text(x+w/2,y+h*.77,title,ha='center',va='center',fontsize=10,fontweight='bold');ax.text(x+w/2,y+h*.45,num,ha='center',va='center',fontsize=23,fontweight='bold',color='#253C50');ax.text(x+w/2,y+h*.17,desc,ha='center',va='center',fontsize=8.5)
 for l,r in [(.267,.353),(.647,.733)]: ax.annotate('',xy=(r,.555),xytext=(l,.555),arrowprops={'arrowstyle':'->','lw':1.5,'color':'#657581'})
 ax.text(.5,.13,f'{pairs:,} phenotype–concept mappings  •  {groups} clinical group labels  •  {len(ORDER)} primary RDoC-informed domains',ha='center',va='center',fontsize=10)
 ax=fig.add_subplot(gs[1,0]);y=np.arange(6);ax.hlines(y,0,counts.values,color=[COLORS[k] for k in ORDER],lw=2,alpha=.6);ax.scatter(counts.values,y,c=[COLORS[k] for k in ORDER],s=85,zorder=3)
 for i,k in enumerate(ORDER):ax.text(counts[k]+.7,i,f'{counts[k]}',va='center',fontsize=10,fontweight='bold')
 ax.set_yticks(y,[LABELS[k] for k in ORDER]);ax.invert_yaxis();ax.set_xlim(0,26);ax.set_xticks([0,5,10,15,20,25]);ax.set_xlabel('Phenotype definitions');ax.grid(axis='x',color='#E1E5E8');ax.set_axisbelow(True);ax.spines[['top','right','left']].set_visible(False);ax.tick_params(axis='y',length=0);ax.text(-.36,1.08,'B',transform=ax.transAxes,fontsize=18,fontweight='bold');ax.set_title('Primary domain assignments',fontsize=11,pad=12)
 ax=fig.add_subplot(gs[1,1]);vals=mat.values;vmax=vals.max();
 for i,k in enumerate(ORDER):
  cmap=LinearSegmentedColormap.from_list(k,['#F5F6F7',COLORS[k]])
  for j,v in enumerate(vals[i]):
   ax.add_patch(plt.Rectangle((j-.5,i-.5),1,1,facecolor=cmap(v/vmax) if v else '#F5F6F7',edgecolor='white',lw=1.4));ax.text(j,i,str(v) if v else '–',ha='center',va='center',fontsize=10,color='white' if v/vmax>.65 else '#34404A',fontweight='bold' if v else 'normal')
 ax.set_xlim(-.5,5.5);ax.set_ylim(5.5,-.5);ax.set_aspect('equal');ax.set_xticks(range(6),ORDER);ax.set_yticks(range(6),ORDER);ax.set_xlabel('Secondary domain (metadata)');ax.set_ylabel('Primary domain');ax.tick_params(length=0);ax.spines[:].set_visible(False);ax.set_title('Primary–secondary mapping',fontsize=11,pad=12);ax.text(-.27,1.08,'C',transform=ax.transAxes,fontsize=18,fontweight='bold')
 for ext in ['png','svg','pdf']:fig.savefig(a.output_dir/f'Figure_S4_NDCNV.{ext}',dpi=600,bbox_inches='tight',facecolor='white')
 fig.savefig(a.output_dir/'Figure_S4_preview.png',dpi=150,bbox_inches='tight',facecolor='white');plt.close(fig)
 audit={'sources':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in a.input_dir.glob('*.csv')},'anchor_concepts':anchors,'unique_condition_concepts':unique,'phenotype_concept_pairs':pairs,'phenotypes':n,'clinical_groups':groups,'primary_counts':counts.to_dict(),'primary_secondary_matrix':mat.to_dict(orient='index'),'same_domain':int(np.trace(vals)),'different_domain':int(n-np.trace(vals)),'model_domain_source':'rdoc_primary; verified against domain_membership_df and original notebook cell index 128 (zero-based)'}
 (a.output_dir/'Figure_S4_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
if __name__=='__main__':main()
