#!/usr/bin/env python3
"""S2 dumbbell revision: overlap-rule sensitivity and external direction-matched site coverage.
Uses original aggregate AoU figure_a1_df and gnomAD v4.1 overlap summary.
Panel B deliberately does not treat an unverified AF-like field as allele frequency.
"""
from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=ROOT/'inputs'); p.add_argument('--output-dir',type=Path,default=ROOT/'outputs'); a=p.parse_args(); a.output_dir.mkdir(parents=True,exist_ok=True)
    f1=a.input_dir/'figure_a1_df.csv'; f2=a.input_dir/'gnomad_sv_nd_cnv_summary_by_locus.csv'
    d=pd.read_csv(f1); g=pd.read_csv(f2)
    assert len(d)==8 and not d.duplicated(['rule','cnv_type']).any() and d.n_total.nunique()==1
    assert np.allclose(d.prevalence_pct,100*d.n_carriers/d.n_total)
    assert len(g)==96 and not g.duplicated(['nd_name','nd_direction','nd_chrom','nd_start','nd_end']).any()
    assert (g.gnomad_ro50_n_sites<=g.gnomad_ro30_n_sites).all()
    for r in ['ro30','ro50']: assert (g[f'gnomad_{r}_observed']==(g[f'gnomad_{r}_n_sites']>0)).all()
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':9,'axes.labelsize':10,'axes.linewidth':.8,'xtick.labelsize':9,'ytick.labelsize':9,'legend.frameon':False,'svg.fonttype':'none','pdf.fonttype':42,'savefig.dpi':600})
    colors={'DEL':'#16803C','DUP':'#0759A6'}
    fig,axs=plt.subplots(1,2,figsize=(9.3,3.7),gridspec_kw={'width_ratios':[1.15,1]},layout='constrained')
    rules=['frac_locus_30','ro30','ro50','ro70']; x=np.arange(4); w=.33
    ax=axs[0]
    for i,dr in enumerate(['DEL','DUP']):
        q=d[d.cnv_type==dr].set_index('rule').loc[rules]; xx=x+(i-.5)*w; b=ax.bar(xx,q.prevalence_pct,w,color=colors[dr],label=dr)
        ax.bar_label(b,labels=[f'{v:.2f}' for v in q.prevalence_pct],padding=3,fontsize=8)
    ax.set_xticks(x,['Locus 30%','ro30','ro50','ro70']);ax.set_ylabel('Carrier prevalence (%)');ax.set_xlabel('Overlap rule');ax.set_ylim(0,3.12);ax.legend(loc='upper right',ncol=2)
    ax=axs[1]; results=[]
    colors['Overall']='#B72232'
    for i,dr in enumerate(['DEL','DUP','Overall']):
        q=g if dr=='Overall' else g[g.nd_direction==dr]
        nums=[int((q[f'gnomad_{r}_n_sites']>0).sum()) for r in ['ro30','ro50']]
        hi,lo=np.array(nums)/len(q)*100
        y=2-i; c=colors[dr]
        ax.plot([lo,hi],[y,y],color=c,lw=2.4,alpha=.7,zorder=2)
        ax.scatter(lo,y,s=64,facecolors='white',edgecolors=c,linewidths=1.6,zorder=3)
        ax.scatter(hi,y,s=64,facecolors=c,edgecolors=c,linewidths=1.2,zorder=3)
        ax.annotate(f'{lo:.1f}%',(lo,y),xytext=(-7,0),textcoords='offset points',ha='right',va='center',fontsize=9,color=c)
        ax.annotate(f'{hi:.1f}%',(hi,y),xytext=(7,0),textcoords='offset points',ha='left',va='center',fontsize=9,color=c)
        ax.text((lo+hi)/2,y+.20,f'−{hi-lo:.1f} pp',ha='center',va='bottom',fontsize=8,color='#444444')
        results.append({'direction':dr,'n_assignments':len(q),'ro30_matched':nums[0],'ro50_matched':nums[1],'drop_percentage_points':float(hi-lo)})
    ax.set_yticks([2,1,0],['DEL (n=49)','DUP (n=47)','Overall (n=96)'])
    ax.set_xlim(0,100);ax.set_ylim(-.55,2.65);ax.set_xticks(np.arange(0,101,20));ax.set_xlabel('Assignments with ≥1 external SV match (%)')
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([],[],marker='o',ls='none',color='#444444',markerfacecolor='white',label='ro50'),Line2D([],[],marker='o',ls='none',color='#444444',markerfacecolor='#444444',label='ro30')],loc='upper center',bbox_to_anchor=(.5,1.10),ncol=2,fontsize=9)
    for i,ax in enumerate(axs):
        ax.spines[['top','right']].set_visible(False);ax.grid(axis='y' if i==0 else 'x',color='#E4E7EB',linewidth=.7);ax.set_axisbelow(True);ax.text(-.13,1.04,'AB'[i],transform=ax.transAxes,fontsize=17,fontweight='bold',va='bottom')
    for ext in ['png','svg','pdf']: fig.savefig(a.output_dir/f'Figure_S2_NDCNV.{ext}',dpi=600,bbox_inches='tight',facecolor='white')
    fig.savefig(a.output_dir/'Figure_S2_preview.png',dpi=150,bbox_inches='tight',facecolor='white');plt.close(fig)
    audit={'status':'v4 pending visual approval; panel B is external assignment recovery','sources':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in [f1,f2]},'cohort_n':int(d.n_total.iloc[0]),'carrier_prevalence':d.to_dict('records'),'external_assignment_coverage':results,'gnomad_resource':'v4.1 non_neuro_controls.sites.bed.gz (original overlap notebook)','limitation':'Panel B quantifies direction-matched assignment recovery, not allele-frequency agreement or pathogenicity. ro50 hits are nested within ro30 hits.'}
    (a.output_dir/'Figure_S2_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
if __name__=='__main__': main()
