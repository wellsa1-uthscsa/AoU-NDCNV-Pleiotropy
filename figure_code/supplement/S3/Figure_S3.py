#!/usr/bin/env python3
"""Reproduce S3 from frozen aggregate inputs and unchanged archived PCA artwork.
No participant-level data are needed to assemble this figure. Original PCA was
produced in controlled Workbench notebook cell 143; its raster is reused exactly.
"""
from pathlib import Path
import argparse,hashlib,json
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input-dir',type=Path,default=ROOT/'inputs');p.add_argument('--output-dir',type=Path,default=ROOT/'outputs');a=p.parse_args();a.output_dir.mkdir(parents=True,exist_ok=True)
    s=json.loads((a.input_dir/'cohort_summary.json').read_text());b=pd.read_csv(a.input_dir/'F3B_selected_prevalence.csv').pivot(index='phenotype',columns='group',values='prevalence_pct').sort_values('ND_ro30',ascending=False);g=pd.read_csv(a.input_dir/'G2_selected_models.csv').set_index('phenotype').loc[b.index]
    assert len(b)==10 and set(b.columns)=={'ND_ro30','CTRL_ro30'} and np.isfinite(g).all().all() and (g.ci_low>0).all()
    assert s['nd_only']+s['both']==s['nd_total'] and s['ctrl_only']+s['both']==s['ctrl_total'] and s['nd_only']+s['ctrl_only']==s['g2_n'] and sum(s[k] for k in ['nd_only','ctrl_only','both','neither'])==s['total']
    manifest=json.loads((a.input_dir/'source_manifest.json').read_text());impath=a.input_dir/'original_PCA.png';assert hashlib.sha256(impath.read_bytes()).hexdigest()==manifest['sources']['pca']['sha256']
    mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],'font.size':10,'axes.labelsize':11,'axes.linewidth':.8,'xtick.labelsize':10,'ytick.labelsize':10,'legend.frameon':False,'svg.fonttype':'none','pdf.fonttype':42,'savefig.dpi':600})
    red='#B72232'; gray='#757575'; dark='#252525'; light='#E4E7EB'
    fig=plt.figure(figsize=(10.6,9.2));gs=fig.add_gridspec(3,2,height_ratios=[1.22,3.15,2.65],width_ratios=[1.15,1],left=.17,right=.96,bottom=.025,top=.96,hspace=.46,wspace=.30)
    ax=fig.add_axes([.045,.815,.915,.135]);ax.set_xlim(0,1);ax.set_ylim(0,1);ax.axis('off');ax.text(-.03,1.10,'A',transform=ax.transAxes,fontsize=19,fontweight='bold',va='top');ax.text(.035,1.12,'Exposure classification (ro30)',fontsize=11,fontweight='bold',va='top');ax.text(1,1.12,f"Analytical cohort: {s['total']:,}",ha='right',va='top',fontsize=11)
    # Disjoint groups shown as equal-width tiles, not an area-proportional graphic.
    items=[('ND-CNV only','nd_only',red),('Both exposures','both','#886B7E'),('Matched interval only','ctrl_only',gray),('Neither exposure','neither','#B0B0B0')]
    for i,(label,k,c) in enumerate(items):
        x=i*.25+.008;w=.23
        ax.add_patch(FancyBboxPatch((x,.29),w,.55,boxstyle='round,pad=0.008,rounding_size=0.018',facecolor='white',edgecolor=c,lw=1.3))
        ax.text(x+w/2,.68,label,ha='center',va='center',fontsize=9,color=dark)
        ax.text(x+w/2,.46,f"{s[k]:,}",ha='center',va='center',fontsize=16,fontweight='bold',color=c if k!='neither' else dark)
        ax.text(x+w/2,.15,'Included in G2' if k in ['nd_only','ctrl_only'] else 'Excluded from G2',ha='center',fontsize=8.5,color=gray)
    ax.text(.5,.035,f"Adjusted comparison (G2): {s['nd_only']:,} ND-CNV only vs {s['ctrl_only']:,} matched interval only",ha='center',fontsize=10,va='top')
    axb=fig.add_subplot(gs[1,0]);axc=fig.add_subplot(gs[1,1],sharey=axb);y=np.arange(len(b))[::-1]
    labels=[x.replace('_',' ').capitalize() for x in b.index]
    for i,(idx,row) in enumerate(b.iterrows()):
        yi=y[i];axb.plot([row.CTRL_ro30,row.ND_ro30],[yi-.09,yi+.09],color='#B9B9B9',lw=1.6,zorder=2);axb.scatter(row.ND_ro30,yi+.09,color=red,s=38,zorder=3);axb.scatter(row.CTRL_ro30,yi-.09,facecolor='white',edgecolor=gray,linewidth=1.5,s=42,zorder=4)
    axb.set_yticks(y,labels);axb.set_ylim(-.55,len(b)-.45);axb.set_xlim(0,36);axb.set_xticks(np.arange(0,36,10));axb.set_xlabel('Documented phenotype prevalence (%)')
    axb.legend(handles=[Line2D([],[],marker='o',ls='none',color=red,label=f"ND-CNV (n={s['nd_total']:,})"),Line2D([],[],marker='o',ls='none',color=gray,markerfacecolor='white',label=f"Matched intervals (n={s['ctrl_total']:,})")],loc='lower center',bbox_to_anchor=(.5,1.01),ncol=1,fontsize=9)
    axc.axvline(1,ls='--',color='#999999',lw=1.1,zorder=1)
    for i,(idx,row) in enumerate(g.iterrows()):
        yi=y[i];axc.plot([row.ci_low,row.ci_high],[yi,yi],color=red,lw=1.5,zorder=2);axc.scatter(row.odds_ratio,yi,s=40,facecolor=red if row.p_value<.05 else 'white',edgecolor=red,linewidth=1.4,zorder=3)
    axc.set_xscale('log');axc.set_xlim(.5,2.65);axc.set_xticks([.5,1,2],['0.5','1','2']);axc.minorticks_off();axc.set_xlabel('Adjusted odds ratio (95% CI)');axc.tick_params(axis='y',left=False,labelleft=False)
    axc.legend(handles=[Line2D([],[],marker='o',ls='none',color=red,label='Nominal P < 0.05'),Line2D([],[],marker='o',ls='none',color=red,markerfacecolor='white',label='Nominal P ≥ 0.05')],loc='lower center',bbox_to_anchor=(.5,1.01),ncol=1,fontsize=9)
    for ax,l,t in [(axb,'B','Descriptive comparison'),(axc,'C','Adjusted comparison')]:
        ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',color=light,lw=.65);ax.set_axisbelow(True);ax.text(-.32 if l=='B' else -.13,1.24,l,transform=ax.transAxes,fontsize=19,fontweight='bold',va='top');ax.text(.5,1.24,t,transform=ax.transAxes,fontsize=11,fontweight='bold',ha='center',va='top')
    # Use original figure A3 raster without cropping or redrawing.
    axd=fig.add_axes([.04,.025,.92,.30]);axd.imshow(plt.imread(impath));axd.axis('off');axd.text(-.105,1.03,'D',transform=axd.transAxes,fontsize=19,fontweight='bold',va='top')
    for ext in ['png','svg','pdf']:fig.savefig(a.output_dir/f'Figure_S3_NDCNV.{ext}',dpi=600,bbox_inches='tight',facecolor='white')
    fig.savefig(a.output_dir/'Figure_S3_preview.png',dpi=150,bbox_inches='tight',facecolor='white');plt.close(fig)
    audit={'source_manifest':manifest,'inputs':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(a.input_dir.iterdir()) if f.is_file()},'cohort':s,'phenotypes':list(b.index),'nominal_significant':int((g.p_value<.05).sum()),'fdr_significant':int((g.p_fdr<.05).sum()),'interpretation':'B includes overlapping exposure groups; C excludes dual exposure and adjusts for covariates. Differences between B and C cannot be attributed to adjustment alone. D is archived artwork; original PCA was generated in controlled Workbench.'}
    (a.output_dir/'Figure_S3_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
if __name__=='__main__':main()
