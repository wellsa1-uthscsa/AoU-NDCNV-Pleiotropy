#!/usr/bin/env python3
"""Generate ND-CNV Paper 1 supplemental Figure S1 from frozen reference intervals.

No participant-level data or regression outputs are read. Coordinates are BED
(0-based, half-open). Each control interval is counted once, regardless of the
number of ND regions it intersects. Geometry audit is NOT an SV exposure audit.
Run: python Figure_S1.py [--input-dir inputs] [--output-dir outputs]
"""
from pathlib import Path
import argparse
import json
import hashlib
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
EXPOSURE = {'ND-CNV':'#C52222','ND-DEL':'#16803C','ND-DUP':'#0759A6','CTRL':'#777777'}
INK='#222222'; PALE='#F5F7F9'; BORDER='#C9CED4'
# GRCh38 primary assembly chromosome lengths (bp), chromosomes 1–22.
CHR_LENGTH = dict(zip([f'chr{i}' for i in range(1,23)], [
    248956422,242193529,198295559,190214555,181538259,170805979,
    159345973,145138636,138394717,133797422,135086622,133275309,
    114364328,107043718,101991189,90338345,83257441,80373285,
    58617616,64444167,46709983,50818468]))
FILES = {
 'assignments':'nd_cnv_loci_GRCh38_pad0kb_v1.0.bed.bed',
 'unique_raw':'ND_CNV_loci_hg38_intervalmatch_raw.bed',
 'controls_raw':'nd_matched_controls.segdup_gc_matched.tsv',
 'unique_padded':'ND_CNV_loci_hg38_intervalmatch_padded_100kb.bed',
 'controls_padded':'nd_padded_matched_controls.segdup_gc_matched.tsv',
}

def apply_style():
    mpl.rcParams.update({'font.family':'sans-serif', 'font.sans-serif':['Arial','Liberation Sans','DejaVu Sans'],
        'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'axes.linewidth':0.8,
        'xtick.labelsize':8,'ytick.labelsize':8,'xtick.major.width':0.8,'ytick.major.width':0.8,
        'lines.linewidth':1.2,'legend.fontsize':8,'legend.frameon':False,
        'figure.facecolor':'white','axes.facecolor':'white','text.color':INK,'axes.labelcolor':INK,
        'xtick.color':INK,'ytick.color':INK,'svg.fonttype':'none','pdf.fonttype':42,
        'savefig.dpi':600,'savefig.facecolor':'white'})

def read_bed(path, allow_padded_overhang=False):
    df=pd.read_csv(path,sep='\t',header=None,names=['chrom','start','end','name','score','strand'])
    df=df.loc[df.chrom.isin(CHR_LENGTH)].copy()
    assert (df.end>df.start).all() and (df.start>=0).all()
    if not allow_padded_overhang:
        assert (df.end<=df.chrom.map(CHR_LENGTH)).all()
    df['length']=df.end-df.start
    return df

def read_controls(path):
    df=pd.read_csv(path,sep='\t')
    df=df.loc[df.chrom.isin(CHR_LENGTH)].copy()
    assert (df.end-df.start==df.length).all()
    assert (df.length>0).all() and (df.start>=0).all()
    assert (df.end<=df.chrom.map(CHR_LENGTH)).all()
    return df

def reference_audit(nd,controls):
    nd=nd.drop_duplicates(['chrom','start','end'])
    # Matrix of intersection lengths, with zero for cross-chromosome pairs.
    bp=np.maximum(0,np.minimum(controls.end.to_numpy()[:,None],nd.end.to_numpy()[None,:])-
                     np.maximum(controls.start.to_numpy()[:,None],nd.start.to_numpy()[None,:]))
    bp*=controls.chrom.to_numpy()[:,None]==nd.chrom.to_numpy()[None,:]
    any_overlap=(bp>0).any(axis=1)
    ro30=((bp/controls.length.to_numpy()[:,None]>=.30)&
          (bp/nd.length.to_numpy()[None,:]>=.30)).any(axis=1)
    own_overlap=((controls.chrom==controls.nd_chrom)&(controls.start<controls.nd_end)&(controls.end>controls.nd_start))
    gc_delta=(controls.gc-controls.nd_gc).abs()
    sd_delta=(controls.segdup_frac-controls.nd_segdup_frac).abs()
    target_coords=set(zip(nd.chrom,nd.start,nd.end))
    assert set(zip(controls.nd_chrom,controls.nd_start,controls.nd_end))==target_coords
    return {'n_nd_unique_intervals':len(nd),'n_nd_intervals_past_chr_end':int((nd.end>nd.chrom.map(CHR_LENGTH)).sum()),'n_control_intervals':len(controls),
        'n_match_groups':int(controls.nd_id.nunique()),'same_chromosome':int((controls.chrom==controls.nd_chrom).sum()),
        'exact_length':int((controls.length==controls.nd_end-controls.nd_start).sum()),
        'gc_within_0.02':int((gc_delta<=.02+1e-12).sum()),'segdup_within_0.05':int((sd_delta<=.05+1e-12).sum()),
        'max_abs_gc_difference':float(gc_delta.max()),'max_abs_segdup_difference':float(sd_delta.max()),
        'n_no_overlap':int((~any_overlap).sum()),'n_overlap_below_ro30':int((any_overlap&~ro30).sum()),
        'n_any_overlap':int(any_overlap.sum()),'n_ro30_overlap':int(ro30.sum()),
        'n_own_target_any_overlap':int(own_overlap.sum()),
        'min_controls_per_target':int(controls.groupby('nd_id').size().min()),
        'max_controls_per_target':int(controls.groupby('nd_id').size().max())}

def clean(ax):
    ax.spines[['top','right']].set_visible(False)
    ax.set_axisbelow(True)

def panel(ax,letter,title):
    ax.set_title(title,loc='left',pad=11,fontweight='normal')
    ax.text(-.10,1.095,letter,transform=ax.transAxes,fontsize=17,fontweight='bold',ha='right',va='bottom')

def ecdf(ax,values,color,label,ls='-'):
    x=np.sort(np.asarray(values)); y=np.arange(1,len(x)+1)/len(x)
    ax.step(np.r_[x[0],x],np.r_[0,y],where='post',color=color,lw=1.8,label=label,ls=ls)

def feature(ax,control,feature,ndfeature,tol,label):
    x=control[ndfeature].to_numpy(); y=control[feature].to_numpy()
    lo=min(x.min(),y.min()); hi=max(x.max(),y.max()); margin=(hi-lo)*.08
    lo=max(0,lo-margin); hi=hi+margin
    line=np.linspace(lo,hi,250)
    ax.fill_between(line,np.maximum(0,line-tol),line+tol,color='#E7EAED',zorder=0)
    ax.plot(line,line,color=INK,lw=1,ls='--',zorder=1)
    ax.scatter(x,y,s=11,alpha=.45,color=EXPOSURE['CTRL'],edgecolor='none',zorder=2)
    ax.set_xlim(lo,hi); ax.set_ylim(lo,hi); ax.set_aspect('equal',adjustable='box')
    ax.set_xlabel('ND-CNV locus fraction'); ax.set_ylabel('Matched interval fraction')
    ax.set_title(label,fontsize=9,pad=5)
    ax.text(.04,.96,f'±{tol:.02f} tolerance',transform=ax.transAxes,ha='left',va='top',fontsize=8,
            bbox=dict(fc='white',ec='none',alpha=.8,pad=1))
    clean(ax)

def make_figure(assignments,nd,control,audits,out):
    apply_style()
    fig=plt.figure(figsize=(10.0,7.4))
    gs=fig.add_gridspec(3,3,left=.105,right=.975,top=.92,bottom=.115,hspace=.90,wspace=.58,
                        height_ratios=[.87,1.43,.68],width_ratios=[1.12,1,1])
    a=fig.add_subplot(gs[0,:]); b=fig.add_subplot(gs[1,0]); c1=fig.add_subplot(gs[1,1]); c2=fig.add_subplot(gs[1,2]); d=fig.add_subplot(gs[2,:])
    # Panel A: positions scaled within chromosome to retain legibility for all autosomes.
    for i in range(1,23):
        if i%2: a.axvspan(i-.5,i+.5,color=PALE,zorder=0)
    for name,track,col in [('DEL',1,EXPOSURE['ND-DEL']),('DUP',0,EXPOSURE['ND-DUP'])]:
        sub=assignments.loc[assignments.direction==name]
        ci=sub.chrom.str[3:].astype(int).to_numpy(); length=sub.chrom.map(CHR_LENGTH).to_numpy()
        x1=ci-.5+sub.start.to_numpy()/length; x2=ci-.5+sub.end.to_numpy()/length
        a.hlines(np.full(len(sub),track),x1,x2,color=col,lw=2.0,zorder=3)
        a.scatter((x1+x2)/2,np.full(len(sub),track),s=13,c=col,edgecolors='white',linewidths=.22,zorder=4)
    a.set_xlim(.5,22.5); a.set_ylim(-.42,1.42); a.set_xticks(range(1,23))
    a.set_yticks([0,1],labels=[f'DUP ({sum(assignments.direction=="DUP")})',f'DEL ({sum(assignments.direction=="DEL")})'])
    a.set_xlabel('Autosome (position scaled within chromosome)'); a.tick_params(axis='y',length=0)
    a.spines[['top','right','left']].set_visible(False)
    a.set_title('Genomic positions of curated ND-CNV intervals',loc='left',pad=10)
    a.text(-.025,1.13,'A',transform=a.transAxes,ha='right',va='bottom',fontsize=17,fontweight='bold')
    a.text(1,1.10,f'{len(assignments)} assignments | {len(nd)} unique autosomal regions',transform=a.transAxes,
           ha='right',va='bottom',fontsize=9,color=INK)
    # Panel B: distribution over unique targets and matched intervals.
    ecdf(b,nd.length/1e6,EXPOSURE['ND-CNV'],f'ND-CNV (n={len(nd)})')
    ecdf(b,control.length/1e6,EXPOSURE['CTRL'],f'Matched (n={len(control)})','--')
    b.set_xscale('log'); b.set_xlabel('Interval length (Mb)'); b.set_ylabel('Cumulative proportion')
    b.set_ylim(-.025,1.025); b.set_yticks([0,.25,.5,.75,1]); b.grid(axis='y',color='#E4E7EB',lw=.7)
    ticks=[.01,.1,1,10]; b.xaxis.set_major_locator(FixedLocator(ticks)); b.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f'{x:g}'))
    clean(b); panel(b,'B','Interval length'); b.legend(loc='lower right',fontsize=7.5)
    # Panel C: two direct matched-pair comparisons with prespecified tolerance bands.
    feature(c1,control,'gc','nd_gc',.02,'GC content')
    feature(c2,control,'segdup_frac','nd_segdup_frac',.05,'Segmental duplication')
    c1.text(-.25,1.16,'C',transform=c1.transAxes,ha='right',va='bottom',fontsize=17,fontweight='bold')
    # Panel D: coordinate overlap of reference intervals (not participant exposures).
    d.set_title('Overlap between matched intervals and curated ND-CNV regions',loc='left',pad=10)
    d.text(-.025,1.13,'D',transform=d.transAxes,ha='right',va='bottom',fontsize=17,fontweight='bold')
    cat=[('n_no_overlap','#D5D9DD','No overlap'),('n_overlap_below_ro30','#9B9B9B','Overlap, below ro30'),('n_ro30_overlap','#C52222','Reciprocal overlap ≥30%')]
    for y,(key,lbl) in enumerate([('raw','Raw'),('padded','±100 kb padded')]):
        stats=audits[key]; n=stats['n_control_intervals']; left=0
        for field,col,_ in cat:
            count=stats[field]; val=100*count/n
            d.barh(y,val,left=left,height=.48,color=col,edgecolor='white',lw=.6)
            d.text(left+val/2,y,f'{count} ({val:.1f}%)',ha='center',va='center',fontsize=8.5,
                   color='white' if field=='n_ro30_overlap' else INK)
            left+=val
    d.set_yticks([0,1],labels=['Raw','±100 kb padded']); d.invert_yaxis();d.set_xlim(0,100)
    d.set_xticks([0,25,50,75,100],labels=['0','25','50','75','100%']);d.tick_params(axis='y',length=0)
    d.spines[['top','right','left']].set_visible(False)
    handles=[mpl.patches.Patch(facecolor=col,label=lab) for _,col,lab in cat]
    d.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,-.27),ncol=3,handlelength=1.4,columnspacing=1.5,fontsize=8)
    # Exports share identical artwork; preview is separate for rapid visual review.
    for ext in ('png','svg','pdf'):
        fig.savefig(out/f'Figure_S1_NDCNV.{ext}',dpi=600,facecolor='white')
    fig.savefig(out/'Figure_S1_preview.png',dpi=150,facecolor='white')
    plt.close(fig)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input-dir',type=Path,default=ROOT/'inputs');p.add_argument('--output-dir',type=Path,default=ROOT/'outputs')
    args=p.parse_args(); inp=args.input_dir; out=args.output_dir;out.mkdir(parents=True,exist_ok=True)
    assignments=read_bed(inp/FILES['assignments']); assignments['direction']=assignments.name.str.extract(r'\b(del|dup)\b',expand=False).str.upper()
    assert assignments.direction.notna().all()
    nd=read_bed(inp/FILES['unique_raw']); control=read_controls(inp/FILES['controls_raw'])
    ndpad=read_bed(inp/FILES['unique_padded'],allow_padded_overhang=True); controlpad=read_controls(inp/FILES['controls_padded'])
    assert set(zip(assignments.chrom,assignments.start,assignments.end))==set(zip(nd.chrom,nd.start,nd.end))
    audits={'raw':reference_audit(nd,control),'padded':reference_audit(ndpad,controlpad)}
    # Validate the frozen primary reference resource; do not silently change it.
    assert len(assignments)==96 and len(nd)==51
    assert audits['raw']['n_control_intervals']==488
    result={'autosomal_assignments':len(assignments),'unique_autosomal_regions':len(nd),
            'assignment_directions':{k:int(v) for k,v in assignments.direction.value_counts().items()},
            'reference_geometry':audits,'input_sha256':{name:hashlib.sha256((inp/file).read_bytes()).hexdigest() for name,file in FILES.items()},
            'software':{'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':mpl.__version__}}
    (out/'Figure_S1_reference_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    make_figure(assignments,nd,control,audits,out)
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
