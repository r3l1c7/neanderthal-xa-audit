"""Apply the denominator mask to the called numerator within every 10 Mb window."""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from restore import CHROMS, ROOT, OUT, RESULTS, SCORED, SPEC
from summarize import ARMS, bootstrap, counts_by_window, write_table
from verify_results import union, two_women


def intersection(a,b):
    i=j=0
    while i<len(a) and j<len(b):
        lo=max(a[i][0],b[j][0]);hi=min(a[i][1],b[j][1])
        if hi>lo:yield lo,hi
        if a[i][1]<=b[j][1]:i+=1
        else:j+=1


def run():
    win=pd.read_csv(OUT/'coverage-windows.tsv.gz',sep='\t',dtype={'chrom':str})
    verify=pd.read_csv(OUT/'independent-verification.tsv',sep='\t',dtype={'chrom':str}).set_index(['chrom','specimen','method','arm'])
    gaps=pd.read_csv(ROOT/'recombination/long_masks.tsv',sep='\t',dtype={'chr':str})
    win['mask_overlap_bp']=np.int64(-1)
    with zipfile.ZipFile(ROOT.parent/'plink.GRCh37.map.zip') as maps:
        for ch in CHROMS:
            with maps.open('plink.chr'+ch+'.GRCh37.map') as f:bp,cm=np.loadtxt(f,usecols=(3,2),unpack=True)
            factor=2/3 if ch=='X' else 1
            for sp in SPEC:
                gg=gaps[(gaps.chr==ch)&(gaps.specimen==sp)]
                mask=union(zip(gg.start,gg.end))
                for arm in ARMS:
                    src=SCORED/f'chr{ch}.{sp}.ibd.tsv' if arm=='original' else RESULTS/f'chr{ch}.{sp}'/(arm+'.ibd.tsv')
                    raw=pd.read_csv(src,sep='\t')
                    a=raw.start.to_numpy();b=raw.end.to_numpy()
                    genetic=(a>=bp[0])&(b<=bp[-1])&(factor*(np.interp(b,bp,cm)-np.interp(a,bp,cm))>=.05)
                    for method,keep in (('genetic',genetic),('physical',b-a>=50000)):
                        spans=two_women(raw.loc[keep])
                        bad=list(intersection(spans,mask))
                        sel=(win.chrom==ch)&(win.specimen==sp)&(win.arm==arm)&(win.method==method)
                        sub=win[sel].sort_values('start')
                        losses=counts_by_window(list(zip(sub.start,sub.end)),bad)
                        assert losses.sum()==verify.loc[(ch,sp,method,arm),'bp_inside_long_exclusions']
                        win.loc[sub.index,'mask_overlap_bp']=losses
    assert win.mask_overlap_bp.ge(0).all()
    win['clipped_bp']=win.shared_bp-win.mask_overlap_bp
    assert win.clipped_bp.between(0,win.accessible_bp).all()
    write_table(win,OUT/'mask-clipped-windows.tsv.gz')
    rows=[]
    for (sp,method),group in win.groupby(['specimen','method']):
        compartments=[]
        for region in (group[group.chrom=='X'],group[group.chrom!='X']):
            n=region.pivot(index=['chrom','start'],columns='arm',values='clipped_bp')[list(ARMS)]
            d=region.pivot(index=['chrom','start'],columns='arm',values='accessible_bp')[list(ARMS)]
            assert d.nunique(axis=1).eq(1).all()
            compartments.append((n.to_numpy(),d.original.to_numpy()))
        (x,dx),(a,da)=compartments
        est,draws=bootstrap(x,a,dx,da)
        for i,arm in enumerate(ARMS):
            valid=draws[np.isfinite(draws[:,i])&np.isfinite(draws[:,0])]
            rows.append([sp,method,arm,x[:,i].sum(),dx.sum(),a[:,i].sum(),da.sum(),est[i],
                         *np.quantile(valid[:,i],[.025,.975]),est[i]-est[0],
                         *np.quantile(valid[:,i]-valid[:,0],[.025,.975]),len(valid)])
    columns=['specimen','cutoff','arm','clipped_X_bp','X_denom','clipped_A_bp','A_denom','XA','ci_low','ci_high','change','change_lo','change_hi','valid_draws']
    write_table(pd.DataFrame(rows,columns=columns),OUT/'mask-clipped-ratios.tsv')


if __name__=='__main__':
    run()
