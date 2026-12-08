"""Paired X:A ratios and contrasts using the archived 10 Mb windows and block bootstrap."""
import argparse
import csv
import json
import os
from pathlib import Path
import sys
import zipfile
import numpy as np
import pandas as pd
from design import CHROM,SPEC,OUT,ROOT,REST,SEEDS,digest,dump
sys.dont_write_bytecode=True
sys.path.insert(0,str(REST))
from summarize import bootstrap,counts_by_window,write_table
from verify_results import two_women,union
from mask_sensitivity import intersection

REFERENCE=('original','transversions','restored')
ARMS=(*REFERENCE,*SEEDS)
def get_shared(raw,method,bp,cm,scale):
    start=raw.start.to_numpy()
    end=raw.end.to_numpy()
    keep=(end-start)>=50_000
    if method=='genetic':
        keep=(start>=bp[0])&(end<=bp[-1])&(scale*(np.interp(end,bp,cm)-np.interp(start,bp,cm))>=0.05)
    return two_women(raw.loc[keep])
def windows(ch):
    path=OUT/'blocks'/f'chr{ch}.tsv.gz'
    if path.exists():return True
    folders={sp:OUT/'calls'/f'chr{ch}.{sp}' for sp in SPEC}
    if not all((folder/(arm+'.json')).exists() for folder in folders.values() for arm in SEEDS):return False
    existing=pd.read_csv(REST/'mask-clipped-windows.tsv.gz',sep='\t',dtype={'chrom':str})
    masks=pd.read_csv(ROOT/'recombination/long_masks.tsv',sep='\t',dtype={'chr':str})
    with zipfile.ZipFile(ROOT.parent/'plink.GRCh37.map.zip') as m,m.open(f'plink.chr{ch}.GRCh37.map') as f:
        bp,cm=np.loadtxt(f,usecols=(3,2),unpack=True)
    scale=2/3 if ch=='X' else 1
    out=[]
    people={f'W{i:02}' for i in range(1,74)}
    for sp,folder in folders.items():
        old=existing[(existing.chrom==ch)&(existing.specimen==sp)&existing.arm.isin(REFERENCE)]
        out.append(old)
        masked=masks[(masks.chr==ch)&(masks.specimen==sp)]
        exclude=union(zip(masked.start,masked.end))
        for arm in SEEDS:
            callfile=folder/(arm+'.ibd.tsv')
            check=json.loads((folder/(arm+'.json')).read_text())
            assert digest(callfile)==check['sha256']
            raw=pd.read_csv(callfile,sep='\t',dtype={'chrom':str})
            assert len(raw)==check['tracts'] and raw.chrom.eq('23' if ch=='X' else ch).all()
            assert raw.slod.ge(4).all() and raw.end.gt(raw.start).all() and set(raw.ID)<=people
            for method in ['physical','genetic']:
                shared=get_shared(raw,method,bp,cm,scale)
                sub=old[(old.arm=='transversions')&(old.method==method)].sort_values('start').copy()
                bins=list(zip(sub.start,sub.end))
                sub['arm']=arm
                sub['shared_bp']=counts_by_window(bins,shared)
                sub['mask_overlap_bp']=counts_by_window(bins,list(intersection(shared,exclude)))
                sub['clipped_bp']=sub.shared_bp-sub.mask_overlap_bp
                assert sub.shared_bp.sum()==sum(b-a for a,b in shared)
                assert sub.clipped_bp.between(0,sub.accessible_bp).all()
                out.append(sub)
    path.parent.mkdir(exist_ok=True)
    write_table(pd.concat(out,ignore_index=True),path)
    return True
def report():
    completed=[ch for ch in CHROM if windows(ch)]
    print('complete chromosome blocks',len(completed),'of',len(CHROM),flush=True)
    if len(completed)!=len(CHROM):return
    blocks=pd.concat([pd.read_csv(OUT/'blocks'/f'chr{ch}.tsv.gz',sep='\t',dtype={'chrom':str}) for ch in CHROM],ignore_index=True)
    assert not blocks.duplicated(['chrom','specimen','method','arm','start']).any()
    write_table(blocks,OUT/'coverage-windows.tsv.gz')
    by=blocks.groupby(['chrom','specimen','method','arm'],as_index=False)[['shared_bp','accessible_bp','clipped_bp']].sum()
    assert len(by)==23*3*2*len(ARMS)
    write_table(by,OUT/'coverage-by-chromosome.tsv')
    ref=pd.read_csv(REST/'paired-ratios.tsv',sep='\t').set_index(['specimen','cutoff','arm'])
    refclip=pd.read_csv(REST/'mask-clipped-ratios.tsv',sep='\t').set_index(['specimen','cutoff','arm'])
    records=[];diffs=[];mc=[]
    for (sp,method),group in blocks.groupby(['specimen','method']):
        for metric in ['shared_bp','clipped_bp']:
            parts=[]
            for region in (group[group.chrom=='X'],group[group.chrom!='X']):
                n=region.pivot(index=['chrom','start'],columns='arm',values=metric)[list(ARMS)]
                d=region.pivot(index=['chrom','start'],columns='arm',values='accessible_bp')[list(ARMS)]
                assert n.notna().all().all() and d.nunique(axis=1).eq(1).all()
                parts.append((n.to_numpy(),d.original.to_numpy()))
            (x,dx),(a,da)=parts
            points,draws=bootstrap(x,a,dx,da)
            for i,arm in enumerate(ARMS):
                vals=draws[np.isfinite(draws[:,i]),i]
                ci=np.quantile(vals,[.025,.975])
                records.append(dict(specimen=sp,cutoff=method,coverage=metric,arm=arm,X_shared=int(x[:,i].sum()),X_accessible=int(dx.sum()),A_shared=int(a[:,i].sum()),A_accessible=int(da.sum()),XA=points[i],lo=ci[0],hi=ci[1],finite=len(vals),total=len(draws)))
                if arm in REFERENCE:
                    gold=(ref if metric=='shared_bp' else refclip).loc[(sp,method,arm)]
                    assert np.allclose([points[i],*ci],[gold.XA,gold.ci_low,gold.ci_high],rtol=0,atol=5e-11)
                for j,comp in enumerate(REFERENCE):
                    if comp==arm:continue
                    valid=np.isfinite(draws[:,i])&np.isfinite(draws[:,j])
                    delta=draws[valid,i]-draws[valid,j]
                    ci_d=np.quantile(delta,[.025,.975])
                    diffs.append(dict(specimen=sp,cutoff=method,coverage=metric,arm=arm,comparator=comp,difference=points[i]-points[j],lo=ci_d[0],hi=ci_d[1],finite=int(valid.sum()),total=len(draws)))
            vals=points[[ARMS.index(v) for v in ('local1','local2','local3')]]
            mc.append(dict(specimen=sp,cutoff=method,coverage=metric,local1=vals[0],local2=vals[1],local3=vals[2],mean=vals.mean(),sd=vals.std(ddof=1),minimum=vals.min(),maximum=vals.max(),global1=points[ARMS.index('global1')],transversions=points[ARMS.index('transversions')],restored=points[ARMS.index('restored')]))
    write_table(pd.DataFrame(records),OUT/'ratios.tsv')
    write_table(pd.DataFrame(diffs),OUT/'paired-contrasts.tsv')
    write_table(pd.DataFrame(mc),OUT/'draw-spread.tsv')
    print(pd.DataFrame(mc).query('coverage=="shared_bp"').round(4).to_string(index=False),flush=True)
if __name__=='__main__':
    report()
