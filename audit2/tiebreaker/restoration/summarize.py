"""Recalculate the paired empirical X:A comparisons and their 10 Mb window intervals."""
import argparse
import csv
import json
from pathlib import Path
import sys
import zipfile
import numpy as np
import pandas as pd
from restore import CHROMS, GENOMES, MODES, OUT, RESULTS, ROOT, SCORED, SPEC, covered

sys.path.insert(0,str(ROOT/'followup'))
from harris_band import shared,overlap

RULES=('physical','genetic')
ARMS=('original',)+MODES
WIDTH=10_000_000
def counts_by_window(bounds,spans):
    return np.array([overlap([(a,b)],spans) for a,b in bounds],dtype=np.int64)

def write_table(table,path):
    tmp=path.with_name(path.name+'.tmp')
    table.to_csv(tmp,sep='\t',index=False,compression='gzip' if path.suffix=='.gz' else None)
    tmp.replace(path)

def derive(ch,sp,folder):
    cache=pd.read_csv(ROOT/'followup/wgs-window-cache'/f'NYGC73-chr{ch}.tsv',sep='\t')
    control=cache[cache.specimen==sp]
    physical=control[control.method=='physical'].sort_values('start')
    intervals=list(zip(physical.start,physical.end))
    denom=physical.denom.to_numpy()
    with zipfile.ZipFile(ROOT.parent/'plink.GRCh37.map.zip') as z,z.open(f'plink.chr{ch}.GRCh37.map') as f:
        bp,cm=np.loadtxt(f,usecols=(3,2),unpack=True)
    scale=2/3 if ch=='X' else 1
    with np.load(folder/'added-sites.npz') as z:
        p0=z['pos19']-1
        homo=z['dosage']==2
    records=[];intersections={}
    for arm in ARMS:
        file=SCORED/f'chr{ch}.{sp}.ibd.tsv' if arm=='original' else folder/(arm+'.ibd.tsv')
        with file.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
        starts=np.fromiter((int(r['start']) for r in rows),np.int64)
        ends=np.fromiter((int(r['end']) for r in rows),np.int64)
        assert np.all(ends>starts)
        assert all(float(r['slod'])>=4 and r['chrom']==('23' if ch=='X' else ch) for r in rows)
        genetic=(starts>=bp[0])&(ends<=bp[-1])&(scale*(np.interp(ends,bp,cm)-np.interp(starts,bp,cm))>=.05)
        for method,keep in [('physical',ends-starts>=50000),('genetic',genetic)]:
            passed=[r for r,flag in zip(rows,keep) if flag]
            spans=shared(passed);num=counts_by_window(intervals,spans)
            if arm=='original':
                old=control[control.method==method].sort_values('start')
                assert np.array_equal(num,old.bp.to_numpy()) and np.array_equal(denom,old.denom.to_numpy()),(ch,sp,method)
                se=np.array(spans,dtype=np.int64).reshape(-1,2)
                inside=covered(se[:,0],se[:,1],p0)
                intersections[method]=int(np.sum(homo&inside))
            for (a,b),n,d in zip(intervals,num,denom):records.append((ch,sp,method,arm,a,b,n,d))
    qc=json.loads((folder/'complete.json').read_text())
    vals={k:v for k,v in qc.items() if not isinstance(v,dict)}
    vals['new_homozygotes_inside_original_physical_calls']=intersections['physical']
    vals['new_homozygotes_inside_original_genetic_calls']=intersections['genetic']
    for arm,d in qc['arms'].items():vals[arm+'_rows']=d['added_rows']
    return records,vals

def bootstrap(x,a,dx,da):
    # Draw entire windows, stratifying by chromosome class; preserve all arms in each draw.
    points=(x.sum(axis=0)/dx.sum())/(a.sum(axis=0)/da.sum())
    rng=np.random.default_rng(779119)
    draws=[]
    with np.errstate(divide='ignore',invalid='ignore'):
        for _ in range(20):
            u=rng.integers(len(x),size=(500,len(x)));v=rng.integers(len(a),size=(500,len(a)))
            draws.append((x[u].sum(axis=1)/dx[u].sum(axis=1)[:,None])/(a[v].sum(axis=1)/da[v].sum(axis=1)[:,None]))
    return points,np.vstack(draws)

def run(partial=False):
    columns=['chrom','specimen','method','arm','start','end','shared_bp','accessible_bp']
    records=[];account=[]
    for ch in CHROMS:
        for sp in SPEC:
            folder=RESULTS/f'chr{ch}.{sp}'
            if not (folder/'complete.json').exists():
                if partial:continue
                raise RuntimeError(f'Missing completed {sp} chromosome {ch}')
            data,q=derive(ch,sp,folder);records+=data;account.append(q)
    if not records:return
    data=pd.DataFrame(records,columns=columns)
    dest=OUT/'partial' if partial else OUT
    dest.mkdir(exist_ok=True)
    write_table(data,dest/'coverage-windows.tsv.gz')
    write_table(pd.DataFrame(account),dest/'site-accounting.tsv')
    by=data.groupby(['chrom','specimen','method','arm'],as_index=False)[['shared_bp','accessible_bp']].sum()
    write_table(by,dest/'coverage-by-chromosome.tsv')
    if partial:return
    assert len(by)==23*len(SPEC)*len(RULES)*len(ARMS) and len(account)==69
    gold=pd.read_csv(ROOT/'followup/verified-ratio-components.tsv',sep='\t').query('cohort=="NYGC73"').set_index(['specimen','measurement'])
    output=[]
    for (sp,rule),g in data.groupby(['specimen','method']):
        blocks=[]
        for region in (g[g.chrom=='X'],g[g.chrom!='X']):
            n=region.pivot(index=['chrom','start'],columns='arm',values='shared_bp')[list(ARMS)]
            d=region.pivot(index=['chrom','start'],columns='arm',values='accessible_bp')[list(ARMS)]
            assert n.notna().all().all() and d.nunique(axis=1).eq(1).all()
            blocks.append((n.to_numpy(),d.original.to_numpy()))
        (x,dx),(a,da)=blocks
        ratios,draws=bootstrap(x,a,dx,da)
        original=gold.loc[sp,rule]
        assert (x[:,0].sum(),a[:,0].sum(),dx.sum(),da.sum())==(original.X_shared_bp,original.autosome_shared_bp,original.X_accessible_bp,original.autosome_accessible_bp)
        assert np.isclose(ratios[0],original.X_to_A,atol=1e-12)
        for i,arm in enumerate(ARMS):
            valid=np.isfinite(draws[:,i])&np.isfinite(draws[:,0])
            b=draws[valid];assert len(b)>0
            limits=np.quantile(b[:,i],[.025,.975])
            diff=np.quantile(b[:,i]-b[:,0],[.025,.975])
            output.append([sp,rule,arm,int(x[:,i].sum()),int(dx.sum()),int(a[:,i].sum()),int(da.sum()),
                           ratios[i],*limits,ratios[i]-ratios[0],*diff,int(valid.sum()),len(draws)])
    columns=['specimen','cutoff','arm','X_bp','X_denom','autosomal_bp','A_denom','XA','ci_low','ci_high','change_from_original','change_lo','change_hi','finite_draws','resamples']
    out=pd.DataFrame(output,columns=columns)
    write_table(out,dest/'paired-ratios.tsv')
    print(out.query('arm in ["original","restored"]').round(4).to_string(index=False),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--partial',action='store_true')
    run(ap.parse_args().partial)
