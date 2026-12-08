"""Reconstruct the base counts from raw tracts and test restored sites against 73 individual masks."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

from restore import CHROMS, ROOT, OUT, TIE, RESULTS, SCORED, SPEC


def union(intervals):
    result=[]
    for a,b in sorted(intervals):
        if result and a<=result[-1][1]:
            result[-1][1]=max(b,result[-1][1])
        else:
            result.append([a,b])
    return result


def two_women(table):
    events=[]
    for _,person in table.groupby('ID',sort=False):
        merged=union(zip(person.start-1,person.end-1))
        events.extend((p,change) for a,b in merged for p,change in ((a,1),(b,-1)))
    if not events:return []
    pos,changes=np.asarray(events,dtype=np.int64).T
    points,ix=np.unique(pos,return_inverse=True)
    level=np.cumsum(np.bincount(ix,weights=changes))
    assert level.min()>=0 and level[-1]==0
    return union(zip(points[:-1][level[:-1]>=2],points[1:][level[:-1]>=2]))


def masked_bp(shared,exclusions):
    j=0
    overlap=0
    for left,right in shared:
        while j<len(exclusions) and exclusions[j][1]<=left:j+=1
        k=j
        while k<len(exclusions) and exclusions[k][0]<right:
            a,b=exclusions[k]
            overlap+=max(0,min(right,b)-max(left,a))
            k+=1
    return overlap


def run(chromosomes,partial):
    dest=OUT/'partial' if partial else OUT
    counts=pd.read_csv(dest/'coverage-by-chromosome.tsv',sep='\t',dtype={'chrom':str}).set_index(['chrom','specimen','method','arm'])
    masks=pd.read_csv(ROOT/'recombination/long_masks.tsv',sep='\t',dtype={'chr':str})
    qc=[]
    examples=[]
    for ch in chromosomes:
        cohort=json.loads((TIE/'modern/intersection'/f'chr{ch}.json').read_text())
        assert len(set(cohort['samples']))==73 and cohort['unique_samples']==73
        with zipfile.ZipFile(ROOT.parent/'plink.GRCh37.map.zip') as maps:
            genetic=pd.read_csv(maps.open(f'plink.chr{ch}.GRCh37.map'),sep=r'\s+',header=None)
        bs=genetic[3].to_numpy()
        cs=genetic[2].to_numpy()
        selected={}
        for spec in SPEC:
            folder=RESULTS/f'chr{ch}.{spec}'
            logged=json.loads((folder/'complete.json').read_text())
            with np.load(folder/'added-sites.npz') as f:
                pos19=f['pos19'];pos38=f['pos38']
                assert len(np.unique(pos19))==len(pos19)==len(np.unique(pos38))==logged['restored_rows']
                assert logged['homozygous_alt_added']==np.count_nonzero(f['dosage']==2)
                assert logged['all73_ref_in_strict_fossil_open']==logged['restored_rows']+logged['already_in_actual_caller_input']+logged['discordant_excluded_missing_rows']
                selected[spec]=pos38-1
                with np.load(TIE/'fossil'/f'chr{ch}.{spec}.npz') as raw:
                    ix=raw['pos19'].searchsorted(pos19)
                    for field in ('pos19','pos38','ref','alt','dosage','transversion'):
                        assert np.array_equal(raw[field][ix],f[field])
                    assert raw['strict'][ix].all() and raw['fossil_open'][ix].all()
                    assert np.all(raw['gq'][ix]>=30) and np.all(raw['dp'][ix]>=10)
                    if ch in ('1','X'):
                        for dosage in (1,2):
                            pool=np.flatnonzero(f['dosage']==dosage)
                            if len(pool)==0:continue
                            k=pool[len(pool)//2]
                            j=ix[k]
                            examples.append([ch,spec,int(pos19[k]),int(pos38[k]),f['ref'][k].decode(),
                                             f['alt'][k].decode(),int(dosage),int(raw['dp'][j]),float(raw['gq'][j]),
                                             bool(raw['reverse'][j]),bool(f['catalog'][k]),73])
            gaps=masks[(masks.chr==ch)&(masks.specimen==spec)]
            gap=union(zip(gaps.start,gaps.end))
            for arm in ('original','restored','off_catalog','transversions'):
                source=SCORED/f'chr{ch}.{spec}.ibd.tsv' if arm=='original' else folder/(arm+'.ibd.tsv')
                if arm!='original':assert hashlib.sha256(source.read_bytes()).hexdigest()==logged['arms'][arm]['calls_sha256']
                data=pd.read_csv(source,sep='\t',dtype={'chrom':str})
                expected='23' if ch=='X' else ch
                assert set(data.chrom)<=set([expected]) and data.slod.ge(4).all()
                lo=data.start.to_numpy();hi=data.end.to_numpy()
                scale=2/3 if ch=='X' else 1
                cm=(np.interp(hi,bs,cs)-np.interp(lo,bs,cs))*scale
                for method,keep in (('physical',hi-lo>=50000),('genetic',(lo>=bs[0])&(hi<=bs[-1])&(cm>=0.05))):
                    spans=two_women(data.loc[keep])
                    bases=sum(b-a for a,b in spans)
                    assert bases==counts.loc[(ch,spec,method,arm),'shared_bp']
                    qc.append([ch,spec,method,arm,int(keep.sum()),bases,masked_bp(spans,gap)])
        allpos=np.unique(np.concatenate(list(selected.values())))
        for s in cohort['samples']:
            # These are the individual reference-call bits before cohort intersection.
            with gzip.open(TIE/'modern/samples'/f'chr{ch}'/(s+'.bits.gz'),'rb') as inp:
                bits=np.frombuffer(inp.read(),np.uint8)
            assert np.all(((bits[allpos//8]>>(allpos%8))&1)==1),(ch,s)
    val=pd.DataFrame(qc,columns=['chrom','specimen','method','arm','retained_tracts','verified_shared_bp','bp_inside_long_exclusions'])
    val.to_csv(dest/'independent-verification.tsv',sep='\t',index=False)
    if examples:
        columns=['chrom','specimen','hg19_pos1','hg38_pos1','hg19_ref','hg19_alt','fossil_alt_dosage',
                 'fossil_dp','fossil_gq','reverse_lift','in_Zenodo','high_quality_modern_hom_ref']
        pd.DataFrame(examples,columns=columns).to_csv(dest/'added-site-examples.tsv',sep='\t',index=False)
    print(f'Confirmed {len(qc)} footprint totals across {len(chromosomes)} chromosomes and independently checked all added loci for all 73 women.',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--partial',nargs='+')
    args=parser.parse_args()
    run(args.partial or CHROMS,bool(args.partial))
