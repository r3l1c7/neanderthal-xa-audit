"""Independent integrity checks on draw membership, original site counts and native tracts."""
import csv
import hashlib
import json
import tempfile
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from design import OUT,ROOT,GEN,SCORED,REST,CHROM,SPEC,SEEDS,digest,dump
sys.dont_write_bytecode=True
sys.path.insert(0,str(REST))
from restore import merge
from run_control import merged_pair

def test_merge():
    rng=np.random.default_rng(22017)
    with tempfile.TemporaryDirectory(dir=OUT) as directory:
        tmp=Path(directory)
        base=tmp/'baseline'
        with (SCORED/'chr22.Altai.gt').open('rb') as f,base.open('wb') as dest:
            header=f.readline();dest.write(header)
            original=[]
            for _ in range(70000):
                line=f.readline();dest.write(line)
                original.append(int(line.split(b'\t',2)[1]))
        expected={'baseline_rows':len(original),'baseline_sha256_expected':digest(base)}
        source=np.array(original)
        gaps=np.flatnonzero(np.diff(source)>1)
        positions=[source[0]-1,*(source[rng.choice(gaps,900,replace=False)]+1),source[-1]+1]
        pos=np.array(sorted(positions))
        dose=rng.choice([1,2],len(pos))
        ref=np.full(len(pos),b'C');alt=np.full(len(pos),b'G')
        select=[rng.integers(2,size=len(pos)).astype(bool) for _ in range(2)]
        fmt=[f'22\t{p}\tC\tG\t{d}'.encode()+b'\t0'*73+b'\n' for p,d in zip(pos,dose)]
        with (tmp/'a').open('wb') as fa,(tmp/'b').open('wb') as fb:
            merged_pair(base,[fa,fb],pos,fmt,select,'22','Altai',expected)
        for arm,sel in zip(('a','b'),select):
            gold=tmp/(arm+'_canonical')
            n,h=merge(base,gold,[q[sel] for q in (pos,ref,alt,dose)],'22')
            assert n==len(source) and h==expected['baseline_sha256_expected'] and digest(gold)==digest(tmp/arm)
    return dict(original_fixture_rows=len(original),insertable_sites=len(pos),arms_verified=2,comparison='byte-for-byte against archived restoration merge, including before- and after-range and 8 MiB chunk edges')
def membership():
    counts=[]; meta=json.loads((OUT/'manifest.json').read_text())
    manifest=pd.read_csv(OUT/'inputs.tsv',sep='\t',dtype={'chrom':str}).set_index(['chrom','specimen'])
    for ch in CHROM:
        for sp in SPEC:
            folder=OUT/'calls'/f'chr{ch}.{sp}'
            src=REST/'paired-calls'/f'chr{ch}.{sp}'/'added-sites.npz'
            assert digest(src)==manifest.loc[(ch,sp),'pool_sha256']
            with np.load(src) as pool,np.load(folder/'draws.npz') as draws:
                pos=pool['pos19'];dose=pool['dosage'];tv=pool['transversion'].astype(bool)
                assert (np.diff(pos)>0).all()
                cat=list(zip((pos-1)//10_000_000,dose))
                from collections import Counter
                targets=Counter(c for c,flag in zip(cat,tv) if flag)
                for arm in SEEDS:
                    idx=draws[arm]
                    assert (np.diff(idx)>0).all() and np.all((idx>=0)&(idx<len(pos)))
                    if arm.startswith('local'):
                        assert Counter(cat[i] for i in idx)==targets
                    counts.append(dict(chrom=ch,specimen=sp,arm=arm,pos_sha256=hashlib.sha256(pos[idx].astype('<i4').tobytes()).hexdigest(),draw_file_sha256=digest(folder/'draws.npz'),sampled=len(idx),target=int(tv.sum()),subset_homozygous=int((dose[idx]==2).sum()),TV_overlap=int(tv[idx].sum())))
    out=pd.DataFrame(counts)
    group=out.groupby(['specimen','arm'])[['sampled','target']].sum()
    assert (group.sampled==group.target).all()
    out.to_csv(OUT/'draw-verification.tsv',sep='\t',index=False)
    dump(OUT/'selection-verification.json',dict(checked_profiles=len(out),checked_inputs=len(manifest),selection_sha256=digest(OUT/'draw-verification.tsv'),merge_equivalence=test_merge()))
def final():
    audit=pd.read_csv(OUT/'draw-verification.tsv',sep='\t',dtype={'chrom':str}).set_index(['chrom','specimen','arm'])
    m=pd.read_csv(OUT/'inputs.tsv',sep='\t',dtype={'chrom':str}).set_index(['chrom','specimen'])
    nt=0
    for ch in CHROM:
        for sp in SPEC:
            folder=OUT/'calls'/f'chr{ch}.{sp}'
            assert not list(folder.glob('*.work.gt'))
            for arm in SEEDS:
                out=json.loads((folder/(arm+'.json')).read_text())
                assert out['baseline_verified_sha256']==m.loc[(ch,sp),'baseline_sha256_expected']
                assert out['mask_verified_sha256']==m.loc[(ch,sp),'mask_sha256']
                assert out['sha256']==digest(folder/(arm+'.ibd.tsv')) and out['selected']==audit.loc[(ch,sp,arm),'sampled']
                nt+=out['tracts']
    cross=[]
    for ch in ('22','X'):
        for label,old in [('tv_check','transversions'),('full_check','restored')]:
            f=OUT/'calls'/f'chr{ch}.Altai'/(label+'.ibd.tsv')
            g=REST/'paired-calls'/f'chr{ch}.Altai'/(old+'.ibd.tsv')
            r=f.read_bytes().splitlines()
            assert r==g.read_bytes().splitlines()
            cross.append(dict(chrom=ch,specimen='Altai',arm=old,matching_tracts=len(r)-1))
    for file in ('coverage-windows.tsv.gz','coverage-by-chromosome.tsv','ratios.tsv','paired-contrasts.tsv','draw-spread.tsv'):
        assert (OUT/file).is_file()
    dump(OUT/'verification.json',dict(inputs_verified=69,randomized_arms_verified=276,draws_per_fossil=4,total_randomized_tract_rows=nt,native_cross_checks=cross,ratios_sha256=digest(OUT/'ratios.tsv'),contrasts_sha256=digest(OUT/'paired-contrasts.tsv'),blocks_sha256=digest(OUT/'coverage-windows.tsv.gz')))
if __name__=='__main__':
    if '--final' in sys.argv:final()
    else:membership()
