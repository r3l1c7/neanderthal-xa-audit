"""Seeded draws from the archived all-restorable pool; coordinates use 0-based 10 Mb bins."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent
REST = OUT.parent / 'restoration'
ROOT = OUT.parent.parent
GEN = ROOT / 'genomes'
SCORED = GEN / 'nygc-genome'
EXE = GEN / 'native-build' / 'ibdmix.exe'
CHROM = [str(k) for k in range(1, 23)] + ['X']
SPEC = ('Altai', 'Chagyrskaya', 'Vindija')
SEEDS = dict(local1=2026120701,local2=2026120702,local3=2026120703,global1=2026120704)
PARAMS = ['-d','4','-m','1','-a','0.01','-e','0.0025','-c','2']
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(4*1024**2),b''):
            h.update(chunk)
    return h.hexdigest()
def write_tsv(file, rows):
    with file.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t')
        w.writeheader();w.writerows(rows)
def dump(path,obj):
    part=path.with_name(path.name+'.part')
    part.write_text(json.dumps(obj,indent=2)+'\n')
    part.replace(path)
def prepare():
    assert not (OUT/'manifest.json').exists()
    manifest=[]; strata=[]; tally=[]
    for si,sp in enumerate(SPEC):
        pools=[]
        for ch in CHROM:
            stem=f'chr{ch}.{sp}'
            src=REST/'paired-calls'/stem
            pool=src/'added-sites.npz'
            with np.load(pool) as x:
                pos=x['pos19']
                dosage=x['dosage']
                tv=x['transversion'].astype(bool)
            assert np.all(np.diff(pos)>0) and np.isin(dosage,[1,2]).all()
            meta=json.loads((src/'complete.json').read_text())
            assert meta['restored_rows']==len(pos) and meta['transversion_rows']==tv.sum()
            assert meta['transversion_homozygous_added']==(tv&(dosage==2)).sum()
            mask=GEN/'genome-calls'/(stem+'.mask.bed')
            manifest.append(dict(chrom=ch,specimen=sp,baseline_rows=meta['original_rows'],baseline_sha256_expected=meta['original_sha256'],pool_sha256=digest(pool),mask_sha256=digest(mask),pool_rows=len(pos),tv_rows=int(tv.sum()),tv_calls_sha256=meta['arms']['transversions']['calls_sha256'],full_calls_sha256=meta['arms']['restored']['calls_sha256']))
            pools.append((pos,dosage,tv))
        total_pool=sum(len(p) for p,_,_ in pools)
        total_tv=sum(int(tv.sum()) for _,_,tv in pools)
        # Whole-genome control samples a single concatenated list per fossil.
        global_ix=np.random.default_rng(np.random.SeedSequence([SEEDS['global1'],si])).choice(total_pool,total_tv,replace=False)
        global_picked=np.zeros(total_pool,dtype=bool)
        global_picked[global_ix]=True
        off=0
        for ci,(ch,(pos,dosage,tv)) in enumerate(zip(CHROM,pools),start=1):
            bins=(pos-1)//10_000_000
            key=2*bins+dosage-1
            picks={}
            for arm,seed in SEEDS.items():
                if arm=='global1':
                    picks[arm]=global_picked[off:off+len(pos)].copy()
                    continue
                choose=np.zeros(len(pos),dtype=bool)
                rng=np.random.default_rng(np.random.SeedSequence([seed,si,ci]))
                for k in np.unique(key):
                    ix=np.flatnonzero(key==k)
                    n=int(tv[ix].sum())
                    choose[rng.choice(ix,n,replace=False)]=True
                assert np.array_equal(np.bincount(key[tv],minlength=key.max()+1),np.bincount(key[choose],minlength=key.max()+1))
                picks[arm]=choose
            folder=OUT/'calls'/f'chr{ch}.{sp}'
            folder.mkdir(parents=True,exist_ok=True)
            np.savez_compressed(folder/'draws.npz',**{k:np.flatnonzero(v).astype(np.int32) for k,v in picks.items()})
            for arm,draw in picks.items():
                tally.append(dict(chrom=ch,specimen=sp,arm=arm,full=len(pos),transversion_target=int(tv.sum()),sampled=int(draw.sum()),tv_homozygous_target=int((tv&(dosage==2)).sum()),sampled_homozygous=int((draw&(dosage==2)).sum()),sampled_transversions=int((draw&tv).sum()),sampled_transitions=int((draw&~tv).sum())))
            for k in np.unique(key):
                hit=(key==k)
                strata.append(dict(chrom=ch,specimen=sp,start_hg19_zero_based=int(k//2)*10_000_000,dosage=int(k%2+1),full=int(hit.sum()),transversion_target=int((hit&tv).sum()),**{arm:int((draw&hit).sum()) for arm,draw in picks.items()}))
            off+=len(pos)
        assert off==total_pool and global_picked.sum()==total_tv
    write_tsv(OUT/'inputs.tsv',manifest)
    write_tsv(OUT/'matching-strata.tsv',strata)
    write_tsv(OUT/'matching-by-chromosome.tsv',tally)
    dump(OUT/'manifest.json',dict(seeds=SEEDS,numpy=np.__version__,generator='PCG64; NumPy Generator.choice without replacement; SeedSequence [seed, zero-based specimen index, one-based chromosome index] for local and [seed,specimen index] for global; conventional numeric chromosome order with X last.',thresholds=PARAMS,exe_sha256=digest(EXE),map_sha256=digest(ROOT.parent/'plink.GRCh37.map.zip'),prior_windows_sha256=digest(REST/'coverage-windows.tsv.gz'),prior_ratios_sha256=digest(REST/'paired-ratios.tsv'),inputs_sha256=digest(OUT/'inputs.tsv'),strata_sha256=digest(OUT/'matching-strata.tsv'),samples='W01-W73 from archived GT header',chromosomes=CHROM,specimens=SPEC))
    print('prepared',len(manifest),'inputs',len(strata),'matching strata',flush=True)
if __name__=='__main__':
    prepare()
