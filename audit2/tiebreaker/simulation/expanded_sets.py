"""Apply the independent 1,008-person discovery panel to the same gene trees."""
import csv
import os
import tempfile
from pathlib import Path
import numpy as np

import run_sim as s
from official_arms import prepare_sites, write_mask, run_arm

WIDE = s.OUT / 'catalog1008-blocks'


def expanded_score(task, require_existing=False, dest=None):
    b, rep, scenario = task
    chrom = b['chrom']
    seed = int(b['seed']) + 7919*rep
    key = f"{chrom}_{b['start0']}"
    pulse = s.MODELS[scenario] if chrom == 'X' else .03
    dst = s.OUT if dest is None else dest
    path = dst / 'blocks' / s.block_path(*task).name
    wide_path = dst / 'catalog1008-blocks' / path.name
    need_base = not path.exists()
    need_wide = not wide_path.exists()
    if require_existing:
        assert not need_base
    if not (need_base or need_wide):
        return path.name
    with np.load(s.BASE / 'neutral' / 'inputs' / (key + '.npz')) as inputs, tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        knots, rates = inputs['map_knots'], inputs['rates']
        length = int(knots[-1])
        ts, mts, dem = s.genealogy(chrom, knots, rates, seed, pulse)
        events = [e for e in dem.events if isinstance(e, s.msprime.demography.MassMigration)]
        assert len(events) == 1 and events[0].proportion == pulse and events[0].time == s.old.PULSE
        truth = s.old.introgressed(ts, dem, length)
        n, r = s.N, s.R
        assert len(mts.samples()) == 2*(n+r+750)+12
        assert np.all(mts.tables.sites.ancestral_state == ord('0'))
        pos = mts.sites_position.astype(int)
        h = mts.genotype_matrix().astype(np.int8)
        modern = h[:, :2*n].reshape(-1,n,2).sum(axis=2, dtype=np.int8)
        modern_ac = modern.sum(axis=1)
        ref_ac = h[:, 2*n:2*(n+r)].sum(axis=1)
        wide_ac = ref_ac + h[:, 2*(n+r):-12].sum(axis=1)
        ref = (ref_ac > 0) & (ref_ac < 2*r)
        wide = (wide_ac > 0) & (wide_ac < 2*(r+750))
        assert not (ref & ~wide).any()
        anc = h[:, -12:]
        site_indices = np.arange(len(pos))
        bp = np.arange(length)
        core = slice(100000, length-100000)
        rows, wide_rows = [], []
        native_chrom = '23' if chrom=='X' else chrom
        for sp,ped,father,mother in s.old.pedigree(chrom,knots,rates,length,np.random.default_rng(seed+3)):
            fos = anc[site_indices,father[pos]] + anc[site_indices,mother[pos]]
            f, m = truth[father,bp][core], truth[mother,bp][core]
            union = f | m
            ac = modern_ac+fos
            full = (ac>0) & (ac<2*(n+1))
            private_hom = (ref_ac==0) & (modern_ac==0) & (fos==2)
            private_het = (ref_ac==0) & (modern_ac==0) & (fos==1)
            opposite = (ref_ac==2*r) & (modern_ac==2*n)
            rowbase = dict(simulation=scenario, chrom=chrom, group=b['group'], start0=b['start0'],
                           seed=seed, rep=rep, pulse=pulse, specimen=sp, pedigree=ped,
                           core_bp=len(union), true_union_bp=int(union.sum()),
                           true_haploid_equiv_bp=(int(f.sum()) + int(m.sum())) / 2,
                           pedigree_IBD_bp=int((father[core] == mother[core]).sum()),
                           reference_sites=int(ref.sum()), full_only=int((full & ~ref).sum()),
                           reference_only=int((ref & ~full).sum()),
                           fossil_private_hom=int(private_hom.sum()), fossil_private_het=int(private_het.sum()),
                           modern_fixed_derived_fossil_00=int((opposite & (fos==0)).sum()),
                           modern_fixed_derived_fossil_01=int((opposite & (fos==1)).sum()))
            groups = []
            if need_base:
                groups.append((s.group_arms(full,ref,private_hom,private_het), rows, rowbase))
            if need_wide:
                wide_hom = (wide_ac==0) & (modern_ac==0) & (fos==2)
                wide_het = (wide_ac==0) & (modern_ac==0) & (fos==1)
                widebase = dict(**rowbase, catalog1008_sites=int(wide.sum()),
                                catalog1008_private_hom=int(wide_hom.sum()),
                                catalog1008_private_het=int(wide_het.sum()),
                                full_only_vs_catalog1008=int((full & ~wide).sum()),
                                catalog1008_only_vs_full=int((wide & ~full).sum()))
                groups.append(({'catalog1008':wide, 'full_intersect_catalog1008':full & wide,
                                'catalog1008_add_hom':wide | wide_hom}, wide_rows, widebase))
            header, lines = prepare_sites(native_chrom,pos,modern,fos)
            mask_path = work / (sp+'.bed')
            if not mask_path.exists():
                masks = inputs[sp]
                # Exact BED intervals that contain no simulated variant have
                # no effect on any arm. Reuse one file for every arm and pedigree.
                assert np.all(masks[1:,0] >= masks[:-1,1])
                endpoints = np.searchsorted(pos,masks)
                write_mask(mask_path,native_chrom,masks[endpoints[:,1] > endpoints[:,0]])
            for arms, results, metadata in groups:
                for arm,keep in arms.items():
                    count, called, tp = run_arm(s.BINARY,work,mask_path,header,lines,keep,core,union)
                    row = dict(**metadata, arm=arm, scored_sites=int(keep.sum()), called_bp=called,
                               true_positive_bp=tp, false_positive_bp=called-tp, passing_tracts=count)
                    if scenario=='equal' and arm in ('full','ref_poly'):
                        s.validate_archived(row)
                    results.append(row)
    for output, records in ((path,rows),(wide_path,wide_rows)):
        if not records:
            continue
        tmp_path = output.with_suffix('.tmp')
        with tmp_path.open('w',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=records[0],delimiter='\t')
            writer.writeheader()
            writer.writerows(records)
        tmp_path.replace(output)
    return path.name


def jobs():
    with (s.BASE / 'neutral/blocks.tsv').open() as f:
        blocks = list(csv.DictReader(f,delimiter='\t'))
    groups = {g:[b for b in blocks if b['group']==g] for g in ('A','X')}
    for rep in range(8):
        for a,x in zip(groups['A'],groups['X'],strict=True):
            yield a,rep,'equal'
            yield x,rep,'equal'
            yield x,rep,'depleted'


def verify_alternate_runner():
    tasks = list(jobs())[:3]
    with tempfile.TemporaryDirectory() as d:
        dest = Path(d)
        (dest/'blocks').mkdir()
        (dest/'catalog1008-blocks').mkdir()
        legacy_dir = dest / 'legacy'
        legacy_dir.mkdir()
        prior = s.RAW
        try:
            s.RAW = legacy_dir
            for t in tasks:
                name = expanded_score(t,dest=dest)
                s.score_one(t)
                assert (dest/'blocks'/name).read_bytes() == (legacy_dir/name).read_bytes(), name
                assert (legacy_dir/name).read_bytes() == (prior/name).read_bytes(), name
        finally:
            s.RAW = prior
    print('Original and buffered runners agree byte-for-byte for three blocks, nine arms, four pedigrees.')


def main():
    import argparse
    import time
    from concurrent.futures import ProcessPoolExecutor
    p=argparse.ArgumentParser()
    p.add_argument('--verify-only',action='store_true')
    a=p.parse_args()
    assert os.getpriority(os.PRIO_PROCESS,0)>=15 and len(os.sched_getaffinity(0))<=2
    s.read_archive()
    if a.verify_only:
        verify_alternate_runner()
        return
    s.RAW.mkdir(exist_ok=True)
    WIDE.mkdir(exist_ok=True)
    todo=[t for t in jobs() if not (s.block_path(*t).exists() and (WIDE/s.block_path(*t).name).exists())]
    print('Total unique jobs',len(list(jobs())),'remaining',len(todo),'nice',os.getpriority(os.PRIO_PROCESS,0),
          'affinity',os.sched_getaffinity(0),flush=True)
    start=time.monotonic()
    with ProcessPoolExecutor(2) as pool:
        for i,name in enumerate(pool.map(expanded_score,todo),1):
            if i<=3 or i%48==0 or i==len(todo):
                print(i,name,round(time.monotonic()-start,2),flush=True)


if __name__=='__main__':
    main()
