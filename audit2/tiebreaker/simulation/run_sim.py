"""Paired site-only interventions on the archived 823-target simulation design."""
import argparse
import csv
import io
import os
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import msprime
import numpy as np

OUT = Path(__file__).resolve().parent
BASE = OUT.parents[1]
sys.path.insert(0, str(BASE / 'followup'))
import neutral_beagle as old

BINARY = BASE / 'genomes/build/src/ibdmix'
ARCHIVE = BASE / 'followup/omni-joint823-8/block-results.tar.gz'
N, R = old.N, old.R
RAW = OUT / 'blocks'
MODELS = {'equal': .03, 'depleted': .015}
KEYS = ['core_bp', 'called_bp', 'true_union_bp', 'true_haploid_equiv_bp',
        'true_positive_bp', 'false_positive_bp', 'pedigree_IBD_bp', 'passing_tracts',
        'scored_sites', 'reference_sites', 'seed']
ARCHIVED = {}


def genealogy(ch, knots, rates, seed, pulse):
    if pulse == .03:
        return old.genotype_model(ch, knots, rates, seed, 1, 750)
    assert ch == 'X' and pulse == .015
    # Scope the one changed demography parameter to this invocation. Everything
    # else (including sample order and mutation seeding) uses archived source.
    return depleted_model()(ch, knots, rates, seed, 1, 750)


from functools import lru_cache


@lru_cache(maxsize=1)
def depleted_model():
    import inspect
    source = inspect.getsource(old.genotype_model)
    before = 'proportion=.03)'
    assert source.count(before) == 1
    namespace = dict(vars(old))
    exec(compile(source.replace(before, 'proportion=.015)'), 'depleted_x_model', 'exec'), namespace)
    return namespace['genotype_model']


def read_archive():
    with tarfile.open(ARCHIVE, 'r:gz') as tar:
        for member in tar.getmembers():
            if not member.name.endswith('.tsv'):
                continue
            with tar.extractfile(member) as f:
                for row in csv.DictReader(io.TextIOWrapper(f), delimiter='\t'):
                    if row['arm'] in ('full_WGS', 'matched_WGS'):
                        key = (row['seed'], row['chrom'], row['start0'], row['specimen'],
                               row['pedigree'], row['arm'])
                        assert key not in ARCHIVED
                        ARCHIVED[key] = row
    assert len(ARCHIVED) == 768 * 4 * 2


def validate_archived(row):
    arm = {'full': 'full_WGS', 'ref_poly': 'matched_WGS'}[row['arm']]
    key = (str(row['seed']), row['chrom'], row['start0'], row['specimen'], row['pedigree'], arm)
    original = ARCHIVED[key]
    for field in KEYS:
        assert float(original[field]) == float(row[field]), (key, field, original[field], row[field])
    # The Beagle emission consists of reference input rows, without duplicates.
    assert int(original['reference_sites']) == int(ARCHIVED[(*key[:-1], 'matched_WGS')]['scored_sites'])


def group_arms(full, ref, private_hom, private_het):
    private = private_hom | private_het
    return {'full': full, 'ref_poly': ref, 'full_intersect_ref': full & ref,
            'full_drop_hom': full & ~private_hom, 'full_drop_het': full & ~private_het,
            'ref_add_hom': ref | private_hom, 'ref_add_het': ref | private_het,
            'full_drop_both': full & ~private, 'ref_add_both': ref | private}


def score_one(task):
    b, rep, scenario = task
    chrom = b['chrom']
    seed = int(b['seed']) + 7919 * rep
    path = block_path(b, rep, scenario)
    key = f"{chrom}_{b['start0']}"
    pulse = MODELS[scenario] if chrom == 'X' else .03
    with np.load(BASE / 'neutral' / 'inputs' / (key + '.npz')) as inputs:
        knots, rates = inputs['map_knots'], inputs['rates']
        length = int(knots[-1])
        ts, mts, dem = genealogy(chrom, knots, rates, seed, pulse)
        events = [e for e in dem.events if isinstance(e, msprime.demography.MassMigration)]
        assert len(events) == 1 and events[0].proportion == pulse and events[0].time == old.PULSE
        truth = old.introgressed(ts, dem, length)
        samples = mts.samples()
        assert len(samples) == 2 * (N + R + 750) + 12
        ids = np.concatenate((samples[:2 * (N + R)], samples[-12:]))
        h = mts.genotype_matrix(samples=ids).astype(np.int8)
        assert np.all(mts.tables.sites.ancestral_state == ord('0'))
        pos = mts.sites_position.astype(int)
        modern = h[:, :2*N].reshape(-1, N, 2).sum(axis=2, dtype=np.int8)
        modern_ac = modern.sum(axis=1)
        ref_ac = h[:, 2*N:2*(N+R)].sum(axis=1)
        ref = (ref_ac > 0) & (ref_ac < 2*R)
        anc = h[:, -12:]
        site_indices = np.arange(len(pos))
        bp = np.arange(length)
        core = slice(100000, length-100000)
        rows = []
        for sp, ped, father, mother in old.pedigree(chrom, knots, rates, length, np.random.default_rng(seed+3)):
            fos = anc[site_indices, father[pos]] + anc[site_indices, mother[pos]]
            f = truth[father, bp][core]
            m = truth[mother, bp][core]
            union = f | m
            ac = modern_ac+fos
            full = (ac > 0) & (ac < 2*(N+1))
            private_hom = (ref_ac == 0) & (modern_ac == 0) & (fos == 2)
            private_het = (ref_ac == 0) & (modern_ac == 0) & (fos == 1)
            opposite = (ref_ac == 2*R) & (modern_ac == 2*N)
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
            for arm, keep in group_arms(full, ref, private_hom, private_het).items():
                sites = np.flatnonzero(keep)
                count, support = old.caller(BINARY, key, '23' if chrom == 'X' else chrom,
                                            pos[sites], modern[sites], fos[sites, None], 0, inputs[sp], length)
                det = support[core] >= 2
                called = int(det.sum())
                tp = int((union & det).sum())
                row = dict(**rowbase, arm=arm, scored_sites=len(sites), called_bp=called,
                           true_positive_bp=tp, false_positive_bp=called-tp, passing_tracts=count)
                if scenario == 'equal' and arm in ('full', 'ref_poly'):
                    validate_archived(row)
                rows.append(row)
    tmp = path.with_suffix('.tmp')
    with tmp.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)
    return path.name


def block_path(b, rep, scenario):
    return RAW / f"{b['chrom']}_{b['start0']}_{rep}_{scenario}.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--limit', type=int)
    ap.add_argument('--workers', type=int, choices=(1,2), default=2)
    a = ap.parse_args()
    assert os.getpriority(os.PRIO_PROCESS, 0) >= 15 and len(os.sched_getaffinity(0)) <= 2
    read_archive()
    RAW.mkdir(exist_ok=True)
    with (BASE / 'neutral/blocks.tsv').open() as f:
        blocks = list(csv.DictReader(f, delimiter='\t'))
    groups = {g: [b for b in blocks if b['group'] == g] for g in ('A','X')}
    jobs = [(b, rep, scenario) for rep in range(8) for a_block, x_block in zip(groups['A'], groups['X'], strict=True)
            for b, scenario in ((a_block,'equal'),(x_block,'equal'),(x_block,'depleted'))]
    assert len(jobs)==1152
    jobs = [x for x in jobs if not block_path(*x).exists()]
    if a.limit:
        jobs = jobs[:a.limit]
    start = time.monotonic()
    print('jobs',len(jobs),'affinity',os.sched_getaffinity(0),'nice',os.getpriority(os.PRIO_PROCESS,0),flush=True)
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for i, name in enumerate(pool.map(score_one, jobs), 1):
            if i <= 4 or i % 24 == 0 or i == len(jobs):
                print(i, name, round(time.monotonic()-start,2),flush=True)


if __name__ == '__main__':
    main()
