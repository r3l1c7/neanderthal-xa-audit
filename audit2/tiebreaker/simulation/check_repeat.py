"""Verify independent reruns and record the inputs behind the known-truth data."""
import csv
import hashlib
import json
from pathlib import Path
import tempfile

import run_sim as sim
from expanded_sets import expanded_score, jobs, verify_alternate_runner


def main():
    sim.read_archive()
    verify_alternate_runner()
    repeat=[]
    tasks=list(jobs())
    for idx in (23,44,134,1105,1122,1151):
        b,rep,sc=tasks[idx]
        with tempfile.TemporaryDirectory() as d:
            dest=Path(d)
            for group in ('blocks','catalog1008-blocks'):
                (dest/group).mkdir()
            name=expanded_score(tasks[idx],dest=dest)
            for group in ('blocks','catalog1008-blocks'):
                rebuilt=(dest/group/name).read_bytes()
                original=(sim.OUT/group/name).read_bytes()
                assert rebuilt==original,(name,group)
                repeat.append(dict(window=b['chrom']+'_'+b['start0'],rep=rep,scenario=sc,table=group,
                                   sha256=hashlib.sha256(original).hexdigest()))
    with (sim.OUT/'repeat-check.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=repeat[0],delimiter='\t')
        w.writeheader()
        w.writerows(repeat)
    paths=list((sim.BASE/'neutral/inputs').glob('*.npz'))
    assert len(paths)==96
    paths.extend((sim.BASE/'followup/neutral_beagle.py',sim.BASE/'neutral/simulate_wgs.py',sim.ARCHIVE,sim.BINARY,
                  sim.BASE/'genomes/build/src/gt_lods',sim.BASE/'neutral/blocks.tsv'))
    paths.extend(sorted(sim.OUT.glob('*.py')))
    paths.append(sim.OUT/'reproduce.sh')
    with (sim.OUT/'input-code-sha256.tsv').open('w') as f:
        f.write('sha256\tpath_relative_to_audit2\n')
        for path in sorted(paths):
            f.write(f'{hashlib.sha256(path.read_bytes()).hexdigest()}\t{path.relative_to(sim.BASE)}\n')
    print(f'{len(repeat)} regenerated result files matched exactly. {len(paths)} input/code hashes saved.')


if __name__=='__main__':
    main()
