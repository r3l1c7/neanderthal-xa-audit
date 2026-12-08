"""Run the archived IBDmix executable once per site set, sharing immutable inputs."""
from collections import defaultdict
import csv
from pathlib import Path
import subprocess
import numpy as np


def prepare_sites(chrom, pos, modern, fossil):
    n = modern.shape[1]
    header = ['chrom', 'pos', 'ref', 'alt', 'archaic'] + [f'sim{i}' for i in range(n)]
    header = ('\t'.join(header) + '\n').encode()
    dosages = np.column_stack((fossil, modern))
    values = np.empty((len(pos), 2*dosages.shape[1]), dtype=np.uint8)
    values[:, ::2] = dosages+48
    values[:, 1::2] = 9
    values[:, -1] = 10
    prefix = [(f'{chrom}\t{p+1}\tA\tC\t').encode() for p in pos]
    lines = [p+row.tobytes() for p, row in zip(prefix, values)]
    return header, lines


def write_mask(mask_path, chrom, masks):
    with mask_path.open('w') as f:
        np.savetxt(f, np.column_stack((np.full(len(masks), int(chrom)), masks)), fmt='%d', delimiter='\t')


def run_arm(binary, work, mask_path, header, lines, keep, core, union):
    path = work / 'genotypes'
    with path.open('wb') as out:
        out.write(header)
        out.writelines(lines[i] for i in np.flatnonzero(keep))
    output = subprocess.run([str(binary), '-g', str(path), '-r', str(mask_path), '-d', '4'],
                            capture_output=True, text=True, check=True).stdout
    spans = defaultdict(list)
    count = 0
    for row in csv.DictReader(output.splitlines(), delimiter='\t'):
        a, b = int(row['start'])-1, int(row['end'])-1
        if not 0 <= a < b <= core.stop + core.start:
            raise ValueError((a,b,core))
        if b-a < 50000:
            continue
        count += 1
        a, b = max(a, core.start)-core.start, min(b, core.stop)-core.start
        if a < b:
            spans[row['ID']].append((a,b))
    # Reconstruct exact simultaneous support from distinct targets after
    # clipping to the core. Only transition coordinates need processing.
    changes = defaultdict(int)
    for intervals in spans.values():
        merged = []
        for a,b in sorted(intervals):
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(b, merged[-1][1]))
            else:
                merged.append((a,b))
        for a,b in merged:
            changes[a] += 1
            changes[b] -= 1
    support = called = true_calls = last = 0
    for point, delta in sorted(changes.items()):
        if support >= 2:
            called += point-last
            true_calls += int(union[last:point].sum())
        support += delta
        last = point
    assert support == 0
    return count, called, true_calls
