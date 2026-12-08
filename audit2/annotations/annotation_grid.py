"""Test the necessary union-containment bound for Platt Table 2 and Table S1.

Usage: python annotation_grid.py [--mask-zip PATH] [--manifest PATH]
Requires Python 3.10+, numpy. Input track integrity is checked against the
manifest from fetch_tracks.py. All coordinates are hg19 half-open BED bp.
"""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from fetch_tracks import CELLS, HERE


X_LENGTH = 155270560
RATIOS = {"Altai": (83, 81, 74, 59), "Vindija": (87, 98, 84, 56),
          "Chagyrskaya": (81, 96, 83, 53)}
PUBLISHED_X = {"Altai": 141150424, "Vindija": 141151123, "Chagyrskaya": 141146184}


def merge(rows):
    a = np.asarray(rows, dtype=np.int64).reshape(-1, 2)
    if not len(a):
        return a
    assert np.all(a[:, 0] >= 0) and np.all(a[:, 1] <= X_LENGTH)
    assert np.all(a[:, 0] < a[:, 1])
    a = a[np.argsort(a[:, 0], kind="stable")]
    hi = np.maximum.accumulate(a[:, 1])
    new = a[1:, 0] > hi[:-1]
    return np.column_stack((a[np.r_[True, new], 0], hi[np.r_[new, True]]))


def read_tracks(manifest):
    with manifest.open(encoding="utf8") as f:
        paths = {}
        for r in csv.DictReader(f, delimiter="\t"):
            path = (manifest.parent / r["path"]).resolve()
            assert hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], str(path)
            paths[path.name] = path

    def rows(path, col):
        with gzip.open(path, "rb") as f:
            for line in f:
                if b"chrX\t" not in line:
                    continue
                r = line.rstrip().split(b"\t")
                if r[col] == b"chrX":
                    yield r

    exons, tfbs, enh = {}, {}, {}
    for table, label in (("wgEncodeGencodeCompV19","GENCODE_v19"), ("refGene","RefSeq_refGene")):
        cds, transcribed = [], []
        for r in rows(paths[table + ".txt.gz"], 2):
            start, end = map(int, r[6:8])
            if start >= end:
                continue
            for a, b in zip(r[9].rstrip(b",").split(b","), r[10].rstrip(b",").split(b",")):
                a, b = int(a), int(b)
                transcribed.append((a, b))
                lo, hi = max(a, start), min(b, end)
                if lo < hi:
                    cds.append((lo, hi))
        exons[label + "_CDS"] = merge(cds)
        exons[label + "_coding_transcript_exons_including_UTRs"] = merge(transcribed)

    for table, label in (("factorbookMotifPos","Factorbook_motif_positions"),
                         ("wgEncodeRegTfbsClusteredV2","ENCODE_ChIP_clusters_v2"),
                         ("wgEncodeRegTfbsClusteredV3","ENCODE_ChIP_clusters_v3")):
        tfbs[label] = merge([(int(r[2]), int(r[3])) for r in rows(paths[table + ".txt.gz"], 1)])

    for cell in CELLS:
        slist, anylist = [], []
        for r in rows(paths["wgEncodeBroadHmm" + cell + "HMM.txt.gz"], 1):
            state = r[4].split(b"_")[0]
            if state in (b"4", b"5", b"6", b"7"):
                segment = int(r[2]), int(r[3])
                anylist.append(segment)
                if state in (b"4", b"5"):
                    slist.append(segment)
        for label, intervals in (("strong", slist), ("strong_and_weak", anylist)):
            enh[f"Broad_{cell}_{label}"] = merge(intervals)
    for label in ("strong", "strong_and_weak"):
        pooled = [enh[f"Broad_{cell}_{label}"] for cell in CELLS]
        enh[f"Broad_all_9_{label}"] = merge(np.concatenate(pooled))

    enh["VISTA_legacy_positive"] = merge([(int(r[2]), int(r[3]))
                                          for r in rows(paths["vistaEnhancers.txt.gz"], 1)
                                          if int(r[5]) == 900])
    enh["FANTOM5_permissive_phase1_and_2_full_spans"] = merge(
        [(int(r[1]), int(r[2])) for r in rows(paths["fantom.bed.gz"], 0)])
    states = {"enhancer": {b"7_Enh"}, "enhancer_and_genic_enhancer": {b"6_EnhG", b"7_Enh"}}
    by_state = {s: [] for s in states}
    rmfiles = sorted(p for k, p in paths.items() if k.endswith("_15_coreMarks_mnemonics.bed.gz"))
    assert len(rmfiles) == 127
    for path in rmfiles:
        segments = [(r[3], int(r[1]), int(r[2])) for r in rows(path, 0)]
        for name, codes in states.items():
            v = merge([(a,b) for code, a, b in segments if code in codes])
            assert len(v) > 0, str(path)
            by_state[name].append(v)
            if path.name.startswith("E116_"):
                enh[f"Roadmap_E116_GM12878_{name}"] = v
    for name, pooled in by_state.items():
        enh[f"Roadmap_all_127_{name}"] = merge(np.concatenate(pooled))
    assert all(len(a) for name in (exons, tfbs, enh) for a in name.values())
    return exons, tfbs, enh


def excluded_before(boundaries, mask):
    starts, ends = mask.T
    i = np.searchsorted(ends, boundaries, side="right")
    counts = np.r_[0, np.cumsum(ends - starts)]
    return counts[i] + np.maximum(0, boundaries - np.r_[starts, X_LENGTH][i])


def mask_intervals(path):
    with ZipFile(path) as archive:
        for s in RATIOS:
            with archive.open(f"MaskFiles/Mask_chrX_{s}.bed.gz") as raw:
                with gzip.GzipFile(fileobj=raw) as f:
                    tab = np.loadtxt(f, dtype=np.int64)
            assert tab.shape[1] == 3 and np.all(tab[:,0] == 23)
            all_bed = merge(tab[:,1:])
            long = all_bed[(all_bed[:,1] - all_bed[:,0]) >= 50000]
            assert X_LENGTH - np.sum(long[:,1] - long[:,0]) == PUBLISHED_X[s]
            yield s, "exclude_merged_ge50kb", long
            yield s, "exclude_all_BED", all_bed


def active_at_intervals(ordinates, intervals):
    # Sort membership starts/ends along the shared, partitioned X chromosome.
    ends = np.searchsorted(ordinates, intervals.ravel())
    markers = np.zeros(len(ordinates), dtype=np.int32)
    markers[ends[::2]] = 1
    markers[ends[1::2]] = -1
    active = markers.cumsum()[:-1]
    assert np.all((active == 0) | (active == 1))
    return active.astype(bool)


def rows_for_set(labels, membership, matrix, masks):
    singles = [membership[l] for l in labels]
    union = np.logical_or.reduce(singles)
    counts = np.stack([matrix[:, b].sum(axis=1) for b in [*singles, union]], axis=1)
    for (s, mode), vals in zip(masks, counts):
        c = [int(v) for v in vals]
        u = c[-1]
        ratios = RATIOS[s]
        lower = [(2 * r - 1) * n for r, n in zip(ratios[:3], c[:3])]
        upper = (2 * ratios[3] + 1) * u
        yield [s, mode, *labels, *c, *(n / u for n in c[:3]),
               max(r*n for r,n in zip(ratios[:3], c[:3])) / (100*u),
               max(lower) / (200*u), ("exon", "TFBS", "enhancer")[np.argmax(lower)],
               ratios[3] / 100, (ratios[3] + 0.5) / 100,
               int(max(lower) > upper)]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, default=HERE / "track-sources.tsv")
    ap.add_argument("--mask-zip", type=Path, default=HERE.parent.parent / "MaskFiles_Plattetal.zip")
    a = ap.parse_args()
    exons, tfbs, enh = read_tracks(a.manifest)
    tracks = {**exons, **tfbs, **enh}
    coordinates = np.unique(np.concatenate([[0, X_LENGTH], *(b.ravel() for b in tracks.values())]))
    membership = {l: active_at_intervals(coordinates, iv) for l,iv in tracks.items()}
    masks, weights = {}, {}
    for s, mode, intervals in mask_intervals(a.mask_zip):
        masks[(s, mode)] = intervals
        w = np.diff(coordinates - excluded_before(coordinates, intervals))
        assert w.min() >= 0 and w.sum() == X_LENGTH - np.diff(intervals).sum()
        weights[(s,mode)] = w
    header = ["specimen","mask","exon","tfbs","enhancer","exon_bp","tfbs_bp","enhancer_bp",
              "union_bp","exon_share","tfbs_share","enhancer_share","point_floor","favorable_floor",
              "limiting_component","reported_combined","rounding_ceiling","violates_floor"]
    matrix = np.array(list(weights.values()))
    with (HERE / "annotation-grid.tsv").open("w", encoding="utf8", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(header)
        for e in exons:
            for t in tfbs:
                for h in enh:
                    w.writerows(rows_for_set((e,t,h), membership, matrix, masks))
    # Independent interval-union and intersection verification for one case per
    # source family and all masks, using half-open overlap with excluded intervals.
    sample = ["Broad_all_9_strong_and_weak", "FANTOM5_permissive_phase1_and_2_full_spans",
              "VISTA_legacy_positive", "Roadmap_all_127_enhancer"]
    with (HERE / "annotation-grid.tsv").open(encoding="utf8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["enhancer"] not in sample:
                continue
            iv = merge(np.concatenate([tracks[row[k]] for k in ("exon","tfbs","enhancer")]))
            m = masks[row["specimen"],row["mask"]]
            left, right = iv.T
            remaining = (right - left).sum() - np.sum(excluded_before(right, m) - excluded_before(left, m))
            assert int(row["union_bp"]) == remaining
    print(f"{len(exons)} exon x {len(tfbs)} TFBS x {len(enh)} enhancer definitions x {len(weights)} backgrounds")
    print("Verified union bp against separately merged intervals for every exon, TFBS and mask across four enhancer definitions.")


if __name__ == "__main__":
    main()
