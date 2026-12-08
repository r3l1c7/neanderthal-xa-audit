"""Re-aggregate existing NYGC calls within the proposed YRI, ESN and MSL subset."""
import argparse
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESTORE = ROOT / "tiebreaker" / "restoration"
HERE = Path(__file__).resolve().parent
WINDOWS = HERE / "subpanel-windows.tsv.gz"
sys.path.insert(0, str(RESTORE))
from summarize import bootstrap


def shared_per_window(tracts, starts, ends):
    # Merge calls separately by woman before counting distinct women at each position.
    begin, finish = [], []
    for _, group in tracts.groupby("ID"):
        g = group.sort_values("start")
        left = g.start.to_numpy() - 1
        right = np.maximum.accumulate(g.end.to_numpy() - 1)
        split = left[1:] > right[:-1]
        begin.extend(left[np.r_[True, split]])
        finish.extend(right[np.r_[split, True]])
    if not begin:
        return np.zeros(len(starts), dtype=int)
    coordinates = np.unique(np.r_[begin, finish])
    support = (np.searchsorted(np.sort(begin), coordinates, side="right") -
               np.searchsorted(np.sort(finish), coordinates, side="right"))
    lo = coordinates[:-1][support[:-1] >= 2]
    hi = coordinates[1:][support[:-1] >= 2]
    return np.array([np.maximum(0, np.minimum(b, hi) - np.maximum(a, lo)).sum()
                     for a, b in zip(starts, ends)], dtype=np.int64)


def measure_windows(audit_root):
    gen = audit_root / "genomes"
    restoration = audit_root / "tiebreaker" / "restoration"
    ids = (gen / "nygc-pilot/sample-list.txt").read_text().splitlines()
    assert ids == json.loads((audit_root / "tiebreaker/modern/source/cohort.json").read_text())["sample_order"]
    panel = pd.read_csv(gen / "phase3_panel.tsv", sep="\t").set_index("sample").loc[ids]
    assert len(set(ids)) == 73 and panel.gender.eq("female").all()
    selected = panel["pop"].isin(["ESN", "YRI", "MSL"])
    wanted = {f"W{i:02d}" for i, keep in enumerate(selected, 1) if keep}
    assert panel[selected]["pop"].value_counts().to_dict() == {"ESN": 15, "MSL": 14, "YRI": 14}
    print("Subset counts", panel[selected]["pop"].value_counts().to_dict(), flush=True)
    all_women = {f"W{i:02d}" for i in range(1, 74)}
    archived = pd.read_csv(restoration / "coverage-windows.tsv.gz", sep="\t", dtype={"chrom": str})
    archived = archived[archived.arm.isin(["original", "restored"])].copy()
    archived["subset_bp"] = -1
    with zipfile.ZipFile(audit_root.parent / "plink.GRCh37.map.zip") as maps:
        for ch, chromosome in archived.groupby("chrom"):
            with maps.open(f"plink.chr{ch}.GRCh37.map") as stream:
                bp, cm = np.loadtxt(stream, usecols=(3, 2), unpack=True)
            for (specimen, arm), block in chromosome.groupby(["specimen", "arm"]):
                base = f"chr{ch}.{specimen}"
                path = (gen / "nygc-genome" / (base + ".ibd.tsv") if arm == "original" else
                        restoration / "paired-calls" / base / "restored.ibd.tsv")
                calls = pd.read_csv(path, sep="\t")
                assert set(calls.ID) <= all_women and calls.slod.ge(4).all()
                assert calls.chrom.eq(23 if ch == "X" else int(ch)).all()
                scale = 2/3 if ch == "X" else 1
                genetic = (scale * (np.interp(calls.end, bp, cm) - np.interp(calls.start, bp, cm)) >= 0.05)
                genetic &= calls.start.ge(bp[0]) & calls.end.le(bp[-1])
                for method, keep in (("genetic", genetic), ("physical", calls.end - calls.start >= 50_000)):
                    windows = block[block.method == method].sort_values("start")
                    passing = calls[keep]
                    bounds = (windows.start.to_numpy(), windows.end.to_numpy())
                    assert np.array_equal(shared_per_window(passing, *bounds), windows.shared_bp)
                    archived.loc[windows.index, "subset_bp"] = shared_per_window(
                        passing[passing.ID.isin(wanted)], *bounds)
    assert (archived.subset_bp >= 0).all() and (archived.subset_bp <= archived.shared_bp).all()
    return archived


def verify(archived):
    full = pd.read_csv(RESTORE / "coverage-windows.tsv.gz", sep="\t", dtype={"chrom": str})
    full = full[full.arm.isin(["original", "restored"])]
    pd.testing.assert_frame_equal(full.reset_index(drop=True),
                                  archived[full.columns].reset_index(drop=True))
    assert archived.subset_bp.between(0, archived.shared_bp).all()
    result = []
    for (specimen, cutoff), g in archived.groupby(["specimen", "method"]):
        measures = []
        for region in (g[g.chrom == "X"], g[g.chrom != "X"]):
            tab = region.pivot(index=["chrom", "start"], columns="arm", values="subset_bp")
            den = region.pivot(index=["chrom", "start"], columns="arm", values="accessible_bp")
            assert den.original.equals(den.restored)
            measures.append((tab[["original", "restored"]].to_numpy(), den.original.to_numpy()))
        (x, dx), (a, da) = measures
        points, draws = bootstrap(x, a, dx, da)
        assert np.isfinite(draws).all()
        change = draws[:, 1] - draws[:, 0]
        result.append([specimen, cutoff, 43, *points, points[1]-points[0],
                       *np.quantile(change, [.025, .975]), *np.quantile(draws[:, 1], [.025, .975])])
    out = pd.DataFrame(result, columns=["specimen", "cutoff", "women", "original", "restored", "change",
                                        "change_lo", "change_hi", "restored_lo", "restored_hi"])
    saved = pd.read_csv(HERE / "subpanel-ratios.tsv", sep="\t")
    pd.testing.assert_frame_equal(out, saved, rtol=1e-12, atol=1e-12)
    keyed = out.set_index(["specimen", "cutoff"])
    cols = ["original", "restored", "restored_lo", "restored_hi", "change", "change_lo", "change_hi"]
    note = (HERE / "cohort-and-figure-response.md").read_text(encoding="utf-8")
    report = (ROOT.parent / "README.md").read_text(encoding="utf-8")
    printed_table = next(section for section in note.split("\n\n")
                         if section.startswith("| Cutoff | Fossil | Original X:A |"))
    assert printed_table in report
    checked = []
    for line in note.splitlines():
        if line.startswith(("| Effective 0.05 cM |", "| 50 kb |")):
            label, specimen, *estimates = [x.strip() for x in line.strip("|").split("|")]
            key = (specimen, "physical" if label == "50 kb" else "genetic")
            values = re.findall(r"-?\d+\.\d+", " ".join(estimates).replace("\N{MINUS SIGN}", "-"))
            assert values == [f"{keyed.loc[key, c]:.3f}" for c in cols], key
            checked.append(key)
    assert sorted(checked) == sorted(keyed.index) and len(checked) == 6
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-calls", type=Path, metavar="AUDIT2",
                        help="rebuild the public window counts from the full local research inputs")
    args = parser.parse_args()
    if args.from_calls:
        measured = measure_windows(args.from_calls.resolve())
        verify(measured)
        measured.to_csv(WINDOWS, sep="\t", index=False, lineterminator="\n",
                        compression={"method": "gzip", "mtime": 0})
    else:
        verify(pd.read_csv(WINDOWS, sep="\t", dtype={"chrom": str}))
