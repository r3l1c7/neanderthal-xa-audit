"""Verify the two main report tables against the archived window measurements."""

import csv
import gzip
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DATA = ROOT / "audit2" / "tiebreaker"
ARMS = ("restored", "transversions", "local1", "local2", "local3", "global1")
FOSSILS = ("Altai", "Chagyrskaya", "Vindija")


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def verify_digests():
    for folder, manifest, names in (
        ("density", "verification.json", {
            "ratios_sha256": "ratios.tsv",
            "contrasts_sha256": "paired-contrasts.tsv",
            "blocks_sha256": "coverage-windows.tsv.gz",
        }),
        ("simulation", "validation.json", {"rows_sha256": "all-block-results.tsv.gz"}),
    ):
        recorded = json.loads((DATA / folder / manifest).read_text())
        for field, name in names.items():
            path = DATA / folder / name
            require(hashlib.sha256(path.read_bytes()).hexdigest() == recorded[field], path)


def table_rows(report, labels):
    for line in report.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if line.startswith("|") and cells[0] in labels:
            yield cells


def verify_empirical(report):
    folder = DATA / "density"
    totals = defaultdict(int)
    for w in rows(folder / "coverage-windows.tsv.gz"):
        region = "X" if w["chrom"] == "X" else "A"
        for field in ("shared_bp", "clipped_bp", "accessible_bp"):
            totals[w["specimen"], w["method"], w["arm"], region, field] += int(w[field])

    ratios = {}
    for r in rows(folder / "ratios.tsv"):
        key = (r["specimen"], r["cutoff"], r["arm"])
        counts = []
        for region in ("X", "A"):
            numerator = totals[(*key, region, r["coverage"])]
            denominator = totals[(*key, region, "accessible_bp")]
            require(numerator == int(r[region + "_shared"]), (key, region, "numerator"))
            require(denominator == int(r[region + "_accessible"]), (key, region, "denominator"))
            counts.append(numerator / denominator)
        ratio = counts[0] / counts[1]
        require(math.isclose(ratio, float(r["XA"]), rel_tol=1e-12), key)
        key = (*key, r["coverage"])
        require(key not in ratios, key)
        ratios[key] = ratio
    require(len(ratios) == 84, "Expected 84 empirical estimates")

    cutoffs = {"0.05 cM": "genetic", "50 kb": "physical"}
    density_table = next(section for section in report.split("\n\n")
                         if section.startswith("| Cutoff | Fossil | Full restoration |"))
    printed = list(table_rows(density_table, cutoffs))
    expected = [(label, fossil) for label in cutoffs for fossil in FOSSILS]
    require([tuple(r[:2]) for r in printed] == expected, "Empirical table rows")
    for label, fossil, *cells in printed:
        values = [ratios[fossil, cutoffs[label], arm, "shared_bp"] for arm in ARMS]
        require(cells == [f"{v:.3f}" for v in values], (fossil, label))

    intervals = defaultdict(dict)
    for r in rows(folder / "paired-contrasts.tsv"):
        if r["arm"] in ARMS[2:] and r["coverage"] == "shared_bp":
            intervals[r["cutoff"], r["comparator"]][r["specimen"], r["arm"]] = (
                float(r["lo"]), float(r["hi"])
            )
    for k in (("genetic", "transversions"), ("genetic", "restored"), ("physical", "transversions")):
        require(len(intervals[k]) == 12, k)
    require(all(lo <= 0 <= hi for lo, hi in intervals["genetic", "transversions"].values()),
            "Genetic cutoff, draws versus transversions")
    require(all(lo > 0 for lo, hi in intervals["genetic", "restored"].values()),
            "Genetic cutoff, draws versus full restoration")
    for (fossil, arm), (lo, hi) in intervals["physical", "transversions"].items():
        negative = arm == "local1" and fossil in ("Altai", "Chagyrskaya")
        require(hi < 0 if negative else lo <= 0 <= hi, (fossil, arm))


def verify_simulation(report):
    totals = defaultdict(int)
    for row in rows(DATA / "simulation" / "all-block-results.tsv.gz"):
        if row["specimen"] == "Altai" and row["pedigree"] != "half_siblings":
            continue
        for field in ("core_bp", "true_union_bp", "called_bp"):
            totals[row["simulation"], row["arm"], row["group"], field] += int(row[field])

    def ratio(scenario, arm, field):
        x = (scenario, arm, "X")
        a = ("equal", arm, "A")  # The two scenarios share the same autosomes.
        return ((totals[(*x, field)] / totals[(*x, "core_bp")]) /
                (totals[(*a, field)] / totals[(*a, "core_bp")]))

    scenarios = {"1.0": "equal", "0.5": "depleted"}
    printed = list(table_rows(report, scenarios))
    require([r[0] for r in printed] == list(scenarios), "Simulation table rows")
    for label, *cells in printed:
        scenario = scenarios[label]
        values = [ratio(scenario, "full", "true_union_bp")]
        values.extend(ratio(scenario, arm, "called_bp") for arm in ("full", "ref_poly", "catalog1008"))
        require(cells == [f"{v:.3f}" for v in values], label)
    addback = f'{ratio("depleted", "ref_add_hom", "called_bp"):.3f}'
    require(addback == "0.418" and addback in report, "Private-homozygote restoration")


if __name__ == "__main__":
    report = (ROOT / "README.md").read_text(encoding="utf-8")
    verify_digests()
    verify_empirical(report)
    verify_simulation(report)
    print("Verified four SHA-256 digests, 84 empirical ratios, 36 density-table cells,")
    print("the paired-interval statements, eight simulation-table cells and the 0.418 add-back.")
