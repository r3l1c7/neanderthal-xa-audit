"""Retrieve the static track families used by the Table 2/S1 sensitivity audit.

Run from any directory. Existing UCSC hg19 files can be placed in ../../hg19.
No coordinates or reported outcomes are used to select inputs.
"""
import csv
import hashlib
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import sleep

import requests


HERE = Path(__file__).resolve().parent
EXISTING = HERE.parent.parent / "hg19"
ROADMAP = "https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/coreMarks/jointModel/final/"
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/"
FANTOM = "https://fantom.gsc.riken.jp/5/datafiles/latest/extra/Enhancers/human_permissive_enhancers_phase_1_and_2.bed.gz"
CELLS = "Gm12878 H1hesc Hepg2 Hmec Hsmm Huvec K562 Nhek Nhlf".split()


def get_source(info):
    url, path = info
    if not path.exists():
        for attempt in range(4):
            try:
                r = requests.get(url, timeout=(15, 90))
                r.raise_for_status()
                if r.content[:2] != bytes([31, 139]):
                    raise ValueError(f"Expected compressed source from {url}")
                temporary = path.with_suffix(path.suffix + ".part")
                temporary.write_bytes(r.content)
                temporary.replace(path)
                break
            except (OSError, ValueError) as error:
                if attempt == 3:
                    raise RuntimeError(url) from error
                sleep(2 ** attempt)
    return (path.relative_to(HERE) if path.is_relative_to(HERE) else "../../hg19/" + path.name,
            path.stat().st_size, hashlib.sha256(path.read_bytes()).hexdigest(), url)


def main():
    existing_tables = ["refGene", "wgEncodeGencodeCompV19", "factorbookMotifPos",
                       "wgEncodeRegTfbsClusteredV2", "wgEncodeRegTfbsClusteredV3", "vistaEnhancers"]
    existing_tables += ["wgEncodeBroadHmm" + c + "HMM" for c in CELLS]
    inputs = []
    for table in existing_tables:
        file = table + ".txt.gz"
        path = EXISTING / file
        inputs.append((UCSC + file, path if path.is_file() else HERE / file))
    inputs.append((FANTOM, HERE / "fantom.bed.gz"))
    index = requests.get(ROADMAP, timeout=45)
    index.raise_for_status()
    names = sorted(set(re.findall(r'E[0-9]{3}_15_coreMarks_mnemonics\.bed\.gz', index.text)))
    if len(names) != 127:
        raise ValueError(f"Expected 127 native hg19 Roadmap 15-state files, saw {len(names)}")
    (HERE / "roadmap").mkdir(exist_ok=True)
    inputs.extend((ROADMAP + name, HERE / "roadmap" / name) for name in names)
    with ThreadPoolExecutor(5) as pool:
        records = list(pool.map(get_source, inputs))
    with (HERE / "track-sources.tsv").open("w", encoding="utf8", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["path", "bytes", "sha256", "url"])
        w.writerows(records)
    print(f"{len(records)} public sources, including {len(names)} native hg19 Roadmap tracks", flush=True)


if __name__ == "__main__":
    main()
