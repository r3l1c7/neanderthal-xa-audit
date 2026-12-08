"""Reconstruct the Harris rate band on the actual published accessible background."""
from pathlib import Path
from collections import Counter, defaultdict
import sys
import csv
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "followup"
SPEC = ("Altai", "Chagyrskaya", "Vindija")
CHROMS = list(map(str, range(1, 23))) + ["X"]
sys.path.insert(0, str(ROOT / "genomes"))


def merge(pairs):
    merged = []
    for a, b in sorted(pairs):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(b, merged[-1][1])
        else:
            merged.append([a, b])
    return merged


def shared(rows):
    changes = defaultdict(Counter)
    for r in rows:
        a, b = int(r["start"])-1, int(r["end"])-1
        changes[a][r["ID"]] += 1
        changes[b][r["ID"]] -= 1
    active, prev, spans = Counter(), 0, []
    for p, diff in sorted(changes.items()):
        if sum(v>0 for v in active.values()) >= 2 and p>prev:
            spans.append([prev,p])
        active.update(diff)
        assert min(active.values()) >= 0
        prev=p
    assert all(v==0 for v in active.values())
    return merge(spans)


def inside(a,b,bands):
    return any(l<=a and b<=r for l,r in bands)


def overlap(regions, features):
    total = 0
    j = 0
    for a, b in regions:
        while j < len(features) and features[j][1] <= a:
            j += 1
        k = j
        while k < len(features) and features[k][0] < b:
            l, r = features[k]
            total += max(0,min(b,r)-max(a,l))
            k += 1
    return total


def run():
    eagle = pd.read_parquet(ROOT/'recombination/Eagle_300kb.parquet')
    long = pd.read_csv(ROOT/'recombination/long_masks.tsv', sep='\t',dtype={'chr':str})
    result = []
    for panel,folder,suffix in [('SGDP8',ROOT/'genomes/genome-calls','.wgs.ibd.tsv'),
                                 ('NYGC73',ROOT/'genomes/nygc-genome','.ibd.tsv')]:
        for ch in CHROMS:
            if panel=='SGDP8':
                if not all((folder/f'chr{ch}.{sp}.done').is_file() for sp in SPEC): continue
            elif not (folder/f'chr{ch}.done').is_file():continue
            sub=eagle[eagle.chr.astype(str)==ch].sort_values('start')
            for basis in (('effective','raw') if ch=='X' else ('autosomal',)):
                scale=2/3 if ch=='X' and basis=='effective' else 1
                rate=scale*sub.delta_microcM/(sub.end-sub.start)
                keep=sub[(rate>=.63)&(rate<=1.52)]
                bands=merge(list(zip(keep.start,keep.end)))
                for sp in SPEC:
                    cuts=long[(long.chr==ch)&(long.specimen==sp)]
                    cuts=merge(list(zip(cuts.start,cuts.end)))
                    available=int(keep[sp].sum())
                    assert available==sum(b-a for a,b in bands)-overlap(bands,cuts)
                    with (folder/f'chr{ch}.{sp}{suffix}').open() as stream:
                        rows=[r for r in csv.DictReader(stream,delimiter='\t') if float(r['slod'])>=4 and int(r['end'])-int(r['start'])>=50000]
                    qualified=[r for r in rows if inside(int(r['start'])-1,int(r['end'])-1,bands)]
                    spans=shared(qualified)
                    strict=sum(b-a for a,b in spans)-overlap(spans,cuts)
                    # Secondary base-clipped result retains parts of calls crossing rate-bin boundaries.
                    all_spans=shared(rows)
                    clipped=merge([(max(l,a),min(r,b)) for l,r in all_spans for a,b in bands if a<r and l<b])
                    base_clipped=sum(b-a for a,b in clipped)-overlap(clipped,cuts)
                    assert 0<=strict<=base_clipped<=available
                    result.append([panel,ch,sp,basis,len(keep),available,len(rows),len(qualified),strict,base_clipped])
    columns=['panel','chrom','specimen','X_rate_basis','in_band_windows','in_band_accessible_bp','physical_50kb_tracts','fully_in_band_tracts','strict_shared_bp','clip_shared_bp']
    df=pd.DataFrame(result,columns=columns)
    def save(df,name):
        dest=OUT/name;tmp=dest.with_suffix('.tmp');df.to_csv(tmp,sep='\t',index=False);tmp.replace(dest)
    save(df,'harris-per-chromosome.tsv')
    output=[]
    for (panel,sp),g in df.groupby(['panel','specimen']):
        auto=g[g.chrom!='X'];x=g[g.chrom=='X']
        for _,r in x.iterrows():
            for typ in ['strict_shared_bp','clip_shared_bp']:
                A=auto[typ].sum(); ad=auto.in_band_accessible_bp.sum()
                ratio=(r[typ]/r.in_band_accessible_bp)/(A/ad) if A>0 and ad>0 else None
                output.append([panel,sp,r.X_rate_basis,typ,len(auto),len(auto)==22,r[typ],r.in_band_accessible_bp,A,ad,ratio])
    save(pd.DataFrame(output,columns=['panel','specimen','X_rate_basis','numerator','autosomes_complete','genome_wide','X_bp','X_denom','autosomal_bp','A_denom','XA']),'harris-summary.tsv')


if __name__=='__main__':
    run()

