"""Select real 2-Mb map/mask windows before simulation, without using outcomes."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile
import sys
import numpy as np
import pandas as pd

SPECIMENS = ("Altai","Chagyrskaya","Vindija")
LENGTH = 2000000


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data",type=Path)
    ap.add_argument("--blocks-per-group",type=int,default=48)
    args=ap.parse_args()
    work=Path(__file__).resolve().parent
    sys.path.insert(0,str(work.parent/"masks-sites"))
    from audit_mask_sites import read_mask
    dest=work/"inputs"
    dest.mkdir(exist_ok=True)
    sizes=dict(line.split() for line in (work.parent/"masks-sites"/"hg19.chrom.sizes").read_text().splitlines())
    long=pd.read_csv(work.parent/"recombination"/"long_masks.tsv",sep="\t",dtype={"chr":str})
    choices=defaultdict(list)
    maps={}
    with ZipFile(args.data/"plink.GRCh37.map.zip") as z:
        for chrom in [str(t) for t in range(1,23)]+["X"]:
            with z.open(f"plink.chr{chrom}.GRCh37.map") as f:
                df=pd.read_csv(f,sep="\t",header=None,usecols=[2,3])
            pos=df[3].to_numpy(dtype=np.int64)-1
            cm=df[2].to_numpy()
            if np.any(np.diff(pos)<=0) or np.any(np.diff(cm)<0):
                raise ValueError(f"Nonmonotone map for chr{chrom}")
            maps[chrom]=(pos,cm)
            ll=long[long.chr==chrom]
            for a in range(((pos[0]+LENGTH-1)//LENGTH)*LENGTH,int(pos[-1])-LENGTH+1,LENGTH):
                if ((ll.start < a+LENGTH)&(ll.end>a)).any():
                    continue
                choices["X" if chrom=="X" else "A"].append((chrom,a))
    rng=np.random.default_rng(182001)
    chosen=[]
    for g in ("A","X"):
        selection=rng.choice(len(choices[g]),size=args.blocks_per_group,replace=False)
        for i in selection:
            chrom,start=choices[g][i]
            chosen.append((g,chrom,start,int(rng.integers(1,2000000000))))
    bychrom=defaultdict(list)
    for g,chrom,start,seed in chosen:bychrom[chrom].append((start,seed))
    with ZipFile(args.data/"MaskFiles_Plattetal.zip") as z:
        for chrom,blocks in bychrom.items():
            masks={s:read_mask(z,chrom,s,int(sizes["chr"+chrom])) for s in SPECIMENS}
            for a,seed in blocks:
                b=a+LENGTH;pos,cm=maps[chrom]
                knots=np.r_[a,pos[(pos>a)&(pos<b)],b]
                values=np.interp(knots,pos,cm)
                rates=np.diff(values)/np.diff(knots)/100 * (2/3 if chrom=="X" else 1)
                arrays={"map_knots":knots-a,"rates":rates}
                for name,(lo,hi) in masks.items():
                    idx=slice(np.searchsorted(hi,a,side="right"),np.searchsorted(lo,b,side="left"))
                    arrays[name]=np.column_stack((np.maximum(lo[idx],a)-a,np.minimum(hi[idx],b)-a))
                np.savez(dest/f"{chrom}_{a}.npz",**arrays)
    with (work/"blocks.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t");w.writerow(("group","chrom","start0","seed"));w.writerows(chosen)
    print("Eligible blocks", {k:len(v) for k,v in choices.items()},"selected",len(chosen))


if __name__=="__main__":
    main()

