"""Known-truth sex-symmetric WGS control with real IBDmix, masks and local maps.

This is a block pilot, not a Beagle-imputed array experiment. A and X have
the same introgressed fraction in expectation. Realized ancestry is traced
from the actual trees; it can differ between chromosome groups.
"""
import argparse
import csv
import math
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import msprime
import numpy as np

SPECS=("Altai","Chagyrskaya","Vindija")
YEARS=(122000,80000,52000)
N=73
SPREAD=(5,10,20,40,73)
WORK=Path(__file__).resolve().parent


def ancestry_truth(ts,pulse,targets,length):
    bits=np.zeros((3,length),dtype=np.uint8)
    for m in ts.migrations():
        if m.time!=pulse or m.source!=1 or m.dest!=0:continue
        tree=ts.at(m.left)
        while True:
            a=int(max(tree.interval.left,m.left));b=int(min(tree.interval.right,m.right))
            for i,pair in enumerate(targets):
                for j,sample in enumerate(pair):
                    if tree.is_descendant(sample,m.node):bits[i,a:b]|=1<<j
            if tree.interval.right>=m.right:break
            tree.next()
    return bits


def caller(path,block,chrom,pos,gt,anc,ind,masks,length):
    with tempfile.TemporaryDirectory() as tmp:
        tmp=Path(tmp)
        with (tmp/"genotypes").open("wb") as f:
            header=["chrom","pos","ref","alt","archaic"]+[f"sim{i}" for i in range(N)]
            f.write(("\t".join(header)+"\n").encode())
            dosage=np.column_stack((anc[:,ind],gt)).astype(np.uint8)
            text=np.empty((len(pos),2*dosage.shape[1]),dtype=np.uint8)
            text[:,::2]=48+dosage;text[:,1::2]=9;text[:,-1]=10
            for p,row in zip(pos,text):
                f.write(f"{chrom}\t{p+1}\tA\tC\t".encode()+row.tobytes())
        with (tmp/"mask.bed").open("w") as f:
            np.savetxt(f,np.column_stack((np.full(len(masks),int(chrom)),masks)),fmt="%d",delimiter="\t")
        result=subprocess.run([str(path),"-g",str(tmp/"genotypes"),"-r",str(tmp/"mask.bed"),
                               "-d","4","-o",str(tmp/"calls")],capture_output=True,text=True)
        if result.returncode:raise RuntimeError(result.stderr)
        parents=defaultdict(list);raw_n=0
        with (tmp/"calls").open() as f:
            for row in csv.DictReader(f,delimiter="\t"):
                a,b=int(row["start"])-1,int(row["end"])-1
                if not (0<=a<b<=length):raise ValueError((a,b,length))
                if b-a>=50000:
                    parents[row["ID"]].append((a,b));raw_n+=1
        windows=np.zeros(length+1,dtype=np.int16)
        for spans in parents.values():
            merged=[]
            for a,b in sorted(spans):
                if merged and merged[-1][1]>=a:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
                else:merged.append((a,b))
            for a,b in merged:windows[a]+=1;windows[b]-=1
        support=np.cumsum(windows[:-1],dtype=np.int16)
        return raw_n,support


def simulate(arg):
    block,binary,rep=arg
    chrom=block["chrom"];seed=int(block["seed"])+7919*rep;key=chrom+"_"+block["start0"]
    with np.load(WORK/"inputs"/(key+".npz")) as inp:
        knots,rates=inp["map_knots"],inp["rates"]
        length=int(knots[-1]);scale=.75 if chrom=="X" else 1
        dem=msprime.Demography()
        for name,ne in [("modern",10000),("nean",2000),("common",10000)]:
            dem.add_population(name=name,initial_size=ne*scale)
        pulse=250000/29
        dem.add_mass_migration(time=pulse,source="nean",dest="modern",proportion=.03)
        dem.add_population_split(time=600000/29,derived=["nean","modern"],ancestral="common")
        samples=[msprime.SampleSet(N,population="modern",time=0,ploidy=2)]
        samples.extend(msprime.SampleSet(1,population="nean",time=age/29,ploidy=2) for age in YEARS)
        ts=msprime.sim_ancestry(samples,demography=dem,recombination_rate=msprime.RateMap(position=knots,rate=rates),
                                record_migrations=True,random_seed=seed)
        ancient=ts.samples(population=1).reshape(3,2)
        assert all(ts.node(pair[0]).time==age/29 for pair,age in zip(ancient,YEARS))
        truth=ancestry_truth(ts,pulse,ancient,length)
        mts=msprime.sim_mutations(ts,rate=1.25e-8*(.78 if chrom=="X" else 1),model=msprime.BinaryMutationModel(),random_seed=seed+1)
        dosage=mts.genotype_matrix().reshape(-1,N+3,2).sum(axis=2,dtype=np.uint8)
        M=dosage[:,:N];A=dosage[:,N:]
        # Whole-genome calls retain fixed archaic/modern differences, which supply
        # negative LOD evidence even when the modern sample is monomorphic.
        total=M.sum(axis=1)
        pos=mts.sites_position.astype(int)
        rows=[]
        for i,name in enumerate(SPECS):
            masks=inp[name]
            raw,support=caller(binary,key,"23" if chrom=="X" else chrom,pos,M,A,i,masks,length)
            tr=truth[i];called=support>=2
            counts=np.bincount(support,minlength=N+1)
            row=dict(group=block["group"],chrom=chrom,start0=int(block["start0"]),replicate=rep,seed=seed,specimen=name,
                     length=length,variant_rows=len(pos),modern_polymorphic=int(((total>0)&(total<2*N)).sum()),
                     raw_calls=raw,called_bp=int(called.sum()),
                     true_union_bp=int((tr>0).sum()),true_haploid_equivalent_bp=float(((tr>0).sum()+(tr==3).sum())/2),
                     called_true_overlap_bp=int((called&(tr>0)).sum()))
            for m in SPREAD:
                combos=math.comb(N,m)
                expected=0
                for k,bp in enumerate(counts):
                    if bp==0 or k<2:continue
                    prob=1-(math.comb(N-k,m)+k*math.comb(N-k,m-1))/combos
                    expected+=bp*prob
                row[f"rarefied_{m}_bp"]=expected
            if abs(row["rarefied_73_bp"]-row["called_bp"])>1e-6:raise ValueError("Rarefaction validation failed")
            rows.append(row)
        return rows


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary",type=Path)
    ap.add_argument("--workers",type=int,default=5)
    ap.add_argument("--limit-per-group",type=int)
    ap.add_argument("--replicates-per-block",type=int,default=1)
    ap.add_argument("--output",type=Path,default=WORK/"block-results.tsv")
    a=ap.parse_args()
    with (WORK/"blocks.tsv").open() as f: blocks=list(csv.DictReader(f,delimiter="\t"))
    if a.limit_per_group:
        blocks=[b for group in ("A","X") for b in [v for v in blocks if v["group"]==group][:a.limit_per_group]]
    with ProcessPoolExecutor(max_workers=a.workers) as pool, a.output.open("w",newline="") as out:
        writer=None
        jobs=[(b,a.binary.resolve(),rep) for rep in range(a.replicates_per_block) for b in blocks]
        for i,rr in enumerate(pool.map(simulate,jobs)):
            if writer is None:writer=csv.DictWriter(out,fieldnames=rr[0],delimiter="\t");writer.writeheader()
            writer.writerows(rr);out.flush()
            if i%48==0:print(i+1,"of",len(jobs),"block replicates",flush=True)

if __name__=="__main__":main()

