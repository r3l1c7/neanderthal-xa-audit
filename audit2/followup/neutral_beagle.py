"""Matched simulated WGS, reference-site WGS and chip+Beagle arms with Altai gene dropping."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import msprime
import numpy as np

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"neutral"))
from simulate_wgs import caller

N=73
REF_COUNTS=(46,58,55,43,56)
R=sum(REF_COUNTS)
TARGET_COUNTS=(37,21,15)
AGE=(122000,80000,52000)
SPECS=("Altai","Chagyrskaya","Vindija")
OUT=BASE/"followup"
PULSE=250000/29


def genotype_model(ch,knots,rates,seed,split_scale,auxiliary=0):
    factor=.75 if ch=="X" else 1
    dem=msprime.Demography()
    refs=["ESN","GWD","LWK","MSL","YRI"]
    targets=["T1","T2","T3"]
    for name in refs+targets+["donors","south","east","human","nean","ancestor"]:
        dem.add_population(name=name,initial_size=(2000 if name=="nean" else 10000)*factor)
    for years,children,parent in [(12000,refs,"donors"),(20000,targets[:2],"south"),
                                  (45000,["T3","donors"],"east"),(100000,["south","east"],"human")]:
        dem.add_population_split(time=years*split_scale/29,derived=children,ancestral=parent)
    dem.add_mass_migration(time=PULSE,source="nean",dest="human",proportion=.03)
    dem.add_population_split(time=600000/29,derived=["human","nean"],ancestral="ancestor")
    sample_sets=[msprime.SampleSet(n,population=p,ploidy=2) for p,n in zip(targets+refs,TARGET_COUNTS+REF_COUNTS)]
    if auxiliary:
        assert auxiliary%len(targets)==0
        sample_sets.extend(msprime.SampleSet(auxiliary//len(targets),population=p,ploidy=2) for p in targets)
    # Four Altai-age founders (eight chromosomes) include the alternative unrelated grandmother.
    for n,t in zip([4,1,1],AGE):
        sample_sets.append(msprime.SampleSet(n,population="nean",time=t/29+(2 if n==4 else 0),ploidy=2))
    genetic=msprime.RateMap(position=knots,rate=rates)
    ts=msprime.sim_ancestry(sample_sets,demography=dem,recombination_rate=genetic,record_migrations=True,random_seed=seed)
    mts=msprime.sim_mutations(ts,rate=1.25e-8*(.78 if ch=="X" else 1),model=msprime.BinaryMutationModel(),random_seed=seed+1)
    return ts,mts,dem


def introgressed(ts,dem,length):
    fossils=ts.samples(population=dem["nean"].id)
    assert len(fossils)==12
    truth=np.zeros((len(fossils),length),dtype=bool)
    for migration in ts.migrations():
        if migration.time!=PULSE or migration.source!=dem["nean"].id or migration.dest!=dem["human"].id:continue
        tree=ts.at(migration.left)
        while True:
            a=int(max(tree.interval.left,migration.left));b=int(min(tree.interval.right,migration.right))
            for j,node in enumerate(fossils):
                if tree.is_descendant(node,migration.node):truth[j,a:b]=True
            if tree.interval.right>=migration.right:break
            tree.next()
    return truth


def transmitted(left,right,knots,rates,length,rng,multiplier=1):
    # A gamete starts on a random homolog. Switches form a Poisson process on the genetic map.
    weights=np.diff(knots)*rates*multiplier
    total=weights.sum()
    n=rng.poisson(total)
    cuts=rng.choice(len(weights),size=n,p=weights/total) if n else []
    points=sorted(int(rng.uniform(knots[i],knots[i+1])) for i in cuts)
    out=np.empty(length,dtype=np.int8)
    odd=int(rng.integers(2));start=0
    for end in [*points,length]:
        src=(left,right)[odd]
        out[start:end]=src if np.isscalar(src) else src[start:end]
        odd^=1;start=end
    return out


def pedigree(ch,knots,rates,L,rng):
    female=1.5 if ch=="X" else 1
    gm_father=transmitted(0,1,knots,rates,L,rng,female)
    gm_mother=transmitted(0,1,knots,rates,L,rng,female)
    father=gm_father if ch=="X" else transmitted(gm_father,transmitted(2,3,knots,rates,L,rng),knots,rates,L,rng)
    gf2=4 if ch=="X" else transmitted(4,5,knots,rates,L,rng)
    mother=transmitted(gm_mother,gf2,knots,rates,L,rng,female)
    unrelated_father=np.where(father<2,father+6,father)
    assert not (unrelated_father==mother).any()
    return [("Altai","half_siblings",father,mother),("Altai","unrelated",unrelated_father,mother),
            ("Chagyrskaya","unrelated",np.full(L,8,np.int8),np.full(L,9,np.int8)),
            ("Vindija","unrelated",np.full(L,10,np.int8),np.full(L,11,np.int8))]


def choose_typed(pos,frequency,probes,design,rng):
    # Match the assay geometry and reference MAFs. Simulated SNP locations are stochastic.
    n=round(len(probes)*float(design["retention"]))
    wanted=np.sort(rng.choice(probes,size=n,replace=False))
    desired=rng.choice(design["maf"],size=n)
    bins=np.array([0,.01,.05,.15,.30,.5000001])
    groups=np.searchsorted(bins,np.minimum(frequency,1-frequency),side='right')-1
    taken=set();selected=[];shifts=[]
    for p,maf in zip(wanted,desired):
        j=np.searchsorted(pos,p)
        k=np.arange(max(0,j-35),min(len(pos),j+36))
        k=k[~np.isin(k,list(taken.intersection(k.tolist())))]
        if not len(k):continue
        band=np.searchsorted(bins,maf,side='right')-1
        distances=np.abs(pos[k]-p)
        score=np.abs(groups[k]-band)*3000+distances
        idx=int(k[np.argmin(score)])
        if abs(int(pos[idx])-p)>10000:continue
        taken.add(idx);selected.append(idx);shifts.append(abs(int(pos[idx])-p))
    return np.sort(selected),np.asarray(shifts)


def write_vcf(path,ch,positions,columns,genotypes,lookup):
    with gzip.open(path,"wb",compresslevel=1) as f:
        header=["##fileformat=VCFv4.2",f"##contig=<ID={ch}>",'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+"\t".join(columns)]
        f.write(("\n".join(header)+"\n").encode())
        for p,codes in zip(positions,genotypes):
            f.write(f"{ch}\t{p+1}\t.\tA\tC\t.\tPASS\t.\tGT\t".encode()+lookup[codes].tobytes()[:-1]+b"\n")


def beagle(work,ch,pos,M,ref,typed,knots,rates,seed):
    # A plain VCF GT dosage at array sites discards the simulated phase for targets.
    dip=ref.reshape(-1,R,2)
    codes=dip[:,:,0]*2+dip[:,:,1]
    write_vcf(work/"reference.vcf.gz",ch,pos,[f"r{i}" for i in range(R)],codes,np.array([b"0|0\t",b"0|1\t",b"1|0\t",b"1|1\t"]))
    names=[f"t{i}" for i in range(M.shape[1])]
    write_vcf(work/"chip.vcf.gz",ch,pos[typed],names,M[typed],np.array([b"0/0\t",b"0/1\t",b"1/1\t"]))
    # Beagle's distributed X map is the female map. The genealogy uses 2/3 of that map.
    cm=np.r_[0,np.cumsum(np.diff(knots)*rates)*100*(1.5 if ch=="X" else 1)]
    with (work/"map.txt").open("w") as f:
        for bp,value in zip(knots,cm):f.write(f"{ch}\t.\t{value:.10f}\t{int(bp)+1}\n")
    heap="-Xmx2400m" if M.shape[1]>N else "-Xmx600m"
    cmd=["java","-XX:ActiveProcessorCount=1",heap,"-jar",str(OUT/"beagle.jar"),"gt=chip.vcf.gz","ref=reference.vcf.gz",
         "out=out","map=map.txt","impute=true","nthreads=1",f"seed={seed}"]
    result=subprocess.run(cmd,cwd=work,capture_output=True,text=True)
    if result.returncode or not (work/"out.vcf.gz").exists():raise RuntimeError(result.stdout+result.stderr)
    positions=[];imp=[];quality=[]
    with gzip.open(work/"out.vcf.gz","rb") as f:
        for line in f:
            if line.startswith(b"#CHROM"):
                assert line.rstrip().decode().split("\t")[9:]==names
            if line.startswith(b"#"):continue
            cols=line.rstrip().split(b"\t")
            positions.append(int(cols[1])-1)
            field=cols[8].split(b":").index(b"GT")
            vals=[c.split(b":")[field] for c in cols[9:9+N]]
            imp.append([int(g[0])-48+int(g[2])-48 for g in vals])
            dr=[s[4:] for s in cols[7].split(b";") if s.startswith(b"DR2=")]
            quality.append(float(dr[0]) if dr else np.nan)
    ids=np.searchsorted(pos,positions)
    assert np.array_equal(pos[ids],positions)
    return ids,np.asarray(imp,dtype=np.int8),np.asarray(quality)


def simulate(job):
    block,rep,split_scale,auxiliary=job
    ch=block["chrom"];seed=int(block["seed"])+rep*7919
    key=f'{ch}_{block["start0"]}'
    with np.load(BASE/"neutral"/"inputs"/(key+".npz")) as inputs:
        knots=inputs["map_knots"];rates=inputs["rates"];L=int(knots[-1])
        ts,mts,dem=genotype_model(ch,knots,rates,seed,split_scale,auxiliary)
        truth=introgressed(ts,dem,L)
        H=mts.genotype_matrix().astype(np.int8)
        pos=mts.sites_position.astype(int)
        M=H[:,:2*N].reshape(-1,N,2).sum(axis=2,dtype=np.int8)
        ref=H[:,2*N:2*(R+N)];anc=H[:,-12:]
        assert H.shape[1]==2*(N+R+auxiliary)+12
        freq=ref.mean(axis=1);subset=np.flatnonzero((freq>0)&(freq<1))
        with np.load(OUT/"design"/(block["group"]+"_study.npz")) as design:
            probes=np.load(OUT/"design"/(key+".npy"))
            typed,shifts=choose_typed(pos[subset],freq[subset],probes,design,np.random.default_rng(seed+2))
        if len(typed)<10:raise RuntimeError(("insufficient typed markers",key,len(typed)))
        with tempfile.TemporaryDirectory() as d:
            idx,imp,dr=beagle(Path(d),ch,pos[subset],M[subset],ref[subset],typed,knots,rates,seed)
        arms=[("Beagle",imp,dr)]
        if auxiliary:
            aux=H[:,2*(N+R):-12].reshape(-1,auxiliary,2).sum(axis=2,dtype=np.int8)
            joint=np.concatenate((M[subset],aux[subset]),axis=1)
            with tempfile.TemporaryDirectory() as d:
                joint_idx,joint_imp,joint_dr=beagle(Path(d),ch,pos[subset],joint,ref[subset],typed,knots,rates,seed)
            assert np.array_equal(joint_idx,idx) and joint_imp.shape==imp.shape
            arms.append(("Beagle_joint823",joint_imp,joint_dr))
        assert imp.shape==(len(idx),N) and imp.max()<=2 and imp.min()>=0
        compat=subset[idx]
        inner=slice(100000,L-100000)
        sitecore=(pos[compat]>=inner.start)&(pos[compat]<inner.stop)&~np.isin(idx,typed)
        ncore=sitecore.sum()*N
        controls={name:(int(((M[compat]==geno)&sitecore[:,None]).sum()),float(np.nanmean(q))) for name,geno,q in arms}
        ar=np.arange(len(pos));bs=np.arange(L);rows=[]
        for sp,ped,father,mother in pedigree(ch,knots,rates,L,np.random.default_rng(seed+3)):
            fossil=anc[ar,father[pos]]+anc[ar,mother[pos]]
            tr0=truth[father,bs];tr1=truth[mother,bs]
            true_union=(tr0|tr1)[inner];true_copies=int(tr0[inner].sum()+tr1[inner].sum())
            agree=(father[inner]==mother[inner]);F=agree.mean()
            ac=M.sum(axis=1)+fossil
            wgs=np.flatnonzero((ac>0)&(ac<2*(N+1)))
            methods=[("full_WGS",wgs,M[wgs]),("matched_WGS",compat,M[compat])]
            methods.extend((name,compat,genotypes) for name,genotypes,_ in arms)
            for arm,sites,modern in methods:
                correct,mean_quality=controls.get(arm,controls["Beagle"])
                count,support=caller(OUT/"ibdmix",key,'23' if ch=='X' else ch,pos[sites],modern,fossil[:,None][sites],0,inputs[sp],L)
                det=support[inner]>=2;hit=int((true_union&det).sum())
                rows.append(dict(chrom=ch,start0=block["start0"],group=block["group"],rep=rep,seed=seed,split_scale=split_scale,
                                 specimen=sp,pedigree=ped,arm=arm,core_bp=len(det),called_bp=int(det.sum()),true_union_bp=int(true_union.sum()),
                                 true_haploid_equiv_bp=true_copies/2,true_positive_bp=hit,false_positive_bp=int(det.sum())-hit,
                                 pedigree_IBD_bp=int(agree.sum()),selected_typed=len(typed),median_probe_displacement_bp=float(np.median(shifts)),
                                 scored_sites=len(sites),reference_sites=len(subset),heldout_diploid_genotypes=int(ncore),heldout_correct=int(correct),
                                 mean_unfiltered_DR2=mean_quality,passing_tracts=count))
        return rows


def complete_one(task):
    job,dest=task
    b,rep,_,_=job;destfile=dest/f'{b["chrom"]}_{b["start0"]}_{rep}.tsv'
    rows=simulate(job)
    tmp=destfile.with_suffix(".tmp")
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
    tmp.replace(destfile)
    return destfile.name

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--blocks-per-group",type=int,default=48);ap.add_argument("--replicates",type=int,default=1)
    ap.add_argument("--workers",type=int,default=4);ap.add_argument("--split-scale",type=float,default=1)
    ap.add_argument("--auxiliary",type=int,choices=(0,750),default=0)
    ap.add_argument("--only-seed",type=int)
    args=ap.parse_args()
    suffix="-joint823" if args.auxiliary else ""
    dest=OUT/f"block-results-{args.split_scale:g}{suffix}";dest.mkdir(exist_ok=True)
    with (BASE/"neutral"/"blocks.tsv").open() as f:blocks=list(csv.DictReader(f,delimiter="\t"))
    chosen=[b for g in ("A","X") for b in [b for b in blocks if b["group"]==g][:args.blocks_per_group]]
    todo=[]
    for rep in range(args.replicates):
        for b in chosen:
            path=dest/f'{b["chrom"]}_{b["start0"]}_{rep}.tsv'
            if args.only_seed is not None and int(b["seed"])+rep*7919!=args.only_seed:continue
            if not path.exists():todo.append(((b,rep,args.split_scale,args.auxiliary),dest))
    with ProcessPoolExecutor(args.workers) as pool:
        for number,_ in enumerate(pool.map(complete_one,todo),1):
            if number%12==0:print("completed",len(list(dest.glob("*.tsv"))),flush=True)

if __name__=="__main__":main()

