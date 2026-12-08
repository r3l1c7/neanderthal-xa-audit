"""Test overlap ratios, roundoff and attainable class masses using exact certificates.

Coordinates in each LP are 200 times foreground class mass times accessible
background bp. All right sides are therefore integers even at rounding limits.
HiGHS finds candidates. Exact rational arithmetic verifies feasibility, optimal
primal and dual objectives, and every infeasibility certificate.
"""
import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from annotation_grid import HERE, RATIOS


LONG="exclude_merged_ge50kb"
LABEL=["none","E","T","ET","H","EH","TH","ETH"]
KEY=["specimen","mask","exon","tfbs","enhancer"]
DOT=lambda a,b:sum(x*y for x,y in zip(a,b))


def table(path):
    with path.open(encoding="utf8") as f:return list(csv.DictReader(f,delimiter="\t"))


def write(name,rows):
    out=HERE/name
    with out.with_suffix(".tmp").open("w",newline="",encoding="utf8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t");w.writeheader();w.writerows(rows)
    out.with_suffix(".tmp").replace(out)


def exact(v):
    return [Q(float(x)).limit_denominator(240) for x in v]


def optimize(a,b,c):
    """Primal x>=0, Ax<=b. Return exact optimum or verified Farkas proof."""
    result=linprog(c,A_ub=a,b_ub=b,bounds=(0,None),method="highs")
    if result.status==2:
        # With y>=0, y A >=0 and y b<0, multiplying Ax<=b contradicts x>=0.
        mat=np.array(a,dtype=int)
        alternative=linprog(np.array(b,dtype=float)/max(1,max(abs(v) for v in b)),
                            A_ub=-mat.T,b_ub=np.zeros(len(c)),A_eq=[np.ones(len(b))],
                            b_eq=[1.],bounds=(0,None),method="highs")
        assert alternative.success,alternative.message
        y=exact(alternative.x)
        assert min(y)>=0 and all(DOT(y,col)>=0 for col in zip(*a)) and DOT(y,b)<0
        return None,None,y
    assert result.success,result.message
    x=exact(result.x);y=exact(result.ineqlin.marginals)
    assert min(x)>=0 and all(DOT(r,x)<=bi for r,bi in zip(a,b))
    assert max(y)<=0 and all(DOT(y,col)<=ci for col,ci in zip(zip(*a),c))
    objective=DOT(c,x)
    assert objective==DOT(b,y),(objective,DOT(b,y))
    return objective,x,y


def encode(v):return ",".join(str(z) for z in v)


def one(row,prior,passes):
    vals=[int(row[k+"_bp"]) for k in LABEL]
    occupancy=[j for j in range(1,8) if vals[j]]; B=sum(vals); U=sum(vals[1:])
    A=[[int(bool(j&k)) for j in occupancy] for k in (1,2,4,7)]
    b=[DOT(a,[vals[j] for j in occupancy]) for a in A];rat=RATIOS[row["specimen"]]
    K=[j.bit_count()-1 for j in occupancy];M=[int(k>0) for k in K]
    D=DOT(K,[vals[j] for j in occupancy]);H=DOT(M,[vals[j] for j in occupancy])
    assert D==sum(b[:3])-U and H==sum(vals[j] for j in (3,5,6,7)) and D==H+vals[7]
    assert vals[0]>0 and D>0 and H>0
    dbl=[2*r*n for r,n in zip(rat,b)]
    mid=sum(dbl[:3])-dbl[3];rounding=sum(b)
    rmid=Q(mid,200*D);rlo=Q(mid-rounding,200*D);rhi=Q(mid+rounding,200*D)
    rbar=Q(sum(r*n for r,n in zip(rat[:3],b)),100*sum(b[:3]))
    delta=Q(D,U)
    assert rmid==rbar+(rbar-Q(rat[3],100))/delta
    dest={k:row[k] for k in KEY}
    dest.update(joint_floor_pass_on_this_mask=int(tuple(row[k] for k in KEY[2:]) in passes[row["mask"]]),
                in_original_75=int(tuple(row[k] for k in KEY[2:]) in passes[LONG]),
                component_floor_pass=int(prior["violates_floor"])==0,background_bp=B,union_bp=U,
                unique_overlap_bp=H,triple_bp=vals[7],excess_membership_bp=D,delta_bg=float(delta),
                Rbar=float(rbar),R_excess_point=float(rmid),R_excess_rounding_low=float(rlo),R_excess_rounding_high=float(rhi),
                point_gt_1=int(rmid>1),point_gt_2=int(rmid>2),rounding_low_gt_1=int(rlo>1),rounding_low_gt_2=int(rlo>2))
    cert={k:row[k] for k in KEY};cert["occupied_codes"]=encode(occupancy)
    a=[[-v for v in r] for r in A]+A
    for label,pad in (("point",0),("rounded",1)):
        lo=[d-pad*n for d,n in zip(dbl,b)];hi=[d+pad*n for d,n in zip(dbl,b)]
        rhs=[-n for n in lo]+hi
        c=[0]*len(K)
        opt,x,certrow=optimize(a,rhs,c)
        dest[label+"_cell_feasible"]=int(x is not None)
        cert[label+"_kind"]="primal" if x is not None else "farkas"
        # Rounding intervals [lower,upper) permit an exact rational common slack.
        if pad and x is not None:
            az=[[*r,int(i>=4)] for i,r in enumerate(a)]
            value,full,_=optimize(az,rhs,[*c,-1])
            assert value<0,("closed-only solution",dest)
            x=full[:-1]
        cert[label+"_weights"]=encode(certrow if x is None else x)
        for what,cv,den in (("unique",M,H),("excess",K,D)):
            for direction,sgn in (("min",1),("max",-1)):
                col=f"{label}_{what}_{direction}"
                if opt is None:dest[col]="";continue
                if not pad and what=="excess":
                    val=rmid
                else:
                    v,_,_=optimize(a,rhs,[sgn*z for z in cv])
                    val=Q(sgn*v,200*den)
                dest[col]=float(val)
                # Threshold classifications use exact comparisons. No exact 1x or 2x ties
                # are observed; a strict-inequality test would be needed for open-bound ties.
                if direction=="min":assert val!=1 and val!=2
        if x is not None:
            assert DOT(A[3],x)<=200*B and all(DOT(a,x)>=v for a,v in zip(A,lo))
            assert all(DOT(a,x)<v if pad else DOT(a,x)==v for a,v in zip(A,hi))
            if pad:assert rlo<=Q(DOT(K,x),200*D)<=rhi
    return dest,cert


def summarize(records):
    out=[]
    by={}
    for r in records:by.setdefault(r["mask"],[]).append(r)
    for mask,rows in by.items():
        groups={"all_312":rows,"joint_floor_pass_this_mask":[r for r in rows if r["joint_floor_pass_on_this_mask"]],
                "original_75":[r for r in rows if r["in_original_75"]]}
        for label,group in groups.items():
            for sp in RATIOS:
                rs=[r for r in group if r["specimen"]==sp]
                rec=dict(mask=mask,group=label,specimen=sp,sets=len(rs))
                for k in ("point_gt_1","point_gt_2","rounding_low_gt_1","rounding_low_gt_2","point_cell_feasible","rounded_cell_feasible"):
                    rec[k]=sum(r[k] for r in rs)
                for field in ("R_excess_point","R_excess_rounding_low","rounded_excess_min","rounded_unique_min"):
                    v=[r[field] for r in rs if r[field]!=""]
                    rec[field+"_range_min"]=min(v,default="");rec[field+"_range_max"]=max(v,default="")
                for phase in ("point","rounded"):
                    for kind in ("unique","excess"):
                        v=[r[f"{phase}_{kind}_min"] for r in rs if r[f"{phase}_{kind}_min"]!=""]
                        for threshold in (1,2):rec[f"{phase}_{kind}_feasible_rows_forced_gt_{threshold}"]=sum(z>threshold for z in v)
                out.append(rec)
            joint=defaultdict(list)
            for r in group:joint[tuple(r[k] for k in KEY[2:])].append(r)
            assert all(len(v)==3 for v in joint.values())
            allrec=dict(mask=mask,group=label,sets=len(joint))
            for phase in ("point","rounded"):
                feasible=[rs for rs in joint.values() if all(r[f"{phase}_cell_feasible"] for r in rs)]
                allrec[phase+"_joint_cell_feasible"]=len(feasible)
                for kind in ("unique","excess"):
                    for threshold in (1,2):
                        allrec[f"{phase}_{kind}_all_three_can_be_at_most_{threshold}"]=sum(all(r[f"{phase}_{kind}_min"]<=threshold for r in rs) for rs in feasible)
            joint_rows.append(allrec)
    return out


joint_rows=[]
def main():
    grid=table(HERE/"annotation-grid.tsv"); atoms=table(HERE/"seven-cell-counts.tsv")
    prior={tuple(r[k] for k in KEY):r for r in grid};assert len(prior)==len(atoms)==1872
    passes={}
    for mask in {r["mask"] for r in grid}:
        g=[r for r in grid if r["mask"]==mask]
        passes[mask]={tuple(r[k] for k in KEY[2:]) for r in g}-{tuple(r[k] for k in KEY[2:]) for r in g if int(r["violates_floor"])}
    assert len(passes[LONG])==75
    records=[];cert=[]
    for r in atoms:
        value,proof=one(r,prior[tuple(r[k] for k in KEY)],passes);records.append(value);cert.append(proof)
    write("strict-overlap-grid.tsv",records);write("strict-overlap-certificates.tsv",cert)
    write("strict-overlap-summary.tsv",summarize(records));write("strict-overlap-joint.tsv",joint_rows)
    print(f"Verified {len(records)} rows, {len(cert)} certificates and summaries for {len(joint_rows)} cohorts.",flush=True)


if __name__=="__main__":main()
