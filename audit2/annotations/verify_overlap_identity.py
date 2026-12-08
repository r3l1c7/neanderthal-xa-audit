"""Independently check the LP classifications using closed forms for the observed supports.

Also check one primal/dual certificate for each phase of every grid row.
"""
import csv
import itertools
from collections import Counter
from fractions import Fraction as Q

from annotation_grid import HERE,RATIOS


KEY=["specimen","mask","exon","tfbs","enhancer"]
CODES=["none","E","T","ET","H","EH","TH","ETH"]
def load(name):
    with (HERE/name).open() as f:return {tuple(r[k] for k in KEY):r for r in csv.DictReader(f,delimiter="\t")}


def main():
    grid=load("strict-overlap-grid.tsv");atoms=load("seven-cell-counts.tsv");cert=load("strict-overlap-certificates.tsv")
    assert set(grid)==set(atoms)==set(cert)
    proofs=Counter()
    for key,r in grid.items():
        widths=[int(atoms[key][l+"_bp"]) for l in CODES];background=sum(widths)
        support=[i for i in range(1,8) if widths[i]]
        assert support in ([1,2,3,4,5,6,7],[1,2,3,4,6])
        mat=[[int(bool(k&i)) for i in support] for k in (1,2,4,7)]
        b=[sum(widths[j] for j in support if j&k) for k in (1,2,4,7)]
        for label,rad in (("point",0),("rounded",1)):
            lower=[(2*p-rad)*v for p,v in zip(RATIOS[key[0]],b)]
            upper=[(2*p+rad)*v for p,v in zip(RATIOS[key[0]],b)]
            # With all seven classes, union can be any number between max(marginals)
            # and their sum. With E and H disjoint, max(E+H,T) replaces max(E,H,T).
            need=max(lower[:3]) if 7 in support else max(lower[0]+lower[2],lower[1])
            lower_u=max(lower[3],need);upper_u=min(upper[3],sum(upper[:3]))
            compatible=lower_u<upper_u if rad else lower_u<=upper_u
            assert compatible==bool(int(r[label+"_cell_feasible"])),key
            witness=list(map(Q,cert[key][label+"_weights"].split(",")))
            assert min(witness)>=0
            extent=lambda a,v:sum(x*y for x,y in zip(a,v))
            if compatible:
                values=[extent(row,witness) for row in mat]
                assert all(l<=v and (v<h if rad else v==h) for l,v,h in zip(lower,values,upper))
                assert sum(witness)<=200*background
                eq=sum((code.bit_count()-1)*x for code,x in zip(support,witness))
                distinct=sum(x for code,x in zip(support,witness) if code.bit_count()>=2)
                triple=next((x for code,x in zip(support,witness) if code==7),0)
                assert eq==distinct+triple==sum(values[:3])-values[3]
            else:
                aub=[[-z for z in x] for x in mat]+mat;rhs=[-z for z in lower]+upper
                assert all(extent(col,witness)>=0 for col in zip(*aub)) and extent(rhs,witness)<0
            proofs[label,compatible]+=1
    print(f"Verified {2*len(grid)} classifications by an independent analytical test and rational certificates.")
    print(sorted(proofs.items()))


if __name__=="__main__":main()
