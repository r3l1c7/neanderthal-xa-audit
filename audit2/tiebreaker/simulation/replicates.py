"""Compare repeated 96-window ratio estimates with that replicate's own truth."""
import numpy as np
import pandas as pd


def run(d, loci, draws, dest):
    seeds = list(range(8))
    arms = ['full','ref_poly','catalog1008','full_intersect_ref','full_intersect_catalog1008']
    fields = ['core_bp','called_bp','true_union_bp','true_haploid_equiv_bp']
    weights = {g: np.vstack((np.ones(48), np.array([np.bincount(row,minlength=48) for row in s])))
               for g,s in draws.items()}
    by_rep=[]
    comparisons=[]
    for scenario in ('equal','depleted'):
        design = d[(d.group=='A') | d.simulation.eq(scenario)] if scenario=='depleted' else d[d.simulation=='equal']
        for (sp,ped),specimens in design.groupby(['specimen','pedigree']):
            errors={}
            for arm in arms:
                both={}
                for g,rows in specimens[specimens.arm==arm].groupby('group'):
                    index=pd.MultiIndex.from_tuples([(ch,start,rep) for ch,start in loci[g] for rep in seeds],
                                                   names=['chrom','start0','rep'])
                    mat=rows.groupby(['chrom','start0','rep'])[fields].sum().reindex(index).to_numpy()
                    assert not np.isnan(mat).any()
                    both[g]=(weights[g] @ mat.reshape(48,8*4)).reshape(-1,8,4)
                x,a=both['X'],both['A']
                rates_x=x[:,:,1:]/x[:,:,:1]
                rates_a=a[:,:,1:]/a[:,:,:1]
                ratios=np.full_like(rates_x,np.nan)
                np.divide(rates_x,rates_a,out=ratios,where=(rates_a>0))
                assert np.isfinite(ratios[0]).all()
                diff=ratios[:,:,:1]-ratios[:,:,1:]
                errors[arm]=abs(diff)
                for rep in seeds:
                    by_rep.append(dict(scenario=scenario,specimen=sp,pedigree=ped,arm=arm,rep=rep,
                                       called_XA=ratios[0,rep,0],diploid_XA=ratios[0,rep,1],copy_XA=ratios[0,rep,2],
                                       signed_error_diploid=diff[0,rep,0],signed_error_copy=diff[0,rep,1],
                                       absolute_error_diploid=abs(diff[0,rep,0]),absolute_error_copy=abs(diff[0,rep,1])))
            for arm in arms[1:]:
                delta=errors[arm]-errors['full']
                for i,truth in enumerate(('diploid','copy')):
                    means=delta[:,:,i].mean(axis=1)
                    arr=means[1:]
                    finite=np.isfinite(arr)
                    bounds=np.quantile(arr[finite],[.025,.975])
                    comparisons.append(dict(scenario=scenario,specimen=sp,pedigree=ped,arm=arm,control='full',
                                            truth=truth,mean_absolute_error=errors[arm][0,:,i].mean(),
                                            control_mean_absolute_error=errors['full'][0,:,i].mean(),
                                            difference=means[0],lo=bounds[0],hi=bounds[1],finite_draws=int(finite.sum()),
                                            favored_in_replicates=int((delta[0,:,i]<0).sum()),total_replicates=8))
    pd.DataFrame(by_rep).to_csv(dest/'replicate-errors.tsv',sep='\t',index=False)
    pd.DataFrame(comparisons).to_csv(dest/'replicate-error-contrasts.tsv',sep='\t',index=False)
