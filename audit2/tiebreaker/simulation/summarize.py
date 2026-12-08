"""Verify the complete manifest and summarize matched estimators and paired errors."""
import csv
import gzip
import hashlib
import json
import platform
import subprocess
import tempfile
from pathlib import Path

import msprime
import numpy as np
import pandas as pd
import tskit

import run_sim as sim
from expanded_sets import jobs

OUT = sim.OUT
KEY = ['simulation','chrom','start0','rep','specimen','pedigree','arm']
LOCI = ['chrom','start0']
COUNTS = ['core_bp','called_bp','true_union_bp','true_haploid_equiv_bp','true_positive_bp',
          'false_positive_bp','pedigree_IBD_bp','passing_tracts','scored_sites']
BASE_ARMS = set(('full','ref_poly','full_intersect_ref','full_drop_hom','full_drop_het',
                 'ref_add_hom','ref_add_het','full_drop_both','ref_add_both'))
WIDE_ARMS = set(('catalog1008','full_intersect_catalog1008','catalog1008_add_hom'))
SPECIMENS = {('Altai','half_siblings'),('Altai','unrelated'),('Chagyrskaya','unrelated'),('Vindija','unrelated')}
METRICS = ['called_XA','diploid_XA','copy_XA','signed_error_diploid','absolute_error_diploid',
           'signed_error_copy','absolute_error_copy','signed_error_pulse','absolute_error_pulse',
           'X_sensitivity','A_sensitivity','X_FPR','A_FPR','X_precision','A_precision',
           'X_called_fraction','A_called_fraction','X_true_union_fraction','A_true_union_fraction',
           'X_true_copy_fraction','A_true_copy_fraction','X_TP_per_core','A_TP_per_core',
           'X_FP_per_core','A_FP_per_core','called_XA_at_equal_true_footprint']


def read_checked():
    expected = list(jobs())
    assert len(expected)==1152
    pieces = []
    for folder, arms in ((OUT/'blocks',BASE_ARMS),(OUT/'catalog1008-blocks',WIDE_ARMS)):
        files = sorted(folder.glob('*.tsv'))
        names = {sim.block_path(*t).name for t in expected}
        assert {p.name for p in files} == names, (folder, len(files),len(names))
        # Concatenate once to avoid reparsing Pandas dtypes for each small file.
        lines = [files[0].read_bytes().splitlines(keepends=True)[0]]
        for p in files:
            lines.extend(p.read_bytes().splitlines(keepends=True)[1:])
        import io
        frame = pd.read_csv(io.BytesIO(b''.join(lines)),sep='\t',dtype={'chrom':str})
        assert len(frame)==1152*4*len(arms) and set(frame.arm)==arms
        pieces.append(frame)
    d = pd.concat(pieces,ignore_index=True)
    assert not d.duplicated(KEY).any()
    assert set(zip(d.specimen,d.pedigree))==SPECIMENS
    assert set(zip(d.simulation,d.chrom,d.start0,d.rep,d.seed))=={
        (sc,b['chrom'],int(b['start0']),rp,int(b['seed'])+7919*rp) for b,rp,sc in expected}
    assert d.groupby(KEY[:-1]).arm.nunique().eq(12).all()
    assert d.core_bp.eq(1800000).all()
    assert (d.true_positive_bp+d.false_positive_bp).equals(d.called_bp)
    assert (d.true_positive_bp<=d.true_union_bp).all() and (d.false_positive_bp<=d.core_bp-d.true_union_bp).all()
    assert (d.true_haploid_equiv_bp <= d.true_union_bp).all()
    assert (d.true_union_bp<=2*d.true_haploid_equiv_bp).all()
    assert d.groupby(KEY[:-1])[['true_union_bp','true_haploid_equiv_bp','pedigree_IBD_bp']].nunique().eq(1).all().all()
    assert d.groupby(['simulation','group']).pulse.unique().apply(list).to_dict()=={
        ('depleted','X'):[.015],('equal','A'):[.03],('equal','X'):[.03]}
    sim.read_archive()
    baseline = d[d.simulation.eq('equal') & d.arm.isin(['full','ref_poly'])]
    for row in baseline.to_dict(orient='records'):
        row['start0']=str(row['start0'])
        sim.validate_archived(row)
    assert len(baseline)==6144
    d.sort_values(KEY).to_csv(OUT/'all-block-results.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
    return d,len(baseline)


def estimates(x,a,pulse_ratio):
    nx,cx,tx,hx,tpx,fpx,*_ = x.T
    na,ca,ta,ha,tpa,fpa,*_ = a.T
    rc=(cx/nx)/(ca/na)
    rt=(tx/nx)/(ta/na)
    rh=(hx/nx)/(ha/na)
    sensitivity_x=tpx/tx
    sensitivity_a=tpa/ta
    fpr_x=fpx/(nx-tx)
    fpr_a=fpa/(na-ta)
    pooled_truth=(tx+ta)/(nx+na)
    std=(pooled_truth*sensitivity_x+(1-pooled_truth)*fpr_x)/(pooled_truth*sensitivity_a+(1-pooled_truth)*fpr_a)
    assert np.allclose(cx/nx,(tx/nx)*sensitivity_x+(1-tx/nx)*fpr_x)
    assert np.allclose(ca/na,(ta/na)*sensitivity_a+(1-ta/na)*fpr_a)
    return np.column_stack((rc,rt,rh,rc-rt,abs(rc-rt),rc-rh,abs(rc-rh),rc-pulse_ratio,
                            abs(rc-pulse_ratio),sensitivity_x,sensitivity_a,fpr_x,fpr_a,tpx/cx,tpa/ca,
                            cx/nx,ca/na,tx/nx,ta/na,hx/nx,ha/na,tpx/nx,tpa/na,fpx/nx,fpa/na,std))


def interval(draws):
    return tuple(np.quantile(draws,[.025,.975]))


def output_row(labels,point,values):
    lo,hi=interval(values)
    return dict(**labels,estimate=point,lo=lo,hi=hi)


def summarize(d):
    # Reuse exactly the earlier bootstrap draw sequence, with zero-based rows.
    loci={g:sorted(set(zip(p.chrom,p.start0))) for g,p in d.groupby('group')}
    assert all(len(x)==48 for x in loci.values())
    rng=np.random.default_rng(619833)
    draws={g:rng.integers(0,48,(4000,48)) for g in loci}
    results,components,paired,scenario_effects,site_counts=[],[],[],[],[]
    primary=d[(d.specimen!='Altai')|(d.pedigree=='half_siblings')].copy()
    primary['specimen']='pooled_three'
    primary['pedigree']='Altai_half_siblings'
    d=pd.concat((d,primary),ignore_index=True)
    store={}
    comparison=[('ref_poly','full'),('full_intersect_ref','full'),('full_intersect_ref','ref_poly'),
                ('full_drop_hom','full'),('full_drop_het','full'),('full_drop_both','full'),
                ('ref_add_hom','ref_poly'),('ref_add_het','ref_poly'),('ref_add_both','ref_poly'),
                ('catalog1008','full'),('catalog1008','ref_poly'),
                ('full_intersect_catalog1008','full'),('full_intersect_catalog1008','catalog1008'),
                ('catalog1008_add_hom','catalog1008')]
    for scenario,pulse_ratio in (('equal',1.),('depleted',.5)):
        design=d[(d.group=='A')|d.simulation.eq(scenario)] if scenario=='depleted' else d[d.simulation.eq('equal')]
        for (sp,ped,arm),rows in design.groupby(['specimen','pedigree','arm']):
            cubes={}
            for g,grp in rows.groupby('group'):
                cube=grp.groupby(LOCI)[COUNTS].sum().reindex(pd.MultiIndex.from_tuples(loci[g])).to_numpy()
                assert not np.isnan(cube).any()
                totals=cube.sum(axis=0)
                cubes[g]=np.vstack((totals,cube[draws[g]].sum(axis=1)))
                component=dict(scenario=scenario,specimen=sp,pedigree=ped,arm=arm,group=g)
                for field,value in zip(COUNTS,totals):
                    component[field]=float(value) if field=='true_haploid_equiv_bp' else int(value)
                component['false_negative_bp']=component['true_union_bp']-component['true_positive_bp']
                component['true_negative_bp']=component['core_bp']-component['true_union_bp']-component['false_positive_bp']
                components.append(component)
                if arm in ('full','catalog1008'):
                    cols=['full_only','reference_only','fossil_private_hom','fossil_private_het',
                          'modern_fixed_derived_fossil_00','modern_fixed_derived_fossil_01','reference_sites']
                    if arm=='catalog1008':
                        cols+=['catalog1008_sites','catalog1008_private_hom','catalog1008_private_het',
                               'full_only_vs_catalog1008','catalog1008_only_vs_full']
                    site_counts.append(dict(scenario=scenario,specimen=sp,pedigree=ped,group=g,arm=arm,
                                            **grp[cols].sum().to_dict()))
            est=estimates(cubes['X'],cubes['A'],pulse_ratio)
            store[scenario,sp,ped,arm]=est
            row=dict(scenario=scenario,specimen=sp,pedigree=ped,arm=arm,imposed_copy_XA=pulse_ratio,
                     A_bp=int(cubes['A'][0,0]),X_bp=int(cubes['X'][0,0]))
            for i,m in enumerate(METRICS):
                row[m]=est[0,i]
                row[m+'_lo'],row[m+'_hi']=interval(est[1:,i])
            results.append(row)
        for sp,ped in sorted(SPECIMENS|{('pooled_three','Altai_half_siblings')}):
            for arm,control in comparison:
                diff=store[scenario,sp,ped,arm]-store[scenario,sp,ped,control]
                for m in ['called_XA','signed_error_diploid','absolute_error_diploid','absolute_error_copy','absolute_error_pulse',
                          'X_sensitivity','A_sensitivity','X_FPR','A_FPR','X_precision','A_precision','X_TP_per_core',
                          'A_TP_per_core','X_FP_per_core','A_FP_per_core']:
                    i=METRICS.index(m)
                    paired.append(output_row(dict(scenario=scenario,specimen=sp,pedigree=ped,arm=arm,
                                                  control=control,metric=m),diff[0,i],diff[1:,i]))
    for sc,sp,ped,arm in store:
        if sc!='depleted':
            continue
        delta=store[sc,sp,ped,arm]-store['equal',sp,ped,arm]
        for m in ('called_XA','diploid_XA','copy_XA','signed_error_diploid'):
            i=METRICS.index(m)
            scenario_effects.append(output_row(dict(specimen=sp,pedigree=ped,arm=arm,metric=m,
                                  contrast='depleted_minus_equal'),delta[0,i],delta[1:,i]))
    for name,rows in [('summary',results),('components',components),('paired-contrasts',paired),
                      ('pulse-response',scenario_effects),('site-counts',site_counts)]:
        pd.DataFrame(rows).to_csv(OUT/(name+'.tsv'),sep='\t',index=False)
    summary=pd.DataFrame(results)
    saved=pd.read_csv(sim.BASE/'followup/omni-joint823-8/neutral-beagle-summary.tsv',sep='\t')
    for r in saved[saved.arm.isin(['full_WGS','matched_WGS'])].itertuples():
        arm={'full_WGS':'full','matched_WGS':'ref_poly'}[r.arm]
        cur=summary[(summary.arm==arm)&(summary.specimen==r.specimen)&(summary.pedigree==r.pedigree)&(summary.scenario=='equal')].iloc[0]
        for new,old in (('called_XA','called_XA'),('diploid_XA','actual_footprint_XA'),('copy_XA','actual_copy_XA'),
                        ('X_sensitivity','X_sens'),('A_sensitivity','A_sens'),('X_FPR','X_FPR'),('A_FPR','A_FPR')):
            for suffix in ('','_lo','_hi'):
                assert np.isclose(cur[new+suffix],getattr(r,old+suffix),rtol=2e-13,atol=1e-15)
    import replicates
    replicates.run(d,loci,draws,OUT)
    return summary


def native_lods():
    tool=sim.BASE/'genomes/build/src/gt_lods'
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'genotypes'
        rows=[]
        observed=[(2,0),(1,0),(0,2),(1,2),(2,1)]
        with path.open('w') as f:
            f.write('\t'.join(['chrom','pos','ref','alt','archaic']+[f'sim{i}' for i in range(sim.N)])+'\n')
            for j,(fos,modern) in enumerate(observed,1):
                f.write('\t'.join(['1',str(j),'A','C',str(fos)]+[str(modern)]*sim.N)+'\n')
        text=subprocess.check_output([str(tool),'-g',str(path),'--include-zeros','--include-ninfs'],text=True)
        for row,(f,m) in zip(csv.DictReader(text.splitlines(),delimiter='\t'),observed,strict=True):
            lod=float(row[str(m)])
            expected=0.0 if f==1 else np.log10(.01/(1-.01*(1-.01)))
            if m==1:
                expected=np.log10(1/(1-.01*(1-.01)))
            assert np.isclose(lod,expected,atol=.000005)
            rows.append(dict(fossil_dosage=f,focal_dosage_each=m,n_focal=sim.N,native_lod=lod,analytic_lod=expected))
        pd.DataFrame(rows).to_csv(OUT/'native-private-lods.tsv',sep='\t',index=False)


def main():
    native_lods()
    d,n=read_checked()
    summary=summarize(d)
    def sha(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()
    sources=[sim.BASE/'followup/neutral_beagle.py',sim.BASE/'neutral/simulate_wgs.py',sim.BASE/'neutral/blocks.tsv',
             sim.ARCHIVE,sim.BINARY,sim.BASE/'genomes/build/src/gt_lods']
    status=dict(unique_block_replicates=1152,rows=len(d),archived_seed_arm_checks=n,resampled_physical_windows_per_group=48,
                replicates_each=8,bootstrap_draws=4000,bootstrap_seed=619833,
                msprime=msprime.__version__,tskit=tskit.__version__,numpy=np.__version__,pandas=pd.__version__,python=platform.python_version(),
                IBDmix_commit=subprocess.check_output(['git','-C',str(sim.BASE/'genomes/IBDmix'),'rev-parse','HEAD'],text=True).strip(),
                source_sha256={str(p.relative_to(sim.BASE)):sha(p) for p in sources},
                rows_sha256=sha(OUT/'all-block-results.tsv.gz'))
    (OUT/'validation.json').write_text(json.dumps(status,indent=2)+'\n')
    print(json.dumps(status,indent=2))
    print(summary[(summary.specimen=='pooled_three') & summary.arm.isin(['full','ref_poly','catalog1008'])][
          ['scenario','arm','called_XA','diploid_XA','copy_XA','signed_error_diploid','absolute_error_diploid']].to_string(index=False))


if __name__=='__main__':
    main()
