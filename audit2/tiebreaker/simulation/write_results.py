"""Create the compact reader-facing results from the verified output tables."""
from pathlib import Path
import pandas as pd

OUT=Path(__file__).resolve().parent


def main():
    s=pd.read_csv(OUT/'summary.tsv',sep='\t').set_index(['scenario','specimen','pedigree','arm'])
    p=pd.read_csv(OUT/'paired-contrasts.tsv',sep='\t').set_index(['scenario','specimen','pedigree','arm','control','metric'])
    c=pd.read_csv(OUT/'components.tsv',sep='\t').set_index(['scenario','specimen','pedigree','arm','group'])
    q=pd.read_csv(OUT/'pulse-response.tsv',sep='\t').set_index(['specimen','pedigree','arm','metric'])
    rep=pd.read_csv(OUT/'replicate-error-contrasts.tsv',sep='\t').set_index(['scenario','specimen','pedigree','arm','truth'])
    sp,ped='pooled_three','Altai_half_siblings'
    def cell(sc,arm,metric='called_XA'):
        return s.loc[(sc,sp,ped,arm),metric]
    def ci(r):
        digits=5 if max(abs(r.estimate),abs(r.lo),abs(r.hi))<.01 else 3
        return f'{r.estimate:+.{digits}f} [{r.lo:+.{digits}f}, {r.hi:+.{digits}f}]'
    def ci3(r,field):
        return f'{r[field]:.3f} [{r[field+"_lo"]:.3f}, {r[field+"_hi"]:.3f}]'
    def pair(sc,arm,control,metric):
        return p.loc[(sc,sp,ped,arm,control,metric)]
    def dec(value):
        return f'{value:.3f}'
    def p1(value):
        return f'{100*value:.1f}%'
    def tab(out,head,rows):
        out.extend(['| '+' | '.join(head)+' |','| '+' | '.join(['---']*len(head))+' |'])
        out.extend('| '+' | '.join(map(str,row))+' |' for row in rows)
        out.append('')
    out=['# Which site set recovers known X-to-autosome ancestry?', '']
    for sc,label in [('equal','Equal input pulse'),('depleted','Half-sized X pulse')]:
        f=s.loc[(sc,sp,ped,'full')]
        rr=s.loc[(sc,sp,ped,'ref_poly')]
        wr=s.loc[(sc,sp,ped,'catalog1008')]
        contrast=pair(sc,'ref_poly','full','absolute_error_diploid')
        out.append(f'**{label}.** Across the three simulated fossils, the realized diploid X:A footprint was '
                   f'{f.diploid_XA:.3f} and copy truth was {f.copy_XA:.3f}. Full WGS called {f.called_XA:.3f}, '
                   f'the 258-person catalogue called {rr.called_XA:.3f}, and the 1,008-person catalogue called '
                   f'{wr.called_XA:.3f}. The 258-person filter changed absolute error versus diploid truth by '
                   f'{ci(contrast)} (95% paired window interval).')
        if contrast.lo>0:
            out.append('The paired interval favors full WGS for recovery of the pooled diploid footprint.')
        elif contrast.hi<0:
            out.append('The paired interval favors the 258-person catalogue for recovery of the pooled diploid footprint.')
        else:
            out.append('The paired interval crosses zero, leaving the relative accuracy of these two estimates unresolved in this scenario.')
        out.append('')
    out.extend(['## Recovery against each fossil’s realized truth','',
                'The last column is the 258-person absolute error minus full-WGS absolute error against the realized diploid footprint. '
                'Negative values favor restriction. The outbred Altai row is a matched pedigree control and is excluded from the pooled result.',''])
    rows=[]
    names=[('Altai','half_siblings','Altai, half siblings'),('Altai','unrelated','Altai, outbred'),
           ('Chagyrskaya','unrelated','Chagyrskaya'),('Vindija','unrelated','Vindija'),(sp,ped,'Three fossils pooled')]
    for sc,label in [('equal','1'),('depleted','0.5')]:
        for name,pedigree,display in names:
            f=s.loc[(sc,name,pedigree,'full')]
            rr=s.loc[(sc,name,pedigree,'ref_poly')]
            wr=s.loc[(sc,name,pedigree,'catalog1008')]
            delta=p.loc[(sc,name,pedigree,'ref_poly','full','absolute_error_diploid')]
            rows.append([label,display,dec(f.copy_XA),dec(f.diploid_XA),dec(f.called_XA),dec(rr.called_XA),dec(wr.called_XA),ci(delta)])
    tab(out,['Input copy X:A','Fossil','True copy','True diploid','Full','258','1,008','Δ absolute error [95%]'],rows)
    out.extend(['The choice of truth target changes the error. These pooled values subtract each target from the corresponding called ratio.',''])
    rows=[]
    for sc,label in [('equal','Equal'),('depleted','Half X')]:
        for arm,display in [('full','Full'),('ref_poly','258'),('catalog1008','1,008')]:
            r=s.loc[(sc,sp,ped,arm)]
            rows.append([label,display,f'{r.signed_error_diploid:+.3f}',f'{r.signed_error_copy:+.3f}',f'{r.signed_error_pulse:+.3f}'])
    tab(out,['Input pulse','Sites','Error vs diploid','Error vs copy','Error vs imposed pulse ratio'],rows)
    out.extend(['## What the private sites contribute','',
                'A homozygous fossil difference absent from all focal and reference women gives every focal woman −1.99568 LOD. '
                'At a heterozygous fossil difference the native likelihood contribution is zero. Changes to zero-score rows can affect the '
                'next-row coordinate used at a tract boundary. Each row below changes only the stated eligibility rule. Values pool the three fossils.',''])
    rows=[]
    for arm,display in [('full','Full WGS'),('full_drop_hom','Full minus private 1/1'),('full_drop_het','Full minus private 0/1'),
                        ('full_drop_both','Full minus both'),('ref_poly','258-person catalogue'),('ref_add_hom','258 plus private 1/1'),
                        ('ref_add_het','258 plus private 0/1'),('ref_add_both','258 plus both'),
                        ('full_intersect_ref','Full ∩ 258'),('catalog1008','1,008-person catalogue'),
                        ('full_intersect_catalog1008','Full ∩ 1,008'),('catalog1008_add_hom','1,008 plus private 1/1')]:
        rows.append([display]+[ci3(s.loc[(sc,sp,ped,arm)],'called_XA') for sc in ('equal','depleted')])
    tab(out,['Site set','Equal pulse, called X:A [95%]','Half X pulse, called X:A [95%]'],rows)
    for sc,label in [('equal','Equal'),('depleted','Half X')]:
        ctx=pair(sc,'ref_poly','full','called_XA')
        hom=pair(sc,'full_drop_hom','full','called_XA')
        het=pair(sc,'full_drop_het','full','called_XA')
        add=pair(sc,'ref_add_hom','ref_poly','called_XA')
        out.extend([f'**{label} pulse.** The full-to-258 shift was {ci(ctx)}. Removing only private homozygotes from full shifted the ratio by '
                    f'{ci(hom)}, and removing only private heterozygotes shifted it by {ci(het)}. Restoring only private homozygotes to the '
                    f'258-person set shifted the ratio by {ci(add)}. These interventions use different starting marker sets.',''])
    out.extend(['## True and false coverage','',
                'TP and FP are megabases summed across the three modeled fossils, which share genealogies. '
                'Sensitivity is TP divided by true footprint bp. FPR is FP divided by all non-footprint bp. Total analyzed sequence covers '
                '2,073.6 Mb per compartment when pooling fossils. The detailed table includes FN and TN.',''])
    rows=[]
    for sc,case in [('equal','Equal'),('depleted','Half X')]:
        for arm,display in [('full','Full'),('full_drop_hom','Full − hom'),('full_drop_het','Full − het'),('ref_poly','258'),('catalog1008','1,008'),('ref_add_hom','258 + hom')]:
            sr=s.loc[(sc,sp,ped,arm)]
            x=c.loc[(sc,sp,ped,arm,'X')]
            a=c.loc[(sc,sp,ped,arm,'A')]
            rows.append([case,display,f'{x.true_positive_bp/1e6:.2f} / {x.false_positive_bp/1e6:.2f}',
                         f'{a.true_positive_bp/1e6:.2f} / {a.false_positive_bp/1e6:.2f}',
                         f'{p1(sr.X_sensitivity)} / {p1(sr.A_sensitivity)}',f'{p1(sr.X_FPR)} / {p1(sr.A_FPR)}'])
    tab(out,['Pulse','Sites','X TP / FP (Mb)','A TP / FP (Mb)','Sensitivity X / A','FPR X / A'],rows)
    rr=s.loc[('depleted',sp,ped,'ref_poly')]
    ff=s.loc[('depleted',sp,ped,'full')]
    out.extend([f'Under the half-X pulse, false positives made up {p1(1-rr.X_precision)} of called X bp and {p1(1-rr.A_precision)} '
                f'of called autosomal bp for the 258-person catalogue. The corresponding full-WGS shares were '
                f'{p1(1-ff.X_precision)} and {p1(1-ff.A_precision)}. The catalogue ratio is therefore strongly influenced by coverage '
                f'outside introgressed sequence in both compartments.',''])
    out.extend(['## Response to genuine X depletion','',
                'The input X pulse fell from 3% to 1.5% with identical autosomal data. Each entry is the depleted scenario minus the equal '
                'scenario. The bootstrap holds the physical windows, seeds and specimen grouping together across scenarios.',''])
    rows=[['Realized diploid footprint',ci(q.loc[(sp,ped,'full','diploid_XA')])],['Realized copy truth',ci(q.loc[(sp,ped,'full','copy_XA')])]]
    for arm,display in [('full','Full calls'),('ref_poly','258-person calls'),('catalog1008','1,008-person calls'),
                        ('ref_add_hom','258 plus private 1/1 calls')]:
        rows.append([display,ci(q.loc[(sp,ped,arm,'called_XA')])])
    tab(out,['Estimator','Change in X:A [95%]'],rows)
    out.extend(['## Accuracy across eight repeated 96-window experiments','',
                'Each replicate gets its own realized diploid target before calculating absolute error. The final column counts repeats in which '
                'the restricted catalogue had smaller absolute error than full. Intervals for the mean error difference use physical-window '
                'bootstrap draws that keep all eight repeats.',''])
    rows=[]
    for sc,case in [('equal','Equal'),('depleted','Half X')]:
        for arm,display in [('ref_poly','258'),('catalog1008','1,008')]:
            r=rep.loc[(sc,sp,ped,arm,'diploid')]
            rows.append([case,display,dec(r.mean_absolute_error),dec(r.control_mean_absolute_error),
                         f'{r.difference:+.3f} [{r.lo:+.3f}, {r.hi:+.3f}]',f'{int(r.favored_in_replicates)} / 8'])
    tab(out,['Pulse','Catalogue','Catalogue mean error','Full mean error','Difference [95%]','Catalogue closer'],rows)
    out.extend(['This experiment tests whether a caller recovers a known X deficit under the specified demography and ascertainment. '
                'The imposed X pulse represents a depleted starting fraction. Distinguishing faster-X selection, mating patterns and other causes '
                'of a real historical difference requires evidence beyond these two parameter settings. '
                'The deposited human marker catalogue can contain sites monomorphic among the 258 selected reference women. '
                'The independent 1,008-person discovery proxy gives a sensitivity check on that sampling assumption.','',
                'All 6,144 archived neutral full and matched rows were checked per window, seed and fossil against 11 fields. '
                'The original neutral point estimates and bootstrap limits were independently reproduced for calls, diploid and copy truth, '
                'sensitivity and FPR. Exact inputs, native LOD checks, component counts and code are listed in [Methods](methods.md).',''])
    (OUT/'results.md').write_text('\n'.join(out),encoding='utf-8')


if __name__=='__main__':
    main()
