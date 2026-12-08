from pathlib import Path
import pandas as pd
from design import OUT,SPEC
def format_interval(row,point):
    return f"{row[point]:.3f} [{row.lo:.3f}, {row.hi:.3f}]"
def main():
    ratios=pd.read_csv(OUT/'ratios.tsv',sep='\t').query('coverage=="shared_bp"').set_index(['specimen','cutoff','arm'])
    changes=pd.read_csv(OUT/'paired-contrasts.tsv',sep='\t').query('coverage=="shared_bp"').set_index(['specimen','cutoff','arm','comparator'])
    spread=pd.read_csv(OUT/'draw-spread.tsv',sep='\t').query('coverage=="shared_bp"').set_index(['specimen','cutoff'])
    lines=['# Density-matched restoration results','',
           'All four draws added 92,038 sites for Altai, 89,867 for Chagyrskaya and 95,063 for Vindija. The genome-wide draw samples uniformly within each fossil. The three locally matched draws also preserve the transversion counts in every chromosome, 10 Mb window and fossil dosage class.','']
    lines.extend(['At 0.05 cM, reducing the number of restored sites moved X:A toward the transversion-only estimate in all three fossils. All 12 paired intervals comparing the four random draws with transversions include zero. All 12 comparing those draws with full restoration lie above zero. Site density can account for this shift in the observed cohort. The paired intervals show the range of residual differences compatible with these data.','',
                  'X:A measures the fraction covered by tracts shared by at least two women on X divided by that fraction on pooled autosomes. Brackets show 95% paired-window bootstrap intervals.',''])
    for cutoff,title in [('genetic','At least 0.05 cM'),('physical','At least 50 kb')]:
        lines.extend(['## '+title,'',
          '| Fossil | Full restoration | Transversions | Genome-wide random | Primary local match | Three local draws, min–max |',
          '| --- | ---: | ---: | ---: | ---: | ---: |'])
        for sp in SPEC:
            r=ratios.loc[(sp,cutoff)]
            m=spread.loc[(sp,cutoff)]
            lines.append(f"| {sp} | {r.loc['restored','XA']:.3f} | {r.loc['transversions','XA']:.3f} | {format_interval(r.loc['global1'],'XA')} | {format_interval(r.loc['local1'],'XA')} | {m.minimum:.3f}–{m.maximum:.3f} |")
        lines.extend(['','| Fossil | Genome-wide minus transversions | Local minus transversions | Genome-wide minus full | Local minus full |',
                         '| --- | ---: | ---: | ---: | ---: |'])
        for sp in SPEC:
            c=changes.loc[(sp,cutoff)]
            cols=[('global1','transversions'),('local1','transversions'),('global1','restored'),('local1','restored')]
            lines.append('| '+sp+' | '+' | '.join(format_interval(c.loc[key],'difference') for key in cols)+' |')
        lines.append('')
    lines.extend(['At 50 kb, the primary local draw falls below transversions for Altai and Chagyrskaya with paired intervals excluding zero. Both additional local draws for these fossils, and all three genome-wide count-only comparisons, have intervals that include zero.','', 'The intervals resample 16 X and 300 autosomal blocks in 10,000 paired draws. The range across the three local draws measures variation from site sampling separately. The genome-wide count-only control has one draw. Windows share the original denominator definitions, and an accompanying sensitivity analysis clips both numerators and denominators to accessible sequence.','',
                  'Input hashes and sampling details are in README.md and inputs.tsv. The underlying 10 Mb counts, ratios, and paired contrasts are in coverage-windows.tsv.gz, ratios.tsv, and paired-contrasts.tsv.'])
    (OUT/'results.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
if __name__=='__main__':main()
