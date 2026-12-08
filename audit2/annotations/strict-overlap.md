# What Table S1 requires of overlapping annotations

**Seventy-three of 312 hg19 annotation combinations can satisfy all four published ratios in all three Neanderthals on the long-block X masks, allowing rounding to two decimals.** At the printed centers, 70 can. The earlier single-component bound admitted 75. The stronger test rules out two additional definitions. The remaining definitions require enrichment at overlaps despite depletion in the union. The tables alone do not say how much enrichment the actual tracts carried. [Platt et al., Table 2 and supplement p. 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC13345703/#SD1)

## Results on the 75 previously passing combinations

| Long-block X background | Excess-membership ratio >1×, favorable rounding | >2×, printed centers | >2×, favorable rounding | Lowest rounding-favorable ratio | Rounded seven-cell solutions | Solutions requiring >2× on distinct overlap bases |
|---|---:|---:|---:|---:|---:|---:|
| Altai | 75/75 | 75/75 | 73/75 | 1.9656 | 73/75 | 59/73 |
| Vindija | 75/75 | 75/75 | 75/75 | 3.0113 | 73/75 | 65/73 |
| Chagyrskaya | 75/75 | 75/75 | 75/75 | 3.0217 | 73/75 | 71/73 |

The identity columns apply the printed marginal and union values to all 75 candidates, including two with impossible joint compositions. Among the remaining 73, favorable rounding requires >2× excess-membership enrichment in 71 Altai, 73 Vindija and 73 Chagyrskaya cases. All 73 require >1× enrichment of **distinct** bases carrying at least two annotations in each specimen. Across all three specimens together, two designs can keep enrichment on distinct overlap bases ≤2×. They use GENCODE v19 or RefSeq exons including UTRs in coding transcripts, ENCODE v2 ChIP clusters, and the union of strong enhancer states in nine Broad cell lines.

For the GENCODE example, the sharp rounded lower limits on distinct-overlap enrichment are 1.0146× (Altai), 1.7864× (Vindija) and 1.8888× (Chagyrskaya). The same design requires at least 1.9656×, 3.0113× and 3.0217× on excess memberships. Triple annotation explains how both statements can hold. A 1× or 2× ceiling is a biological hypothesis. Values above either ceiling are arithmetically admissible.

## All 312 combinations and the second mask rule

| Long-block X background | Excess ratio >1×, favorable rounding | >2×, printed centers | >2×, favorable rounding | Seven-cell solutions at centers | Seven-cell solutions with rounding |
|---|---:|---:|---:|---:|---:|
| Altai | 312/312 | 289/312 | 286/312 | 174/312 | 182/312 |
| Vindija | 312/312 | 312/312 | 312/312 | 78/312 | 83/312 |
| Chagyrskaya | 312/312 | 312/312 | 312/312 | 73/312 | 78/312 |

Single-specimen counts allow a design to pass in one fossil and fail in another. Jointly across all three, 73/312 pass with rounding on long-block backgrounds, versus 74/312 on all-BED backgrounds. The corresponding printed-center counts are 70 and 67. If the *original* 75 track combinations are held fixed, 71/75 are feasible on all-BED backgrounds with rounding. The source TSVs give separate results for the original 75, the 76 meeting the all-BED single-component bound, and the full 312.

The two additional failures on long-block backgrounds use GENCODE v19 coding sequence or RefSeq coding sequence, Factorbook motif positions and FANTOM5 permissive enhancer spans. These coding sequences and enhancers are disjoint on the backgrounds. The foreground union must therefore contain their **sum**. Even with favorable rounding, the GENCODE combination requires a union ratio of at least 0.6086, 0.6494 and 0.6127 in Altai, Vindija and Chagyrskaya, exceeding the respective printed upper boundaries of 0.595, 0.565 and 0.535. The feature files and “Combined” operation used by the authors remain unidentified. [Harris et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10841429/) · [Platt et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13345703/)

## Identity and feasible overlap classes

Take the common masked X background and common per-tract weighting specified in the original audit. Denote the accessible base counts in the three features by $b_E,b_T,b_H$, their union by $U$, their printed ratios by $r_E,r_T,r_H$, and the union ratio by $r_U$. Let $D=b_E+b_T+b_H-U$, $\Delta=D/U$, and $\bar r=\sum_j b_jr_j/\sum_j b_j$. Then the required enrichment of annotation memberships beyond the first is

$$R_{\rm excess}=\frac{\sum_j b_jr_j-U r_U}{D}=\bar r+\frac{\bar r-r_U}{\Delta}.$$

A base belonging to exactly two features supplies one excess membership. A base in all three supplies two. Distinct multiply annotated bases count each such base once. Each component separately lies inside the union even when the other components have positive ratios. The earlier containment test uses that property and requires no assumption that other enrichments equal zero.

For the most favorable lower limit, replace each component ratio by its printed value minus 0.005 and the union ratio by its printed value plus 0.005. The upper limit reverses these choices. We also optimized both measures jointly over the observed overlap classes. The reported rounded extrema are limiting values for the rounding intervals. No classification at 1× or 2× depends on a boundary tie.

We intersected each mask with all seven nonempty annotation patterns and counted the unannotated background separately. A class with zero background has zero foreground mass. For each present class, the unknown is a nonnegative foreground mass under common tract weights. Its projections onto the three marginals and the union must match the figures or their rounding intervals. The unannotated class absorbs the remaining mass. These are exact feasibility statements for abstract annotation composition. The actual tract coordinates, lengths, weights and original feature sets are needed to test whether real contiguous AMHIRs have these compositions.

## Verification and outputs

Rebuilding the overlap classes reproduced all 7,488 earlier feature and union counts across 1,872 rows. Each feasible case has a rational foreground witness, and each infeasible case has an exact inequality contradiction certificate. Rational primal and dual objectives verified all reported sharp minima and maxima. An independent analytical check reproduced every one of the 3,744 classifications. The exact-support check distinguishes the 1,746 rows where all seven cells are populated from 126 with disjoint exon and enhancer classes.

```
python overlap_atoms.py
python overlap_identity.py
python verify_overlap_identity.py
```

`strict-overlap-summary.tsv` gives specimen counts, and `strict-overlap-joint.tsv` gives simultaneous counts. `strict-overlap-grid.tsv` gives the two overlap measures and rounding bounds by design. `seven-cell-counts.tsv` holds the actual accessible overlap bases. `strict-overlap-certificates.tsv` gives rational witnesses in units of $200$ times accessible-background bp times the foreground fraction. Infeasible rows instead carry the eight nonnegative inequality multipliers, ordered as the four negated lower bounds (exon, TFBS, enhancer, union) followed by the four upper bounds in the same order.
