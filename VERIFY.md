# Verifying the audit

Download the GitHub source archive or clone the repository, then run these commands from its top-level directory.

## Empirical and simulated X:A estimates

```sh
python verify_report.py
```

This check uses only the Python standard library. It sums the covered and accessible base pairs across the 10 Mb windows, separately for X and the pooled autosomes. It checks the resulting numerator, denominator and X:A for each of 84 combinations of fossil, cutoff, site set and coverage definition. It compares the results with all 36 printed cells in the density table and checks the reported comparisons against the archived paired intervals. The four draws used seeds 2026120701 through 2026120704. [Window counts](audit2/tiebreaker/density/coverage-windows.tsv.gz) · [Selection rules](audit2/tiebreaker/density/preregistered-seeds.txt) · [Bootstrap design](audit2/tiebreaker/density/README.md)

The same command recalculates the eight printed simulation estimates and the 0.418 private-homozygote add-back from the simulation block measurements. It pools the three primary fossil models, uses the half-sibling pedigree for Altai and uses the same autosomal measurements in both pulse scenarios. It also checks the SHA-256 digests of the two window datasets, density ratios and paired contrasts against the manifests produced during analysis. [Simulation methods](audit2/tiebreaker/simulation/methods.md) · [Block measurements](audit2/tiebreaker/simulation/all-block-results.tsv.gz) · [Empirical manifest](audit2/tiebreaker/density/verification.json) · [Simulation manifest](audit2/tiebreaker/simulation/validation.json)

## ESN, MSL and YRI subgroup

With NumPy and pandas installed, run

```sh
python audit2/publication/subpanel_sensitivity.py
```

This checks every 73-woman reference window used in the subgroup analysis against the full-cohort archive. It then recalculates the six comparisons and their paired 95% intervals from the 43-woman window counts, using 10,000 genomic-window draws with seed 779119. The script also checks the printed subgroup table. Its optional `--from-calls` argument takes the path to the original audit2 research input directory and regenerates the aggregate measurements from the individual tract calls and cohort manifest. [Window counts](audit2/publication/subpanel-windows.tsv.gz) · [Ratios and paired intervals](audit2/publication/subpanel-ratios.tsv)

## Tables 2 and S1

With Python 3.10 or later and the packages `numpy` and `requests` available, run

```sh
python audit2/annotations/verify_overlap_identity.py
```

The verifier reads the annotation counts and checks 3,744 point-value and rounding classifications using exact rational certificates. The bounds depend on the assumed annotation sets, common weights and interpretation of the combined annotation as a union. [Counts](audit2/annotations/seven-cell-counts.tsv) · [Certificates](audit2/annotations/strict-overlap-certificates.tsv) · [Joint results](audit2/annotations/strict-overlap-joint.tsv)

## Scope and original inputs

The archive contains the Markdown report, aggregate measurements, analysis scripts, model checks and source inventories. The commands above start from measured windows or annotation counts. Generating the measurements again from genotypes requires the source datasets, reference sequences and maps, the prepared genotype files, and the native IBDmix tools recorded in the manifests. Individual-level genotypes and native binaries are outside this archive. [Fossil files](audit2/genomes/archaic_files.tsv) · [Candidate filters and reference resources](audit2/tiebreaker/fossil/README.md) · [Modern WGS](https://registry.opendata.aws/ilmn-dragen-1kgp/) · [Deposited masks and sites](https://doi.org/10.5281/zenodo.17944925) · [IBDmix source revision](https://github.com/PrincetonUniversity/IBDmix/tree/6a9d4bc67dcaf602e65cac0fa6191e1e7a1291ef)
