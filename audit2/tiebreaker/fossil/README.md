# Genome-wide Neanderthal-derived SNP candidates

Each `chr{chromosome}.{specimen}.npz` contains eligible alternate genotypes observed directly in the original MPI VCF. Its matching JSON is the completion marker and records its SHA-256, the source sample name, input size and counts after each filter. The specimens are AltaiNea (Denisova 5), Chagyrskaya-Phalanx (Chagyrskaya 8) and Vindija33.19. The scope is the 22 autosomes and chromosome X. These are fossil candidates. A separate step must establish the modern cohort genotypes before adding any position to the caller input.

| Array | Meaning |
|---|---|
| pos19, pos38 | One-based GRCh37 and GRCh38 primary chromosome coordinates. Rows are sorted in ascending GRCh37 position. |
| ref, alt | One-byte ASCII alleles on the forward GRCh37 strand. |
| dosage | 1 for a heterozygous fossil, 2 for a homozygous alternate fossil. |
| dp, gq | Sample-level FORMAT/DP and FORMAT/GQ from the original VCF. GQ is stored as float32. |
| strict | Official 1000 Genomes Phase 3 GRCh37 strict accessibility pass at this base. |
| fossil_open | The base is outside every interval in the specimen’s published Platt exclusion BED. |
| transversion | Purine-to-pyrimidine or pyrimidine-to-purine substitution. |
| reverse | The same-chromosome reciprocal lift changes strand. GRCh38 REF equals the complement of GRCh37 REF on these rows. |
| ancestral | Uppercase, high-confidence six-primate EPO ancestral base on GRCh37, matching the fossil record REF. |
| chimp_uppercase | The matching SGDP chimp alignment base was uppercase. Both cases count as agreement with EPO and REF. |

Use `strict & fossil_open` for the added-site comparison. Intersect the modern GRCh38 0/0 calls with `pos38` before counting an eligible added site. For an explicit REF check, complement `ref` where `reverse` is true. Use the original study’s inter-PAR X window where specified by the paired analysis. These files retain the full X chromosome and both mask flags. They do not change the denominator or remove markers from the existing caller input.

## Genotype evidence

The original MPI all-sites VCFs were read sequentially, including invariant rows. Exact diploid 0/1, 1/0 and 1/1 genotypes (phased or unphased) were eligible at SNPs with a single distinct A/C/G/T alternate and FILTER “.” or PASS. The audit requires FORMAT/DP from 10 through 65,535 (the uint16 storage limit) and FORMAT/GQ ≥30. The source files provide DP as depth and GQ as genotype quality. These cutoffs are analysis choices, not inferred properties of missing genotype rows. Every position duplicated anywhere in the original VCF was excluded using the audited compact-table duplicate flag. Every remaining REF, ALT and dosage was independently matched to that table. The six original 1-Mb pilot VCFs on chr22 and X provide a separate, exhaustive comparison of retained genotypes, DP and GQ before duplicate removal. The atomic per-product marker reports its count. Original specimen URLs and archive sizes appear in the MPI input inventory. [MPI source inventory](../../genomes/archaic_files.tsv) · [Platt et al.](https://doi.org/10.1126/science.aea6774)

## Ancestral state and reference orientation

In Ensembl Compara 59 six-primate EPO, uppercase A/C/G/T means the inferred ancestor agrees with the sister sequence and the deeper ancestral sequence. Every candidate requires an uppercase ancestral call equal to REF and a matching unambiguous base in the local SGDP chimp alignment after uppercasing. Lowercase EPO calls are excluded. The archive was obtained from the 1000 Genomes Phase 1 supporting collection and matched its S3 MD5 `9cb815a399a305371e4543398b31f011`. The SGDP source FASTA index is used directly at GRCh37 positions. [IGSR EPO confidence definitions](https://1000genomes.s3.amazonaws.com/phase1/analysis_results/supporting/ancestral_alignments/human_ancestor_GRCh37_e59.README) · [SGDP](https://www.simonsfoundation.org/simons-genome-diversity-project/)

Every retained variant independently matches the local GRCh37 FASTA and the primary UCSC hg38 chromosome sequence after orienting the latter onto GRCh37. Each source position must map to exactly one chain block across *all* target contigs in the forward lift and exactly one in the reverse lift, with the original coordinate, chromosome and strand recovered. Each chromosome also includes direct checks with pyliftover, including reverse-strand and rejected examples when present. GRCh38 chromosome downloads are checked against the official UCSC MD5 list. [UCSC hg38 chromosome sequences and MD5](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/) · [Forward chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz) · [Reverse chain](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz)

## Accessibility

The official Phase 3 strict mask requires aggregate coverage in the published depth band, no more than 0.1% of reads with mapping quality zero and average mapping quality of at least 56. The 20140520 per-autosome and 20141020 X strict FASTAs have GRCh37 headers. Only P passes. The 20140520 autosome-only BED cannot supply an X classification. The 20141020 chrX FASTA contains 108,710,414 passing bases within the half-open GRCh37 X interval [2,699,520, 154,931,043). `strict-mask-verification.tsv` compares the official whole-genome BED with every base of each per-chromosome FASTA. Treating the distributed intervals as ordinary BED changes 8,295,680 bases, including 519,746 on X. Subtracting one from both published endpoints yields exact agreement at every base of all 23 chromosomes. The candidate arrays use the per-base FASTA directly. Platt’s hg19 specimen BEDs are zero-based, half-open exclusions incorporating the original minimal fossil callability filters and other study exclusions. A one-base interval at a VCF position `p` therefore uses genomic index `p-1`. [IGSR strict-mask definition](https://1000genomes.s3.amazonaws.com/release/20130502/supporting/accessible_genome_masks/README.accessible_genome_mask.20140520) · [Whole-genome strict BED](https://1000genomes.s3.amazonaws.com/release/20130502/supporting/accessible_genome_masks/20141020.strict_mask.whole_genome.bed) · [Platt BED archive](https://doi.org/10.5281/zenodo.17944925)

## Reproduction

On Windows x86-64 with AVX2, Python, NumPy, pandas, psutil, requests and ISA-L (`isal`), build the position scanner with `g++ -O3 -mavx2 -std=c++14 -shared -static-libstdc++ -static-libgcc locate.cpp -o locate.dll`. Run `python resources.py`, `python resources.py refs`, `python scan.py`, `python assemble.py`, then `python verify.py` in this directory. The scanner uses the current directory’s relative research inputs and writes raw QC-passing candidates to `raw`. The assembler stores the high-confidence polarized files and both mask flags. `verify.py` writes genome-wide counts and the completion manifest only after re-reading all 69 archives and checking their hashes.

