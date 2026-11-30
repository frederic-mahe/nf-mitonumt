# Acceptance tests (real data, never in CI)

Checks of the whole pipeline against real datasets, run by hand on a
workstation that holds the data. The data stay outside the repository;
F192 is private until publication and never enters it, nor any file
derived from it.

| Dataset | Expected | Milestone |
|---|---|---|
| F192 (ONT R10.4.1, private) | the v3 mitogenome, 15,783 bp | M1 |
| ERR8136047 (*D. kohli*, Illumina WGS) | the *kohli* guide, 15,660 bp | M2 |
| SRR31046669 (*D. orientalis*, PacBio CLR) | the scaffold-1 33.42 Mb copy | M2 |

`acceptance.bats` holds one test per dataset. Each runs the whole
pipeline and compares the mitogenome with its reference
(`compare.py`: minimap2 against the doubled reference); a test skips
unless its data are given. The settings and the pass criteria are listed
at the top of `acceptance.bats`; besides the identity to the reference,
the 13 protein-coding genes must be found and none split (*kohli*, and
*orientalis* when its short reads are given; reported only for F192). Example (prebuilt conda environments):

```bash
NFM_ACC_ENGINE=conda NFM_MITOS_REFDATA=/path/refseq89m \
NFM_KOHLI_R1=/data/ERR8136047_1.fastq.gz NFM_KOHLI_R2=/data/ERR8136047_2.fastq.gz \
NFM_KOHLI_GUIDE=/data/Dorylus_kohli_ERR8136047_mito.fa \
bats tests/acceptance/acceptance.bats
```

Results on 2026-11-29 (criteria proposed the same night):

| Dataset | Result |
|---|---|
| F192 | 15,753 bp; vs v3 no mismatch, 2 deletions (30 bp) at the two hand-curated sites (DECISIONS.md D25) |
| ERR8136047, first 1 M pairs | 15,626 bp (GetOrganelle scaffold); gap-compressed identity 0.9994 to the guide |
| ERR8136047, all 176 M pairs (2026-11-30, with ASM-09) | 15,700 bp (MEGAHIT contig), 0 mismatches, 2 indels (198 bp, control-region ends); gap-compressed identity 0.9999; passes (14,841 bp, failing, before ASM-09) |
| SRR31046669, all subreads | 16,004 bp (Flye, circular, unpolished, D26); gap-compressed identity 0.9874 to the GenBank copy |
| SRR31046669 + SRR31149479 (all BGISEQ pairs, short-read polishing, POL-09; 2026-11-30) | 16,006 bp, circular, 13 PCGs none split (nad1 whole, split without short reads); gap-compressed identity 0.9924 to the GenBank copy (77 mismatches, 37 indels) |
