# Changelog

All notable changes to nf-mitonumt are listed here. Versions follow
[semantic versioning](https://semver.org/); the format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).


## [1.1.0] - 2026-12-14

### Added

- `<sample>/<sample>.mitogenome.bed`, next to the mitogenome, whenever
  annotation is on: MITOS2's annotation with the curation corrections
  that ran (tRNA rescue, short tRNAs, rRNA ends, gene ends, in that
  order), without MITOS2's `OH_*` origin calls, with a `control_region`
  row over the longest stretch the annotation leaves empty (`CUR-09`,
  D39).
- Curation module `trna_realign`: a tRNA MITOS2 calls shorter than 60 bp
  takes tRNAscan-SE's call of the same name, else the span its own MITOS2
  covariance model finds (Infernal 1.1.5 `cmsearch`, a new pinned
  environment); one still short is flagged (`CUR-08`). Off by default.
- Curation module `gene_ends`: each protein-coding gene's start and end
  from the bait proteins aligned by miniprot 0.18 (a new pinned
  environment) with the sample's genetic code; a gene runs from the start
  codon the proteins point to, to its stop codon, or to an incomplete T /
  TA stop before the next tRNA on its strand or after the end of
  full-length proteins; frameshifted genes are left as they are
  (`CUR-07`). Off by default.

### Changed

- With `trna_realign`, the rRNA ends (`CUR-03`) read the short-tRNA BED.
- The NUMT landscape reads the final annotation, `<sample>.mitogenome.bed`
  (`NUM-03`).


## [1.0.1] - 2026-12-14

### Fixed

- The mitogenome could start inside *cox1*. The rotation was moved onto
  the *cox1* start of MITOS2 even when MITOS2 started the gene too late
  (12 codons on a *Dorylus* sample: the record began 36 bp inside the
  gene). Such a move is now refused when position 1 is a start codon,
  MITOS2's start is in the same reading frame and no stop codon lies
  between them; the header then says `refined=no` and a warning names
  the sample; start and stop codons are those of the sample's genetic
  code (`FIN-04`). MITOS2's own *cox1* feature is not corrected.


## [1.0.0] - 2026-12-13

First release. The identifiers in brackets are those of
[`SPECIFICATIONS.md`](SPECIFICATIONS.md); [`tests/COVERAGE.md`](tests/COVERAGE.md)
maps each to its tests.

### Workflow

- One samplesheet for Nanopore, PacBio CLR, PacBio HiFi and Illumina
  samples; a long-read sample may also give short reads of the same
  biosample (`SS`).
- Per-platform settings (mapping preset, polishing identity cut-off,
  assemblers, polisher, curation and NUMT modules) in
  `conf/platforms.config`; `--assemblers`, `--polisher`,
  `--mapping_preset` and `--polish_min_identity` override them for a run,
  and a value that does not suit a platform stops the run at startup
  (`PLT`).
- Strict parameters: an unknown option stops the run and suggests the
  nearest valid name (`PRM`).
- A failing sample does not stop the others; each sample gets a summary
  row saying why it has no mitogenome (`ASM-12`, `RPT-03`).

### Assembly and polishing

- Read QC and filtering: chopper for Nanopore, length only for PacBio CLR
  (`QC`).
- Recruitment of candidate mito reads with protein baits (DIAMOND;
  Hymenoptera set shipped, `assets/baits/build_baits.py` builds others),
  optional nucleotide baits, bait-density filter for CLR reads (`RCR`).
- Long-read assemblers: Flye, Raven, metaMDBG, myloasm, Canu, hifiasm,
  combined by Autocycler for Nanopore; Illumina: GetOrganelle and MEGAHIT.
  A failed assembler is left out and reported; the mito contig is chosen
  by its genes and circularity (`ASM`).
- NUMT-aware polishing: only reads aligned at or above the platform's
  identity cut-off over most of their length polish the consensus
  (Medaka for Nanopore; Racon optional); NUMT-like reads are counted, not
  used (`POL`).
- Optional short-read polishing (Polypolish, pypolca) for a long+short
  sample (`POL-08`, `POL-09`).
- Circularisation and rotation to start at *cox1*, refined on the MITOS2
  annotation (`FIN`).
- Annotation with MITOS2 and tRNAscan-SE (organellar mode); can be
  skipped (`ANN`).

### Curation and reports

- Report-only curation modules, switched per platform: homopolymer run
  lengths (on for Nanopore), tRNA rescue, rRNA ends (with ant rRNA HMMs
  shipped, `--rrna_hmms`), frame check of the protein-coding genes, and
  homopolymer resolution (`CUR`).
- Per-sample summary: length, circularity, genes found and split, read
  classes, mean and minimum depth, reads across the circle's junction,
  mito share of the reads (`RPT`).
- NUMT module, off by default (`NUM`): read classes, NUMT depth per gene
  (`landscape`); with a nuclear genome (`--nuclear_reference`), the
  genome's own mito copy and NUMTs, NUMT insertion sites from read flanks
  with molecule and Nanopore-channel controls, and the nuclear depth
  (`sites`).
- COI module, off by default (`COI`): reads spanning a primer-pair region
  (Leray's *cox1* primers shipped), assigned to the sample's haplotype or
  to references, or clustered; primer-site mismatches and copies per
  diploid genome per group.

### Reproducibility and provenance

- Every tool that takes a seed gets `--seed`; Flye runs with
  `--deterministic`; thread-dependent outputs are sorted; MEGAHIT runs on
  one thread. Reruns give byte-identical results (`RPR`).
- One pinned environment per module, for conda and for containers
  (BioContainers) (`ENV`).
- `pipeline_info/`: parameters (per-platform values included), software
  versions by step, the samples' summary, Nextflow reports (`PRV`).

### Running

- Profiles `docker`, `podman`, `apptainer`, `singularity`, `conda`;
  `slurm` and the site profiles `abims`, `genotoul`, `ifb_core`, `meso`,
  `saga` (`CLU`).
- A `demo` profile with synthetic reads from a public mitogenome
  (`DEM`), and a tool-free `-stub-run` of the whole pipeline (`STB`).
- Nextflow ≥ 25.10 (tested on 25.10.2 and the latest stable); 26.10 or
  later recommended: with the local executor, 25.10 and 26.04 may stop
  launching tasks (a Nextflow bug, D36); restart such a run with
  `-resume`.
