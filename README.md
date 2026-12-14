# nf-mitonumt

Extract, assemble, polish and annotate animal mitogenomes from
whole-genome reads (Nanopore, PacBio CLR/HiFi, Illumina), keeping
NUMT-like reads out of the consensus.

> **Status: 1.1.0.** Nanopore, PacBio CLR/HiFi and Illumina samples,
> optional short-read polishing, curation modules, a QC report, and NUMT
> and COI reports. Checked against three real datasets (Nanopore, PacBio
> CLR, Illumina: `tests/acceptance/`). Changes are listed in
> [`CHANGELOG.md`](CHANGELOG.md).


## Install

- [Nextflow](https://www.nextflow.io/) 25.10 or later (Java 17+); 26.10 or
  later recommended: with the local executor, 25.10 and 26.04 may
  occasionally stop launching tasks and wait forever with nothing
  running (a Nextflow bug); stop the run and restart it with `-resume`
- `python3` 3.10 or later where Nextflow runs (the samplesheet is checked
  there, before the run starts)
- one of Docker, Podman, Apptainer/Singularity (each step runs in its own
  pinned image), or conda/mamba (each step gets its own pinned environment)
- MITOS2 reference data (e.g. `refseq89m`, from the MITOS2 Zenodo record)
  for the annotation step

```bash
git clone https://github.com/frederic-mahe/nf-mitonumt.git
cd nf-mitonumt
nextflow run main.nf --help
```


## Demo

Synthetic Nanopore reads simulated from the *Ooceraea biroi* RefSeq
mitogenome (NC_137528.1), mixed with a nuclear-like background that carries
NUMT-like copies (~88% identity):

```bash
nextflow run main.nf -profile demo,apptainer --mitos_refdata /path/to/refseq89m
```

Results go to `demo_results/`. To check an installation without any tool:

```bash
nextflow run main.nf -profile demo -stub-run --skip_annotation
```


## Run

```bash
nextflow run main.nf -profile apptainer \
    --input samplesheet.csv --outdir results \
    --mitos_refdata /path/to/refseq89m
```

### Samplesheet

CSV or TSV:

```
sample,biosample,platform,reads_1,reads_2,genetic_code
colony1,SAMN0001,ont,reads/colony1.fastq.gz,,5
colony2,SAMN0002,pacbio_clr,reads/colony2_clr.fastq.gz,,
colony2,SAMN0002,illumina,reads/colony2_R1.fastq.gz,reads/colony2_R2.fastq.gz,
```

| Column | |
|---|---|
| `sample` | letters, digits, `_`, `.`, `-`; starts with a letter or digit |
| `biosample` | the specimen; required to combine two rows (see below) |
| `platform` | `ont`, `pacbio_clr`, `pacbio_hifi` or `illumina` |
| `reads_1` | reads (FASTQ, gzipped or not); relative paths resolve against the samplesheet's directory |
| `reads_2` | second mate of paired Illumina reads; empty otherwise |
| `genetic_code` | NCBI translation table; empty means `--genetic_code` (default 5, invertebrate mitochondrial) |

A sample normally has one row. A sample with one long-read row and one
short-read row from the **same biosample** is assembled from its long reads
and then polished with its short reads. Rows whose biosample differs are
refused unless `--force_combine` is given.

PacBio CLR reads are not used for polishing by default: the CLR draft is
published as assembled, or polished with short reads when the sample has
them (`--polisher racon` turns two Racon rounds on).

### Main options

| Option | Default | |
|---|---|---|
| `--seed` | 1 | seed given to every tool that takes one |
| `--flye_deterministic` | true | Flye `--deterministic` |
| `--skip_annotation` | false | no MITOS2 nor tRNAscan-SE (then `--mitos_refdata` is not needed) |
| `--min_read_quality`, `--min_read_length` | 10, 300 | Nanopore read filter (chopper); PacBio CLR reads are filtered on length only; no maximum length |
| `--bait_proteins` | Hymenoptera set | mitochondrial proteins used to recruit candidate reads and to find *cox1*; give your own for other taxa (`assets/baits/build_baits.py` builds one from RefSeq) |
| `--getorganelle_coverage` | 300 | mito coverage GetOrganelle aims at: it reads only as many reads as needed (deeper data split its assembly) |
| `--clip_reads` | 2,000,000 | read-clipping check, on platforms whose entry has `clip_check: true` (off by default): a seeded subsample of this many reads per file is mapped back to the draft's contigs, and the contig report gains each contig's worst fraction of clipped read ends in a 400 bp window (high: possibly a collapsed repeat); the choice is unchanged |
| `--getorganelle_db` | GetOrganelle's own | GetOrganelle database directory for Illumina samples (build it with the pipeline's GetOrganelle environment: `get_organelle_config.py -a animal_mt`; a database built with a newer BLAST cannot be read) |
| `--bait_nucleotides` | none | optional related mitogenomes (FASTA), a second recruitment bait: it catches the rRNA and control-region reads the protein bait misses; a hit counts only when ≥ 80% of the read aligns at ≥ 80% identity (`--bait_nucleotides_min_aligned_fraction`, `--bait_nucleotides_min_identity`) |
| `--polish_min_aligned_fraction` | 0.8 | a read polishes only if it aligns over this fraction of its length (and above the platform's identity cut-off) |
| `--assemblers`, `--polisher`, `--mapping_preset`, `--polish_min_identity` | per platform | override the per-platform settings of `conf/platforms.config`, for every sample of the run; the run stops at startup if the value does not suit a platform in the samplesheet (e.g. `--assemblers flye` with an Illumina sample) |
| `--publish_mode` | copy | or `link`, `symlink`, `rellink` |
| `--max_cpus`, `--max_memory`, `--max_time` | this machine | ceiling on any single step |

Reruns with the same seed give byte-identical results. One tool needs its
thread count pinned for that: MEGAHIT (Illumina) runs on one thread,
because its contigs change with the thread count. To trade that for speed,
give it more in a config file passed with `-c`:
`process { withName: 'MEGAHIT_ASSEMBLE' { cpus = 8 } }`.

### Curation modules (optional)

Seven report-only modules, learned on the first mitogenomes. The
homopolymer table is on by default for Nanopore samples; the others are
opt-in. Switch them per platform with a config file passed with `-c`:

```groovy
params.platforms.ont.curation = [homopolymers: true, trna_rescue: true, trna_realign: true, rrna_ends: true, gene_ends: true, frame: true, resolve: true]
```

- `homopolymers`: per homopolymer, the run lengths the polishing reads
  support; sites where the reads disagree with the consensus are flagged.
- `trna_rescue`: tRNAs found by tRNAscan-SE but dropped by MITOS2 are added
  to a curated BED, and genes running into them are trimmed to an
  incomplete T / TA stop.
- `trna_realign`: a tRNA MITOS2 calls shorter than 60 bp takes tRNAscan-SE's
  call of the same name, else the span its own MITOS2 covariance model
  finds (Infernal `cmsearch`); one still short is flagged.
- `rrna_ends`: MITOS2's rRNA pieces are merged and their ends set at the
  neighbouring tRNAs; an end with no tRNA next to it is marked approximate,
  or set from rRNA profile HMMs with `--rrna_hmms` (for ants:
  `--rrna_hmms assets/rrna/formicidae_rrna.hmm`, built from the RefSeq ant
  mitogenomes by `assets/rrna/build_rrna_hmms.py`; another taxon can be
  built the same way).
- `frame`: protein-coding genes with stop codons in frame (MITOS2 often
  splits them, `cox3-a` / `cox3-b`) are listed with the homopolymers whose
  length, one base longer or shorter, would restore the frame, and how many
  reads support that length (the polishing reads and, for a long+short
  sample, the short reads).
- `resolve` (needs `frame`): for each length `frame` proposes, whether the
  reads support it, judged against how the reads call the run's other
  homopolymers (in intact genes): `resolved` only when the frame and the
  reads clearly agree (`--resolve_margin`), otherwise unresolved; a
  histogram of run lengths too wide for one true length is flagged (a
  possible length heteroplasmy).
- `gene_ends`: each protein-coding gene's start and end from the bait
  proteins aligned by miniprot: MITOS2 starts some genes late (by up to 12
  codons on *cox1*) or runs them into the next tRNA; the gene then starts
  on the start codon the proteins point to and ends on its stop codon, or
  on an incomplete T / TA stop before the next tRNA or after the end of
  the proteins. A frameshifted gene is left as it is.

The mitogenome itself is never edited; the outputs go to
`<sample>/curation/`. Whenever annotation is on,
`<sample>/<sample>.mitogenome.bed` gathers the corrections that ran (in
the order tRNA rescue, short tRNAs, rRNA ends, gene ends), without
MITOS2's `OH_*` origin calls, with a `control_region` row over the
longest stretch the annotation leaves empty.

### NUMT and COI modules (optional)

Three report-only modules on the final mitogenome, off by default, switched
per platform (long-read platforms; `landscape` only for Illumina):

```groovy
params.platforms.ont.numt = [landscape: true, sites: true, coi: true]
```

Each maps the sample's filtered reads to the mitogenome and sorts them
into `mt` reads, `numt_like` reads (below the platform's polishing
identity cut-off) and `other`.

- `landscape`: per gene of the final annotation (and the longest
  non-coding stretch), the depth of the mt reads, the depth of the
  NUMT-like reads, their ratio and the NUMTs' median identity.
- `sites` (needs `--nuclear_reference`, a nuclear genome of the species
  or a close relative, FASTA, gzipped or not): NUMT insertion sites in that
  genome. The read ends that run out of the mitogenome are mapped to it;
  ends landing at the same place (≥ 2 molecules, from ≥ 2 Nanopore
  channels when the read headers carry `ch` and `st`) make a site, marked
  when the reference already holds a NUMT there (BLAST). The reference's
  own mito copy is found and left out. Also the nuclear depth (median over
  100 kb windows), used by `coi`.
- `coi`: the reads spanning a marker region set by a primer pair
  (`--coi_primers`, default Leray's mlCOIintF / jgHCO2198 for the *cox1*
  barcode): each read's amplicon is assigned to the sample's own
  haplotype, to a reference (`--coi_references`, optional FASTA), or
  clustered (vsearch). Per group: reads, identity, the primers'
  mismatches near their 3' ends and, with `sites`, copies per diploid
  genome: how many NUMT copies a metabarcoding PCR could amplify along
  with the mitochondrial one.

| Option | Default | |
|---|---|---|
| `--nuclear_reference` | none | nuclear genome for `sites` (required when it is on) |
| `--coi_primers` | `assets/coi/leray_primers.fa` | two primers, forward then reverse, 5'→3', IUPAC codes |
| `--coi_references` | none | known marker sequences (OTUs) to assign the amplicons to |
| `--coi_mito_identity`, `--coi_min_identity`, `--coi_cluster_identity` | 0.95, 0.93, 0.95 | identity to the sample's haplotype, to a reference, within a cluster |

The outputs go to `<sample>/numt/` and `<sample>/coi/`.

`nextflow run main.nf --help` lists everything. An unknown option stops the
run, with the nearest valid name suggested.

### Profiles

`docker`, `podman`, `apptainer`, `singularity`, `conda` pick how tools are
provided. `slurm` and the site profiles `abims`, `genotoul`, `ifb_core`,
`meso`, `saga` submit to a cluster; combine with an engine:
`-profile abims,apptainer`.


## Outputs

```
results/
├── <sample>/
│   ├── <sample>.mitogenome.fa     final mitogenome, rotated to start at cox1
│   ├── <sample>.mitogenome.bed    its annotation: MITOS2's, with the curation
│   │                              corrections that ran and the control
│   │                              region, without OH_* calls
│   ├── <sample>.summary.tsv       one-row summary: length, circularity, genes
│   │                              found / split, read classes, mean and
│   │                              minimum depth, reads across the circle's
│   │                              junction, mito share of the reads
│   ├── qc/                        read statistics before/after filtering,
│   │                              recruitment counts per bait, bait-hit
│   │                              density per read (PacBio CLR)
│   ├── polish/                    per-read table: identity, aligned fraction,
│   │                              class (polish / low_identity = NUMT-like / partial)
│   ├── annotation/
│   │   ├── mitos2/                MITOS2 output
│   │   └── trnascan/              tRNAscan-SE (organellar mode)
│   ├── assembly/                  contig report; assemblers.tsv: each assembler
│   │                              used, or left out because it failed
│   ├── partial/                   only when no contig passed the selection (the
│   │                              sample fails): the contigs carrying PCGs, their
│   │                              end depths, read links between piece ends
│   ├── curation/                  when on for the platform (conf/platforms.config
│   │                              `curation`): homopolymer table (read run
│   │                              lengths per homopolymer, sites to check
│   │                              flagged); curated BED with the tRNAs MITOS2
│   │                              dropped and the trimmed genes; short tRNAs
│   │                              realigned; rRNA pieces merged, ends at
│   │                              tRNA boundaries; gene ends from the bait
│   │                              proteins; frame
│   │                              check of the protein-coding genes;
│   │                              homopolymer resolution
│   ├── numt/                      when on for the platform (`numt`): read
│   │                              classes; NUMT landscape per gene; with
│   │                              `sites`: the reference's mito copy and
│   │                              NUMTs, read flanks, insertion sites and
│   │                              their reads, nuclear depth
│   └── coi/                       with `numt.coi`: marker region and
│                                  amplicon, spanning reads and their primer
│                                  mismatches, assignments, clusters, groups
│                                  with copies per diploid genome
└── pipeline_info/
    ├── params.json                parameters used, per-platform values included
    ├── summary.tsv                the samples' summary rows, together; a sample
    │                              without a mitogenome says why (source:
    │                              partial, failed_assembly, failed)
    ├── software_versions.yml      every tool that ran, by step
    ├── execution_report.html
    ├── execution_timeline.html
    ├── execution_trace.txt
    └── pipeline_dag.html
```


## Licence

GPL-3.0-or-later. See [LICENSE](LICENSE).
