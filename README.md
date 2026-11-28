# nf-mitonumt

Extract, assemble, polish and annotate animal mitogenomes from
whole-genome reads (Nanopore, PacBio CLR/HiFi, Illumina), keeping
NUMT-like reads out of the consensus.

> **Status: milestone M0 (skeleton).** The samplesheet, the parameters,
> the per-platform dispatch, the provenance files and the output layout
> are in place and tested, but the steps that run third-party tools have
> not been validated on real data yet: a run produces placeholder files
> under `-stub-run` only. Real assemblies come with M1 (Nanopore), M2
> (PacBio, Illumina, short-read polishing). Do not use for analyses yet.


## Install

- [Nextflow](https://www.nextflow.io/) 25.10 or later (Java 17+)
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

### Main options

| Option | Default | |
|---|---|---|
| `--seed` | 1 | seed given to every tool that takes one |
| `--flye_deterministic` | true | Flye `--deterministic` |
| `--skip_annotation` | false | no MITOS2 (then `--mitos_refdata` is not needed) |
| `--assemblers`, `--polisher`, `--mapping_preset`, `--polish_min_identity` | per platform | override the per-platform settings of `conf/platforms.config`, for every sample of the run; the run stops at startup if the value does not suit a platform in the samplesheet (e.g. `--assemblers flye` with an Illumina sample) |
| `--publish_mode` | copy | or `link`, `symlink`, `rellink` |
| `--max_cpus`, `--max_memory`, `--max_time` | this machine | ceiling on any single step |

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
│   ├── <sample>.mitogenome.fa     final mitogenome
│   └── annotation/                MITOS2 output
└── pipeline_info/
    ├── params.json                parameters used, per-platform values included
    ├── software_versions.yml      every tool that ran, by step
    ├── execution_report.html
    ├── execution_timeline.html
    ├── execution_trace.txt
    └── pipeline_dag.html
```


## Licence

GPL-3.0-or-later. See [LICENSE](LICENSE).
