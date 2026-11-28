# Testable specifications for nf-mitonumt

> **Draft, 2026-11-28 — milestone M0 only.** Families for the later
> milestones (M1 ONT path, M2 short reads / PacBio, M3 curation and
> report, M4 COI/NUMT) are reserved below and get their IDs when their
> milestone starts.

This document lists the observable behaviours of the pipeline that are
worth pinning down with automated tests. It is **authoritative**: a
behaviour that is not written here is not promised, and a behaviour
written here without a test shows as such in
[`tests/COVERAGE.md`](tests/COVERAGE.md). Open questions that block an ID
are in [`DECISIONS.md`](DECISIONS.md).


## Spec IDs

IDs are `FAM-NN`. A sub-case gets a letter (`SS-03a`) that lives only in
the tests. A struck-through ID is retired and never reused.

| Family | Area | Milestone |
| ------ | ---- | --------- |
| `WF`  | top-level workflow (`main.nf`), `--help`, compilation | M0 |
| `SS`  | samplesheet parsing and validation (`bin/parse_samplesheet.py`) | M0 |
| `PRM` | parameter surface (strict validation, defaults) | M0 |
| `PLT` | platform dispatch (`conf/platforms.config`) | M0 |
| `RPR` | reproducibility: seeds, deterministic modes, output order | M0 |
| `ENV` | per-module environments and pins | M0 |
| `PRV` | provenance (`pipeline_info/`) | M0 |
| `OUT` | output layout | M0 |
| `CLU` | cluster and container profiles | M0 |
| `STB` | tool-free stub run | M0 |
| `DEM` | demo profile and dataset | M0 |
| `QC`  | read QC and filtering | M1 |
| `RCR` | mito read recruitment (baits) | M1 |
| `ASM` | assembly, contig selection, consensus | M1 |
| `POL` | identity-filtered (NUMT-aware) polishing | M1 |
| `FIN` | circularisation, rotation | M1 |
| `ANN` | annotation (MITOS2, tRNAscan-SE) | M1 |
| `SRP` | optional short-read polishing (same biosample) | M2 |
| `CUR` | curation modules (homopolymers, tRNA rescue, rRNA ends, RNA-seq ends) | M3 |
| `RPT` | QC report (depth, junction, frames, read classes, mito share) | M3 |
| `COI` | marker extraction and assignment | M4 |
| `NUM` | NUMT read classes, flanks, junction clustering | M4 |
| `OBS` | observations — ambiguities, not assertable behaviours | – |

Status vocabulary (in `tests/COVERAGE.md`): `done`, `red`, `TODO`,
`n/a`, `blocked`.


## Ground rules

- **Out of scope.** Third-party tools (assemblers, polishers, aligners,
  MITOS2…) have their own test suites. We do **not** assert their
  biological output (exact consensus, exact annotation). We assert that
  the pipeline invokes them with the documented options and consumes
  their outputs correctly.
- **What we lock in.** Wiring (which processes run for which input),
  command lines (options, seeds), structural properties of outputs,
  and byte-level checks on files produced by our own `bin/` scripts.
- **Determinism.** Where a tool is deterministic for a fixed seed and
  thread count, the pipeline output must be byte-identical across runs
  (`RPR-05`). Where it is not, tests assert invariants and the tool is
  listed in `RPR-06`.


## 1. Top-level workflow (`main.nf`)

| ID    | Specification |
| ----- | ------------- |
| WF-01 | `nextflow run main.nf --help` exits 0 and prints the usage block, without requiring `--input`. |
| WF-02 | `main.nf` compiles on every Nextflow release `manifest.nextflowVersion` admits, including the strict parser of the latest stable (CI matrix: oldest supported + latest stable). |
| WF-03 | Startup validation aborts before any process runs, with one aggregated `Parameter validation failed` report listing every problem (samplesheet, parameters, missing files). |
| WF-04 | The workflow exits 0 on the happy path and non-zero on any process failure. |
| WF-05 | Each sample is processed independently: a failure in one sample's assembly does not alter another sample's published outputs (`errorStrategy` behaviour documented in `OBS`). |


## 2. Samplesheet (`--input`, `bin/parse_samplesheet.py`)

Columns: `sample, biosample, platform, reads_1, reads_2, genetic_code`
(`reads_2` only for paired short reads; `genetic_code` optional,
defaults to `--genetic_code`).

| ID    | Specification |
| ----- | ------------- |
| SS-01 | CSV and TSV are accepted (detected from the header); a header with missing required columns or unknown columns is rejected, naming the column. |
| SS-02 | `platform` is one of `ont`, `pacbio_clr`, `pacbio_hifi`, `illumina`; any other value is rejected, naming the row. |
| SS-03 | `sample` matches `^[A-Za-z0-9][A-Za-z0-9_.-]*$` (it becomes a file name prefix); duplicates are allowed only as described in SS-05. |
| SS-04 | `reads_1` must exist; `reads_2` is optional for `illumina` (single-end allowed) and must exist when given; it is forbidden for long-read platforms. Relative paths resolve against the samplesheet's directory. |
| SS-05 | A sample has at most one long-read row and at most one short-read row. Two rows with the same `sample` (one long, one short) switch on short-read polishing (`SRP`) for that sample. |
| SS-06 | **Biosample guard.** Two rows combined under one `sample` must carry the same non-empty `biosample`; otherwise startup fails, unless `--force_combine` is set, in which case a warning names the sample. |
| SS-07 | `genetic_code`, when given, is an integer of the NCBI translation tables; invalid values are rejected. Default `--genetic_code 5` (invertebrate mitochondrial). |
| SS-08 | The parser's normalised output (one row per sample, platform-resolved) is byte-identical for the same input (column order, row order = input order). |


## 3. Parameter surface

| ID     | Specification |
| ------ | ------------- |
| PRM-01 | An undeclared parameter aborts at startup, with the nearest declared name suggested when close enough; every undeclared parameter is listed. |
| PRM-02 | The list of known parameters matches the parameters declared in `nextflow.config` and `conf/*.config`, in both directions (drift guard). |
| PRM-03 | Every parameter `main.nf` reads has a default in `nextflow.config`; a default run emits no `Access to undefined parameter` warning. |
| PRM-04 | Booleans given on the command line as strings (`'true'`/`'false'`) are coerced; any other value is rejected. |
| PRM-05 | `--mitos_refdata` is required unless `--skip_annotation` is set; the path must exist (decision 2026-11-28: a parameter, no automatic download). |
| PRM-06 | `--outdir` is required. |


## 4. Platform dispatch (`conf/platforms.config`)

| ID     | Specification |
| ------ | ------------- |
| PLT-01 | Every platform in SS-02 has a complete entry in `conf/platforms.config`: read-mapping preset, polishing identity cut-off, assembler list, polisher. A missing key fails a config test, not a run. |
| PLT-02 | The per-platform values are overridable from the command line (`--assemblers`, `--polish_min_identity`, …); the override applies to all samples of that run and is recorded in `params.json`. |
| PLT-03 | Under `-stub-run`, each platform drives exactly the processes its entry names (checked per platform with a one-row samplesheet). |
| PLT-04 | An assembler name not implemented by a module is rejected at startup, listing the valid names. |


## 5. Reproducibility

| ID     | Specification |
| ------ | ------------- |
| RPR-01 | `--seed` is a non-negative integer, default `1`; anything else is rejected at startup. |
| RPR-02 | **Seed propagation.** Under `-stub-run --seed 42`, the `.command.sh` of every process wrapping a seeded tool contains that tool's seed option set to 42. The list of seeded processes is maintained in the test and must grow with every new seeded module (rasusa, autocycler subsample, seqkit sample, vsearch, GetOrganelle — see D03). |
| RPR-03 | Flye runs with `--deterministic` by default; `--flye_deterministic false` removes it (decision 2026-11-28). |
| RPR-04 | Outputs whose record order depends on the thread count (minimap2 PAF/SAM, DIAMOND tabular) are sorted before any of our scripts consume them. |
| RPR-05 | Two runs of `-profile demo` with the same seed produce byte-identical final mitogenome FASTA and annotation files (checksums compared). |
| RPR-06 | Tools that remain non-deterministic at fixed seed and threads are listed in `OBS` with the evidence; for each, the README states how to pin its thread count. |
| RPR-07 | The seed used is written to `pipeline_info/params.json` and to the run summary printed at startup. |


## 6. Environments

| ID     | Specification |
| ------ | ------------- |
| ENV-01 | Every module that runs an external tool declares its own environment file with exact version pins (`name=X.Y.Z`); no unpinned or range dependency. |
| ENV-02 | medaka, MITOS2 and devider each live in an environment that contains no other assembler/aligner (the known pin clashes). |
| ENV-03 | The tool versions installed by CI equal the module pins (drift guard). |


## 7. Provenance

| ID     | Specification |
| ------ | ------------- |
| PRV-01 | `pipeline_info/software_versions.yml` lists every tool that ran, with its version, grouped by process. |
| PRV-02 | `pipeline_info/params.json` holds the resolved parameters, including per-platform values after overrides and the seed. |
| PRV-03 | Execution report, timeline, trace and DAG are written under `pipeline_info/`, also under `-profile demo`. |


## 8. Output layout

| ID     | Specification |
| ------ | ------------- |
| OUT-01 | All results land under `--outdir`; nothing is written beside the input reads. |
| OUT-02 | Per-sample results sit in `<outdir>/<sample>/` with fixed sub-directories (to be listed when M1 lands); the final mitogenome is `<outdir>/<sample>/<sample>.mitogenome.fa`. |
| OUT-03 | `--publish_mode` accepts `copy`, `link`, `symlink`, `rellink`; default `copy`. |


## 9. Profiles

| ID     | Specification |
| ------ | ------------- |
| CLU-01 | `-profile docker`, `podman`, `apptainer`, `singularity` and `conda` each resolve (`nextflow config -flat`) with exactly one engine enabled. |
| CLU-02 | The cluster profiles vendored from nf-pore2taxa resolve on the oldest supported and the latest Nextflow, and keep the engine profile's settings when combined (`-profile <cluster>,apptainer`). |


## 10. Stub run and demo

| ID     | Specification |
| ------ | ------------- |
| STB-01 | Every process that invokes an external tool declares a `stub:`. Exempt: pure standard-library Python processes, which run for real. |
| STB-02 | `nextflow run main.nf -profile demo -stub-run` completes with every external tool shadowed by a stub that exits 1. |
| STB-03 | No process reaches a real tool, checked independently of the exit status. |
| STB-04 | The declared outputs are published under the stub run (structure only). |
| STB-05 | A four-row samplesheet (one per platform) plus one long+short pair runs under `-stub-run`, exercising every platform branch and short-read polishing. |
| DEM-01 | `nextflow run main.nf -profile demo,<engine> --mitos_refdata <path>` runs from a fresh clone with no other flag and publishes into `demo_results/`. |
| DEM-02 | The demo dataset is committed, synthetic and built by `assets/demo/make_demo.sh` with a fixed seed: simulated ONT reads (~40x) from a public ant mitogenome, a nuclear-like background, and NUMT-like copies at ~88% identity. It contains no private data (F192 stays private, decision 2026-11-28). |
| DEM-03 | Re-running `make_demo.sh` reproduces the committed files byte for byte. |
| DEM-04 | The demo completes in under 10 minutes on 4 CPUs / 8 GB RAM. |
| DEM-05 | On the demo, the NUMT-like reads are excluded from polishing (structural check on the polishing read list, not on the consensus). |


## 11. Out of scope (will not be tested)

- The biological correctness of assemblers, polishers and annotators.
- Real cluster submission and real container builds (config resolution
  only; manual smoke test at the adopting site).
- Acceptance on private or large real datasets: `tests/acceptance/`,
  run by hand, never in CI.
