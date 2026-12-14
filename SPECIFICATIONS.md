# Testable specifications for nf-mitonumt

> Milestones M0–M3 (skeleton, ONT path, short reads / PacBio, curation
> and report) are specified and reviewed (developer, 2026-12-09); M4
> (`NUM`, `COI`; sections 16-17; D37, D38) too (developer, 2026-12-13).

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
| PRM-07 | `--getorganelle_db` (optional) is a GetOrganelle database directory (SeedDatabase, LabelDatabase); it must exist; it is staged into the GetOrganelle task and exported as `GETORG_PATH`. Unset: GetOrganelle's default location. |
| PRM-08 | A path option given without a value (`--input`, `--outdir`, `--mitos_refdata`, `--getorganelle_db`, `--bait_proteins`, `--bait_nucleotides` alone) is reported at startup as needing a value, on every supported Nextflow version (25.10 passes it as `true`, 26.x as the string `"true"`). |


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
| RPR-08 | `-resume` reruns a task whose command line changed (an edited `*_command()` function, a pipeline upgrade): each module builds its command in an `ext` closure (`ext command: { …_command(…) }`, used as `${task.ext.command}` in `script:` and `stub:`), which the task hash covers; Nextflow does not hash what a function called from `script:` returns. |
| RPR-09 | Switching a curation module on or off (`curation` in a platform entry) reruns, on `-resume`, only the curation steps: the sample's meta map carries no `curation` entry, the curation steps read it from the sample's platform entry (developer, 2026-12-01). |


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


## 12. M1 — ONT path

Derived from the Magnan proposal §4.0–§4.4 and §11.2, and from the F192
analysis (§8, §8b); the choices the proposal left open are D13–D20 in
[`DECISIONS.md`](DECISIONS.md).

The ONT path, per sample: filter reads (QC) → recruit candidate mito
reads (RCR) → assemble the candidates (ASM, the M0 subworkflow) → select
the NUMT-free polishing reads (POL) → polish → rotate (FIN) → annotate
(ANN). Platforms other than ONT keep their M0 read handling until M2: each
entry of `conf/platforms.config` gains a `preprocess` map (`filter`:
`chopper` or `none`; `recruit`: true or false; D13, D14).

### 12.1 Read QC and filtering

| ID    | Specification |
| ----- | ------------- |
| QC-01 | Reads of a platform whose `preprocess.filter` is `chopper` (ONT) are filtered with `chopper -q <min_read_quality> -l <min_read_length>`; defaults `10` and `300` (§4.0), overridable by `--min_read_quality` / `--min_read_length`. No maximum length is applied. |
| QC-02 | `nanoq` statistics (reads, bases, N50, mean quality) of the reads before and after filtering are published to `<outdir>/<sample>/qc/` (`<sample>.raw.nanoq.txt`, `<sample>.filtered.nanoq.txt`): the denominators of the read-class report (M3). |
| QC-03 | `--min_read_quality` is a non-negative number and `--min_read_length` a positive integer; anything else is rejected at startup. |
| QC-04 | Reads of a platform whose `preprocess.filter` is `length` (PacBio CLR) are filtered with `seqkit seq -j 1 -m <min_read_length>`: length only, no quality cut-off (SRA CLR reads often carry no base qualities; §11.2: "length filter only"), no maximum length (D13). |

### 12.2 Recruitment of candidate mito reads

| ID     | Specification |
| ------ | ------------- |
| RCR-01 | **Protein bait** (R1 of §4.1; R3 is not in M1, D18). The filtered reads are searched with `diamond blastx --long-reads` against the bait proteins: `assets/baits/hymenoptera_mito_proteins.faa.gz` by default, `--bait_proteins <faa>` to override (D06). The DIAMOND table is sorted before use (RPR-04). |
| RCR-02 | **Nucleotide bait (optional).** When `--bait_nucleotides <fasta>` is given, the filtered reads are also mapped with `minimap2 -x <mapping_preset> --secondary=no`; its PAF is sorted before use. Without it, the step does not run. |
| RCR-03 | The candidate read set is the union of the read IDs hit by the baits, computed by `bin/merge_read_ids.py`: sorted, unique, byte-identical for the same inputs whatever their line order; a per-bait and overlap count table is published in `qc/` (`<sample>.recruitment.tsv`). |
| RCR-04 | On a platform whose `preprocess.recruit` is true (the long-read platforms; D14), only the candidate reads go to the assemblers; the full filtered read set goes to polishing-read selection (POL-01), so reads the baits missed (control region) can still polish. |
| RCR-05 | `--bait_proteins` and `--bait_nucleotides` must exist when given; the shipped default is checked by a test to be a protein FASTA with the 13 PCGs named `>ACCESSION|gene|PROTEIN_ID`, rebuilt by `assets/baits/build_baits.py` from the committed accession list. |
| RCR-06 | On a platform whose `preprocess.min_bait_density` is above 0 (PacBio CLR: 0.6; absent or 0 elsewhere: no filter), a read hit by the protein bait is kept only when the union of its DIAMOND hit spans covers at least that fraction of its length (`bin/filter_bait_density.py`, D22); the per-read table `<sample>.bait_density.tsv` is published in `<outdir>/<sample>/qc/`. The value is checked at startup (a number from 0 to 1). |
| RCR-07 | An optional platform key `reads_from: [assembler: source]` makes an assembler assemble the reads its source recruited instead of all the reads (D14, accepted). Illumina: MEGAHIT assembles GetOrganelle's recruited reads (`extended_*.fq`: both mates for paired input). When the source is not among the sample's assemblers, the assembler takes all the reads. Only `getorganelle` can be a source; any other name, or an assembler mapped to itself, fails at startup. |
| RCR-08 | The nucleotide-bait hits (RCR-02) are filtered before they recruit (D18): `bin/filter_bait_hits.py` keeps a read when one of its hits covers at least `--bait_nucleotides_min_aligned_fraction` of the read ((qend − qstart) / qlen) at `--bait_nucleotides_min_identity` or more (PAF matches / block); defaults 0.8 and 0.8, each a number in (0, 1], else startup fails. The filtered table keeps the minimap2 table's name for MERGE_READ_IDS. Without `--bait_nucleotides`, nothing runs. |

### 12.3 Assembly

| ID     | Specification |
| ------ | ------------- |
| ASM-01 | Arm B of §4.2 is the M0 `ASSEMBLE` subworkflow run on the candidate reads (RCR-04): subsets, the platform's assemblers, Autocycler consensus. Arm A (Flye `--meta` on all reads) and the re-recruitment iteration are not in M1 (D15). |
| ASM-02 | **Mito contig selection** (D20). The draft's contigs are searched with `diamond blastx` on the bait proteins; `bin/select_mito_contig.py` keeps one contig: length within [`--mito_min_length`, `--mito_max_length`] and at least `--mito_min_pcgs` distinct PCGs; among those, circular first (assembler header mark), then more PCGs, then longer, then by name. A per-contig report (contig, length, circular, pcgs, selected) is published in `<outdir>/<sample>/assembly/`. No candidate: the sample fails (WF-05); a linear choice is kept with a warning. Polishing starts from the kept contig. |
| ASM-03 | The selection thresholds default to 14,000–25,000 bp and 10 PCGs (§4.2); lengths must be positive integers with min ≤ max, PCGs an integer in 0–13, else startup fails. |
| ASM-04 | Before the Autocycler consensus, an assembly with no sequence (an empty FASTA, as an assembler that finds nothing leaves it) is dropped, with a warning naming the sample and the file; with fewer than 2 assemblies left, the consensus step fails the sample (`ERROR: <sample>: non-empty assemblies: N, at least 2 needed`), the other samples finish and the run exits non-zero (WF-04, WF-05; D23). |
| ASM-05 | Canu runs with `corOutCoverage=999`: every read is corrected, not only the longest up to 40× of `genomeSize` (in a recruited mito read set the longest reads are nuclear reads carrying NUMTs; D24). |
| ASM-06 | Consensus `select` (PacBio CLR, D24): each assembler of the platform runs once on all candidate reads (no Autocycler subsets); `bin/pool_assemblies.py` pools their contigs, renamed `ASSEMBLER:NAME`, and the mito-contig selection (ASM-02) picks the draft among them (circular first). Flye marks its circular contigs `circular=true` (from `assembly_info.txt`), on every platform. |
| ASM-07 | Canu runs on any thread count, one included: every Canu step (`cor`, `obtovl`, `utgovl`, …) is given the task's CPUs (by default some steps want at least 2 and Canu stops on a 1-CPU task). |
| ASM-08 | **Short reads** (D10 amended, accepted): Illumina uses consensus `select` (ASM-06): GetOrganelle's and MEGAHIT's contigs are pooled and the mito-contig selection (ASM-02) picks one (circular first, then more PCGs, then longer). |
| ASM-09 | GetOrganelle runs with `--reduce-reads-for-coverage` set to `--getorganelle_coverage` (default 300, an integer above 10, else startup fails): it reads only as many reads as that mitochondrial coverage needs (D31). |
| ASM-10 | **Read-clipping check** (D33). With `clip_check: true` in the sample's platform entry, before the mito-contig selection: the reads the assemblers saw (RCR-04, or all reads without recruitment) are subsampled to `--clip_reads` reads per file (default 2,000,000, a positive integer; `rasusa reads --num … --seed <params.seed>`, mates kept together), mapped with the platform's minimap2 preset to the draft's contigs, each written twice end to end (POL-04; PAF sorted, RPR-04), and `bin/score_clipping.py` gives each contig its most clipped window, counting only the alignments at or above the platform's `polish_min_identity` (matches / alignment block length): the fraction of alignment ends whose read is clipped by at least 20 bases, over 400 bp windows (100 bp steps, positions folded onto the contig) holding at least 20 ends, ends within 400 bp of the doubled sequence's ends left out, and on a linear contig (no circular mark, ASM-02) ends within 400 bp of the contig's own ends too. The selection report (ASM-02) gains a `clip_fraction` column; the choice does not change (a report: developer, 2026-12-01). Off for every platform by default. |
| ASM-11 | **Unique names in the pool** (developer, 2026-12-01). When a contig name (the header's first word) occurs more than once in one assembler's output, `bin/pool_assemblies.py` gives each occurrence the suffix `_pN` (N: 1, 2, … in file order), before the `ASSEMBLER:` prefix is added; the rest of the header is kept and unique names are unchanged. GetOrganelle writes one path file per repeat pattern, all concatenated, and their scaffolds share names. |
| ASM-12 | **Partial result** (developer, 2026-12-01; *D. braunsi*, two AT-rich dropouts). When the mito-contig selection (ASM-02) finds no candidate, the sample still fails (WF-04, WF-05), and: the reads the assemblers saw (RCR-04) are mapped to the draft (platform's preset, PAF sorted, RPR-04); `bin/partial_pieces.py` publishes in `<outdir>/<sample>/partial/` the draft's contigs carrying at least one PCG (DIAMOND hits, as ASM-02), most PCGs first, then longer, then by name (`<sample>.partial.fasta`); a report per piece: length, circular, PCG count and names, mean depth over the first and last 100 bp (`<sample>.partial.tsv`); and the links between piece ends: per pair of ends, the reads (mates `NAME/1`, `NAME/2` counted once) aligned within 1,000 bp of both, between pieces of the same assembler only (in a pool each assembler gives its own copy of the pieces) (`<sample>.partial_links.tsv`, most reads first). The sample's summary row (RPT-01 columns) says `source` `partial`, `pcgs` the distinct PCGs over the pieces, the other fields empty; it is gathered in `pipeline_info/summary.tsv`. |
| ASM-13 | Canu keeps every read the QC kept (developer, 2026-12-01; CH2061, short ONT reads, Canu failed at its default 1 kb minimum): it runs with `minReadLength` = `--min_read_length` and `minOverlapLength` = min(500, max(`--min_read_length` − 100, ⌈`--min_read_length` / 2⌉)). |
| ASM-14 | **A failed assembler is left out** (developer, 2026-12-01, amends D08; CH2061: Canu failed on every subset). A sample's assemblies are gathered once every assembly task has finished or failed; an assembler missing an assembly for any of its read sets (its task failed, WF-05) is left out whole, with a warning `<sample>: <assembler> failed on k of n read sets, left out`. The sample goes on with the assemblers left when at least 2 remain for consensus `autocycler`, 1 for `select` and `first` (`first`: the first listed assembler left); otherwise it is dropped with `ERROR: <sample>: N assembler(s) left (at least M needed); failed: …`. `<outdir>/<sample>/assembly/<sample>.assemblers.tsv` lists each assembler with its read sets, the assemblies received and `used` or `failed`. The run exits non-zero (WF-04). |

### 12.4 NUMT-aware polishing

| ID     | Specification |
| ------ | ------------- |
| POL-01 | **Selection rule** (D17). `bin/select_polish_reads.py` reads the PAF of all filtered reads against the doubled draft (POL-04). Per read, it keeps the primary hit with the most matches; identity = matches / alignment block length (PAF columns 10/11); aligned fraction = (query end − query start) / read length. A read polishes when identity ≥ `polish_min_identity` (per platform, PLT-01) **and** aligned fraction ≥ `--polish_min_aligned_fraction` (default `0.8`, §8b). |
| POL-02 | Every read in the PAF gets one row of `<sample>.polish_reads.tsv` (read, length, aligned_bp, aligned_fraction, matches, identity, class), class being `polish`, `low_identity` (NUMT-like: aligned fraction passes, identity fails), `partial` (identity passes, fraction fails) or `low_identity_partial`. Rows are sorted by read ID; the file is published in `<outdir>/<sample>/polish/`. |
| POL-03 | The selection is deterministic: the same PAF lines in any order give byte-identical outputs. |
| POL-04 | The draft is doubled (two copies, end to end) by `bin/double_sequence.py` before the selection mapping, so reads that cross the circle junction align over their whole length. |
| POL-05 | The polisher (Medaka, Racon; Polypolish for Illumina) receives only the selected reads, extracted with `seqkit grep` (D19). |
| POL-06 | `--polish_min_aligned_fraction` is a number in (0, 1]; anything else is rejected at startup. |
| POL-07 | Paired short reads (two read files) are mapped as pairs, and minimap2 names the mates `NAME/1`, `NAME/2`: a pair polishes only when **both** mates pass POL-01 (an unmapped mate fails it), and the ID list holds `NAME`, the FASTQ ID of both mates (D21). The table (POL-02) stays per mate. Single-file input is selected read by read. |
| POL-08 | **PacBio CLR** (D26): no long-read polisher by default (`polisher: 'none'` in `conf/platforms.config`): the selected draft goes on as is, unless the sample has short reads (SRP, SS-05), which then polish it through bwa-mem2 → Polypolish → pypolca only. `--polisher racon` still runs the two Racon rounds. |
| POL-09 | **Short reads of a long+short pair** (SRP, SS-05; developer, 2026-11-30, option (a)). The samplesheet parser keeps the short-read row's platform (`sr_platform`, after `sr_reads_2`). The short reads are mapped to the long-read-polished draft (doubled, POL-04) with that platform's `mapping_preset`, selected with its `polish_min_identity` (POL-01; pairs by POL-07) and extracted (POL-05) before bwa-mem2 → Polypolish → pypolca; the table is `<sample>.sr_polish_reads.tsv` in `<outdir>/<sample>/polish/`, beside the long reads' `<sample>.polish_reads.tsv` when the long-read polisher also selects. |

### 12.5 Rotation

| ID     | Specification |
| ------ | ------------- |
| FIN-01 | The polished mitogenome (rotation after polishing, to *cox1*: D16) is searched with `diamond blastx` against the bait proteins, and `bin/rotate_mitogenome.py` rotates it so that the best *cox1* hit starts at position 1 on the forward strand (reverse-complementing the sequence when the hit is on the minus strand). The start is the hit's query start, moved back by the unaligned protein N-terminus (3 × (subject start − 1)). |
| FIN-02 | Rotation only rotates and reverse-complements: the output has the input's length and, as a circle, the same sequence (checked byte-for-byte after undoing the rotation). |
| FIN-03 | With no *cox1* hit, the sequence is published unrotated and a warning names the sample; the run does not fail. |
| FIN-04 | When annotation runs, MITOS2 first annotates the rotated sequence (this pass is not published), and `bin/refine_rotation.py` rotates it again so that MITOS2's forward-strand *cox1* starts at position 1, when that start is at most `--rotation_max_shift` bp (default 300) from the DIAMOND-based start (D16). A MITOS2 start that only shortens the gene is not followed: when it lies a whole number of codons downstream of position 1, position 1 is a start codon of the sample's genetic code (`--code`) and no stop codon lies between the two, the DIAMOND-based start is kept. The header records `refined=mitos2 shift=N` (N < 0: upstream) or `refined=no` with a warning; a sequence left unrotated (FIN-03) is copied unchanged. The final sequence is then annotated (ANN-01, ANN-02). With `--skip_annotation` the FIN-01 rotation is published. |

### 12.6 Annotation

| ID     | Specification |
| ------ | ------------- |
| ANN-01 | MITOS2 runs on the final mitogenome with the sample's genetic code (`-c`) and the `--mitos_refdata` directory as its reference set (`-R . -r <basename>`, so `--mitos_refdata /path/refseq89m` selects `refseq89m`); its outputs are published in `<outdir>/<sample>/annotation/mitos2/`. |
| ANN-02 | tRNAscan-SE 2 runs in organellar mode (`-O`) on the final mitogenome, as the second opinion on tRNAs (§4.4); output in `<outdir>/<sample>/annotation/trnascan/`. It does not run with `--skip_annotation`. |

## 14. M3 — curation modules

Generic, optional modules learned on F192 (Magnan proposal §11.3). Each is
switched on per platform in `conf/platforms.config` (`curation` map) and
reports; none edits the mitogenome.

| ID     | Specification |
| ------ | ------------- |
| CUR-01 | **Homopolymer table** (D27). With `curation.homopolymers` true for the sample's platform, the polishing reads (POL-05) are mapped to the final mitogenome (`minimap2 -c --cs`, the platform's preset) and `bin/homopolymer_table.py` lists every run of at least `--homopolymer_min_run` (default 6, integer ≥ 2) identical bases: 1-based position, base, length, gene (MITOS2 BED, when annotating), spanning reads, read run-length counts, fractions one base shorter / longer, and a flag: `reads_longer` (longer ≥ 0.15 and ≥ 5× the median of the other sites) or `reads_shorter` (shorter ≥ 0.5 and ≥ 2× that median). Published as `<outdir>/<sample>/curation/<sample>.homopolymers.tsv`. On for ONT by default (`conf/platforms.config`), off for the other platforms; a malformed `curation` map fails at startup. |
| CUR-02 | **tRNA rescue** (D28). With `curation.trna_rescue` true and annotation on, `bin/trna_rescue.py` adds every tRNAscan-SE hit whose MITOS2-style name (`trnX(anticodon)`, L1/L2, S1/S2) is absent from MITOS2's BED; a protein-coding gene whose stop end (high end on +, low end on −) lies inside an added tRNA by more than 10 bp is cut back to the tRNA boundary, then by 0–2 more bases, to the first complete stop codon (TAA, TAG), incomplete `TA-` or `T-` stop, and renamed `<gene> (T- stop)` / `(TA- stop)`; otherwise the overlap is reported. Outputs: `<sample>.curated.bed` (sorted) and `<sample>.trna_rescue.tsv` (action, feature, 1-based start, end, strand, detail) in `<outdir>/<sample>/curation/`. Opt-in (off for every platform by default); not run with `--skip_annotation`. |
| CUR-03 | **rRNA ends** (D30). With `curation.rrna_ends` true and annotation on, `bin/rrna_ends.py` merges MITOS2's pieces of each rRNA (rrnL-a/-b, rrnS_0/1/2) into one feature; an end whose nearest gene (origins and control region excluded) is a tRNA at most 300 bp away, or overlapping, is set at that tRNA's boundary; any other end keeps MITOS2's coordinate and the name says which end is approximate (`rrnS (5' end approx.)`; 5' is the low end on +, the high end on −). With `--rrna_hmms` (nhmmer profiles, CUR-04; default none), `nhmmer --dna --cpu 1` runs on the final mitogenome and such a free end is set at the envelope of the lowest-E-value hit of that rRNA overlapping it, named `approx., HMM`; a missing `--rrna_hmms` file fails at startup. It reads the tRNA-rescue BED (CUR-02) when that runs for the sample, else MITOS2's. Outputs `<sample>.rrna_ends.bed` (sorted) and `<sample>.rrna_ends.tsv` (rrna, pieces, MITOS2 and new 1-based spans, strand, what sets each end) in `<outdir>/<sample>/curation/`. Opt-in (off for every platform by default). |
| CUR-04 | **rRNA profiles** (developer, 2026-11-30). `assets/rrna/build_rrna_hmms.py` builds nucleotide profile HMMs (rrnL, rrnS) from the RefSeq complete mitogenomes of a taxon: `list` (accessions), `fetch` (whole annotated rRNA features, minus strand reverse-complemented; sequences more than 10% from the median length dropped), `build` (MAFFT on one thread, `hmmbuild --dna`, both profiles in one file without the DATE / COM lines, so a rebuild from the same accessions is byte-identical). Shipped: `assets/rrna/formicidae_rrna.hmm` from `formicidae_accessions.txt` (66 RefSeq ant mitogenomes, 2026-11-30: 55 rrnL, 62 rrnS). |
| CUR-05 | **Frame check** (D32). With `curation.frame` true for the sample's platform and annotation on, `bin/frame_check.py` merges MITOS2's pieces of each protein-coding gene (name up to the first `-` or `_`: `cox3-a` + `cox3-b`, `nad1_0-a` + `nad1_1`) into one span (lowest start to highest end) and counts its stop codons in frame from the gene's start, for the sample's genetic code (the one MITOS2 gets), the last codon excepted. For a gene with such stops it searches the smallest set (1, then 2, then 3) of homopolymers of at least `--homopolymer_min_run` bases inside the span whose lengths, each changed by one base (+1 or −1), leave none; a set is reported when each of its changes is supported by at least 2 reads in one read table. Read tables: the homopolymer table (CUR-01) when it is built, and, for a sample with short reads (SRP, SS-05), a second one from its selected short polishing reads (POL-09; `minimap2 -x sr`), published as `<sample>.homopolymers_sr.tsv`. One row per broken gene and reported set (`restored`), with `weakest`, the set's lowest support (per change, the best fraction of spanning reads carrying the changed length in one table; developer, 2026-12-01), a gene's sets listed by it, highest first; or one row `no_supported_set` with the number of sets the frame alone allows; intact genes get no row. Published as `<outdir>/<sample>/curation/<sample>.frame.tsv`. A report, not an edit; off by default on every platform. |
| CUR-06 | **Homopolymer resolution** (D34). With `curation.resolve` true (it needs `curation.frame`; else startup fails) and annotation on, `bin/homopolymer_resolve.py` takes each change the frame check (CUR-05) proposes and, per read table (long polishing reads, CUR-01; short reads of a long+short sample), scores the run lengths from the consensus length − 3 to + 3. Calibration: the run's own homopolymers inside protein-coding genes the frame check finds intact, pooled by run length; the probability that a read calls a run of true length L as L + d (d in classes ≤ −3, −2, −1, 0, +1, ≥ +2; pseudocount 0.5); a length with at least 3 sites uses its own profile, any other length the trend (per class, a read-weighted linear fit of logit P on L over every intact-gene length, single sites included; developer, 2026-12-01), and the row says `extrapolated`, calibration `trend`. A length is frame-valid when it differs from the proposed length by a multiple of 3 (the consensus excepted). `margin`: the per-read log10 likelihood of the best frame-valid length minus that of the best other length. Status: `resolved` (margin ≥ `--resolve_margin`, default 0.05), `reads_disagree` (a frame-breaking length beats every valid one by at least that much), `ambiguous` (otherwise), `few_reads` (fewer than 10 spanning reads), `no_calibration` (no length has 3 sites). `wide`: the share of reads more than one base from the reads' best length is at least twice the calibration's and at least 0.1 (a possible length heteroplasmy); `n/a` when that length has no profile of its own (developer, 2026-12-01). Per site, `site_status` is `resolved` (with `resolved_length`) when one table resolves it and none resolves another length or disagrees, `conflict` when tables resolve different lengths, else the long-read status. Published as `<outdir>/<sample>/curation/<sample>.homopolymer_resolve.tsv`. A report, not an edit; off by default on every platform. |
| CUR-07 | **Gene boundaries** (D39). With `curation.gene_ends` true for the sample's platform and annotation on, the bait proteins (`--bait_proteins`) are aligned to the final mitogenome with miniprot (`-T` the sample's genetic code; output sorted, RPR-04), and `bin/gene_ends.py` sets each protein-coding gene's ends (MITOS2's pieces merged as in CUR-05), against the tRNAs of the corrected annotation (CUR-02, CUR-08 when they run): start = the start codon of the genetic code, in frame, nearest to the N-terminus projected from the gene's best-scoring bait overlapping it on its strand, among those with no in-frame stop between them and the bait alignment; MITOS2's start is kept when it is a valid start codon, in frame, within 6 bp of the chosen one. End = the first in-frame stop codon; or, when that stop lies more than 3 bp inside the next tRNA on the same strand, the last T or TA before that tRNA; or, when no such tRNA ends the gene, the bait aligns over its full length and the stop lies more than 30 bp past the bait's C-terminus, the T or TA that starts the codon right after the C-terminus (partial stops). A gene without an overlapping bait (`no_bait`), without a start codon (`no_start`), or whose first in-frame stop lies more than 30 bp before the end of the bait alignment (`frameshift`: F193 *cox3*) keeps its rows as they are; a moved gene becomes one row named after the gene. Report `<outdir>/<sample>/curation/<sample>.gene_ends.tsv`: one row per gene, MITOS2 and new start and end, start codon, the alternative codon when MITOS2's start is also valid, stop (`complete`, `T`, `TA`) and what set it (`stop`, `trna`, `c_terminus`), bait used, and a status (`moved`, `unchanged`, `no_bait`, `no_start`, `frameshift`). Off by default on every platform. |
| CUR-08 | **Short tRNAs** (D39). With `curation.trna_realign` true for the sample's platform and annotation on, `cmsearch -g --max` (Infernal) searches the final mitogenome with MITOS2's tRNA covariance models (`<mitos_refdata>/ncRNA/trn*.cm`; table output sorted, RPR-04), and `bin/trna_realign.py` replaces each MITOS2 tRNA shorter than 60 bp by, in order: the tRNAscan-SE call of the same name (CUR-02 naming); else the best hit of its own model overlapping it on its strand with E ≤ 1e-3, when longer. A call still under 60 bp is kept and flagged `short`. Report `<outdir>/<sample>/curation/<sample>.trna_realign.tsv`: one row per short tRNA, MITOS2 and new span, source (`trnascan`, `cm`, `none`), E-value, flag. Off by default on every platform. |
| CUR-09 | **Final annotation** (D39). Whenever annotation is on, `bin/final_annotation.py` writes `<outdir>/<sample>/<sample>.mitogenome.bed` (BED6, sorted by start, then end, then name) from MITOS2's BED with, in order, the corrections that ran: tRNAs added and genes trimmed (CUR-02), short tRNAs replaced (CUR-08), rRNA pieces merged and ends set (CUR-03; a 5′ end left at MITOS2's coordinate keeps its `approximate` mark in the name), gene ends (CUR-07); `OH_*` features dropped; plus a `control_region` row (score `0`, strand `.`) over the longest stretch no gene, rRNA or tRNA covers (origins ignored; developer, 2026-12-14), two rows when it wraps around position 1, none when everything is covered. With no correction it is MITOS2's BED without `OH_*`, plus the control region. MITOS2's output and the per-module BEDs and reports are published unchanged. |

## 15. M3 — report

| ID     | Specification |
| ------ | ------------- |
| RPT-01 | **Sample summary** (D29). Every sample gets `<outdir>/<sample>/<sample>.summary.tsv`, one row built by `bin/sample_summary.py` from published files: length, circular (selected contig), source contig, rotation (`rotated`, `refined`), distinct PCGs / split PCGs / tRNAs / rRNAs in MITOS2's BED, polishing read classes (polish, NUMT-like = low_identity, partial) and mean depth (aligned bases of the polishing reads / length), homopolymer flags and rescued tRNAs; an input the sample lacks leaves its columns empty. The rows are gathered, sorted by sample, into `<outdir>/pipeline_info/summary.tsv`. |
| RPT-02 | The sample summary also reports (developer, 2026-11-30), from the polishing reads mapped to the doubled draft (POL-04) and the filtered-read statistics (nanoq): `min_depth` (lowest depth of the polishing reads, folded onto the circle), `junction_reads` (polishing reads crossing the draft's end-to-start point by at least min(100, length / 4) bp on each side) and `mito_read_share` (polishing reads / filtered reads). Columns stay empty when the sample has no such input (no read-selecting polisher, no read filter). |
| RPT-03 | Every sample of the samplesheet gets a summary row (developer, 2026-12-01): a sample with neither a mitogenome nor a partial result (ASM-12) gets a row (RPT-01 columns) with `source` `failed_assembly` (dropped at the assembly gather, ASM-14) or `failed` (any other failure), the other fields empty, published as `<outdir>/<sample>/<sample>.summary.tsv` and gathered in `pipeline_info/summary.tsv`. |

## 16. M4 — NUMT module

Generic version of the Magnan NUMT analyses (F192 §8d, F193, M25; D37).
Reports only: nothing here changes the mitogenome. Switched on per
platform by the optional `numt` map of its entry in
`conf/platforms.config` (`landscape`, `sites`, each true or false; absent:
none), kept out of the sample's `meta` like `curation` (RPR-09).

| ID     | Specification |
| ------ | ------------- |
| NUM-01 | **Switches** (D37). A `numt` map names only `landscape`, `sites`, `coi` (COI-01), each true or false; a module switched on must be in the entry's optional `suitable.numt` list (absent: none suits); else startup fails, naming the platform. Shipped: off for every platform; `suitable.numt` is `landscape`, `sites`, `coi` for ONT, PacBio CLR and HiFi, `landscape` for Illumina. `sites` needs `--nuclear_reference` (FASTA, gzipped or not, default none): a samplesheet platform with `numt.sites` true and no such file, or a missing file, fails at startup. |
| NUM-02 | **Read classes.** With any `numt` module on, the sample's filtered reads (QC; for a long+short sample, the long reads) are mapped to the final mitogenome doubled end to end (POL-04) with the platform's preset (`minimap2 -c --cs --secondary=no`, PAF sorted, RPR-04; the cs tag serves COI-03). `bin/numt_classes.py` keeps, per read, the alignment with the longest block (ties: more matches, then the first); identity = matches / block length. `mt`: identity ≥ the platform's `polish_min_identity` and block ≥ 500; `numt_like`: identity below it and block ≥ 300; else `other`. Published as `<outdir>/<sample>/numt/<sample>.read_classes.tsv` (read, read length, aligned query span, identity, block length, target start and end folded onto the circle, class), sorted by read. |
| NUM-03 | **NUMT landscape.** With `numt.landscape`, `bin/numt_landscape.py` folds onto the circle the depth of the `mt` reads (all their alignments) and of the `numt_like` reads (their alignments below the identity cut, block ≥ 100), and reports per region: name, 1-based start and end, mean mt depth, mean NUMT depth, their ratio, median identity of the NUMT alignments centred in it. Regions: the genes of the final annotation (`<sample>.mitogenome.bed`, CUR-09; developer, 2026-12-14; its `control_region` row is ignored like the origins), pieces merged by name (up to the first `(`, `-` or `_`), tRNAs and origins without a row, plus `noncoding`, the longest stretch no gene or tRNA covers (origins ignored; it may wrap around position 1); rows sorted by start, after a first row `all` (the whole mitogenome); with `--skip_annotation`, `all` only. Published as `<sample>.numt_landscape.tsv` in `numt/`. |
| NUM-04 | **The reference.** With `numt.sites`, the final mitogenome is mapped to `--nuclear_reference` (platform preset, as NUM-02); `bin/mito_copy_mask.py` groups the alignments into regions (on one contig, less than a mitogenome length apart: a copy with another start aligns in two pieces); of the regions covering ≥ 50% of the mitogenome, the one with the most matched bases is the mito copy, whatever its identity (a congener's own mitogenome: M25 vs *D. orientalis*, 85%; developer, 2026-12-09), masked for NUM-06 and NUM-08 and listed in `<sample>.reference_mito_copy.tsv` (contig, start, end, identity; empty file when none). `makeblastdb` indexes the reference once per run; `blastn -task dc-megablast -evalue 1e-5` of the final mitogenome against it, tabular, sorted, minus the masked copy, is `<sample>.reference_numts.tsv`. |
| NUM-05 | **Flanks.** `bin/numt_flanks.py` reads the NUM-02 alignments: a read whose alignments to the mitogenome cover ≥ 300 bp in all, and which is not an `mt` read shorter than 500 aligned bases, gives a left flank (read start to its first aligned base) and a right flank (last aligned base to read end) when that flank is ≥ 300 bp. Per flank: read length, side, length, the edge alignment's strand, mito junction position (folded, 1-based), the read's identity over all its alignments, aligned length, and the read's `ch`, `st`, `du`, `pi` header tags (empty when absent). Outputs `<sample>.flanks.tsv` (sorted by flank id); the flank sequences stay in the work directory. Flanks with a dc-megablast hit ≥ 80 bp to the final mitogenome (still mito-like) are left out of NUM-06. |
| NUM-06 | **Junctions and sites.** The flanks are mapped to the reference (platform preset, as NUM-02). `bin/numt_sites.py`: per flank, among its alignments with MAPQ ≥ 20, outside the masked copy, reaching within 50 bp of the junction end, the one with the most matches gives the genome junction position. Junctions are clustered per (contig, relative strand) by single linkage (≤ 100 bp on the genome, ≤ 100 bp on the circular mito); a cluster needs ≥ 2 molecules (NUM-07); clusters on one contig within 20 kb make a site. Per site: id (`S001` by contig and position), contig, start, end, junctions, reads, molecules, channels, mito junction positions, median identity, longest mito segment, `both_ends` (≥ 2 junctions), `in_reference` (a NUM-04 hit within 500 bp) and that hit's identity. Published: `<sample>.numt_sites.tsv` and `<sample>.numt_site_reads.tsv` (site, read, side, contig, genome position, mito position, identity). |
| NUM-07 | **Molecule controls** (D37). Two reads are one molecule when they share a `pi` tag (pieces of a split read), or are on the same channel with the second starting ≤ 10 s after the first ends (`st` + `du`) and lengths within 10% (a duplex pair). A site is kept when its reads come from ≥ 2 channels. Reads without `ch`/`st`: every read is a molecule, no channel filter, and the site table's `molecule_control` column says `none` (else `channels`). |
| NUM-08 | **Nuclear depth.** With `numt.sites`, the filtered reads are mapped to the reference (`--secondary=no`, platform preset); `bin/nuclear_depth.py` leaves out the reads with a NUM-02 alignment and sums the aligned bases of the others' primary and supplementary alignments with MAPQ ≥ 20, outside the masked copy, over the full 100 kb windows of the contigs ≥ 1 Mb (of all contigs when none is), windows overlapping the masked copy left out: `<sample>.nuclear_depth.tsv` with the windows, median and quartiles. The median is *d*, the haploid nuclear depth (COI-05). |

## 17. M4 — COI module

The reads that span a marker region: mito haplotype against NUMT copies
(D38). Switched on by `numt.coi` (NUM-01); it uses the NUM-02 classes.

| ID     | Specification |
| ------ | ------------- |
| COI-01 | **Parameters.** `--coi_primers`: FASTA of two primers, forward then reverse, 5'→3', IUPAC codes (inosine as `N`); default `assets/coi/leray_primers.fa` (mlCOIintF, jgHCO2198). `--coi_references`: optional FASTA (default none). `--coi_mito_identity` (0.95), `--coi_min_identity` (0.93), `--coi_cluster_identity` (0.95): numbers in (0, 1]. A primer file without exactly two sequences, a missing file or a value out of range fails at startup. |
| COI-02 | **Region.** `bin/coi_region.py` finds each primer on the final mitogenome (forward primer on +, reverse primer's reverse complement, circular), the best match with at most 3 mismatches (IUPAC-aware); the amplicon is the sequence between them, primers excluded. `<outdir>/<sample>/coi/<sample>.coi_region.tsv`: primer, start, end, strand, mismatches, and the amplicon's span; the amplicon FASTA beside it. A primer not found: the table says `not_found` and COI stops for that sample (the sample does not fail). |
| COI-03 | **Spanning reads.** `bin/coi_extract.py` takes each read's first NUM-02 alignment (cs tag) covering both primer sites, on either copy of the doubled mitogenome, and cuts from it the amplicon (read bases between the primer sites; an insertion goes with the position before it) and the two primer sites, on the mitogenome's strand, and counts each primer's mismatches against the primer itself (IUPAC-aware; a substituted or deleted position, and each inserted base, count one) and the distance of the mismatch closest to the primer's 3' end. Outputs `<sample>.coi_reads.fa` and `<sample>.coi_reads.tsv`, sorted by read. |
| COI-04 | **Assignment.** `vsearch --usearch_global` of the amplicons against the sample's amplicon (`<sample>_mito`) and the `--coi_references` (`--id` the lower of the two cuts, `--maxaccepts 0 --maxrejects 0 --qmask none --dbmask none`, sorted); `bin/coi_assign.py`: `mito` when the best hit (ties: the sample's amplicon, then by name) is the sample's amplicon at ≥ `--coi_mito_identity`; else the best reference at ≥ `--coi_min_identity`; every other read goes to `vsearch --cluster_size --id <coi_cluster_identity> --qmask none --threads 1`, its clusters named `C01`, `C02`, … by size then name. |
| COI-05 | **Copies.** `bin/coi_table.py`, one row per group (`mito`, reference, cluster): reads, median identity to the group's sequence, and, when NUM-08 ran, copies per diploid genome = 2 × (reads / f) / d, with f = `mito` reads / mean mt depth over the amplicon (NUM-03's folding); the `mito` row gives f, d and the mtDNA copies per diploid genome (2 × depth / d). Columns empty without d. `<sample>.coi_groups.tsv`, `mito` first, then by reads, then by name. |
| COI-06 | **Primer bias.** The group table also gives, per primer, the median mismatches of its reads at the primer site and the share of reads with a mismatch within 5 bases of the primer's 3' end. |

## 13. Observations (`OBS`)

Facts about third-party tools that the pipeline works around but cannot
assert (status `n/a` in the coverage table).

| ID     | Observation |
| ------ | ----------- |
| OBS-01 | **MEGAHIT** (1.2.9) takes no seed and is non-deterministic on several threads: two runs on 4 threads give the same total length but other contigs, and 4 vs 1 thread differ; two runs with `-t 1` are identical (D03, *D. kohli* ERR8136047, first 1 M pairs). The pipeline runs it on one thread (`RPR-06`). |
