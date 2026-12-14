# Spec coverage

One row per spec ID declared in
[`../SPECIFICATIONS.md`](../SPECIFICATIONS.md), mapped to the test(s) that
cite it. **Status:**

| Status | Meaning |
| ------ | ------- |
| `done` | a test cites this ID and passes |
| `red` | the test exists and fails — the TDD step-3 state, before the code |
| `TODO` | no test yet |
| `n/a` | not an assertable behaviour (the `OBS` entries) |
| `blocked` | needs a decision first; see [`../DECISIONS.md`](../DECISIONS.md) |

Working test-first, a new spec passes through `red` on its way to `done`:
add the row, write the failing test, then implement. The gate reports `red`
and `blocked` rows without failing on them.

`bash tests/coverage-gate.sh` enforces the triangle: every declared ID
appears here, every ID cited from `tests/` is declared, nothing here is
undeclared, every row marked `done` is really cited by a test, and every
status is one of the five above. Add a row when you add a spec, in the
same commit. Test paths are relative to `tests/`.


## 1. Top-level workflow (`main.nf`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `WF-01` | `nextflow run main.nf --help` exits 0 and prints the usage block, without requiring `--... | `config/help.bats` | done |
| `WF-02` | `main.nf` compiles on every Nextflow release `manifest.nextflowVersion` admits, includi... | `config/compile.bats` | done |
| `WF-03` | Startup validation aborts before any process runs, with one aggregated `Parameter valid... | `config/params.bats` | done |
| `WF-04` | The workflow exits 0 on the happy path and non-zero on any process failure. | `config/exit_status.bats`, `config/shell.bats` | done |
| `WF-05` | Each sample is processed independently: a failure in one sample's assembly does not alt... | `config/sample_isolation.bats` | done |

## 2. Samplesheet (`--input`, `bin/parse_samplesheet.py`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `SS-01` | CSV and TSV are accepted (detected from the header); a header with missing required col... | `python/test_parse_samplesheet.py` | done |
| `SS-02` | `platform` is one of `ont`, `pacbio_clr`, `pacbio_hifi`, `illumina`; any other value is... | `python/test_parse_samplesheet.py` | done |
| `SS-03` | `sample` matches `^[A-Za-z0-9][A-Za-z0-9_.-]*$` (it becomes a file name prefix); duplic... | `python/test_parse_samplesheet.py` | done |
| `SS-04` | `reads_1` must exist; `reads_2` is optional for `illumina` (single-end allowed) and mus... | `python/test_parse_samplesheet.py` | done |
| `SS-05` | A sample has at most one long-read row and at most one short-read row. Two rows with th... | `python/test_parse_samplesheet.py` | done |
| `SS-06` | Biosample guard. Two rows combined under one `sample` must carry the same non-empty `bi... | `python/test_parse_samplesheet.py`, `config/params.bats` | done |
| `SS-07` | `genetic_code`, when given, is an integer of the NCBI translation tables; invalid value... | `python/test_parse_samplesheet.py`, `config/params.bats` | done |
| `SS-08` | The parser's normalised output (one row per sample, platform-resolved) is byte-identica... | `python/test_parse_samplesheet.py` | done |

## 3. Parameter surface

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PRM-01` | An undeclared parameter aborts at startup, with the nearest declared name suggested whe... | `config/params.bats` | done |
| `PRM-02` | The list of known parameters matches the parameters declared in `nextflow.config` and `... | `config/known_params.bats` | done |
| `PRM-03` | Every parameter `main.nf` reads has a default in `nextflow.config`; a default run emits... | `config/declared_params.bats` | done |
| `PRM-04` | Booleans given on the command line as strings (`'true'`/`'false'`) are coerced; any oth... | `config/params.bats` | done |
| `PRM-05` | `--mitos_refdata` is required unless `--skip_annotation` is set; the path must exist (d... | `config/params.bats` | done |
| `PRM-06` | `--outdir` is required. | `config/params.bats` | done |
| `PRM-07` | `--getorganelle_db` (optional) is a GetOrganelle database directory (SeedDatabase, Label... | `config/short_reads.bats` | done |
| `PRM-08` | A path option given without a value (`--input`, `--outdir`, `--mitos_refdata`, `--getorganel... | `config/empty_options.bats` | done |

## 4. Platform dispatch (`conf/platforms.config`)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PLT-01` | Every platform in SS-02 has a complete entry in `conf/platforms.config`: read-mapping p... | `config/platforms.bats` | done |
| `PLT-02` | The per-platform values are overridable from the command line (`--assemblers`, `--polis... | `config/platforms.bats` | done |
| `PLT-03` | Under `-stub-run`, each platform drives exactly the processes its entry names (checked... | `config/platforms.bats` | done |
| `PLT-04` | An assembler name not implemented by a module is rejected at startup, listing the valid... | `config/platforms.bats` | done |

## 5. Reproducibility

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `RPR-01` | `--seed` is a non-negative integer, default `1`; anything else is rejected at startup. | `config/params.bats` | done |
| `RPR-02` | Seed propagation. Under `-stub-run --seed 42`, the `.command.sh` of every process wrapp... | `config/reproducibility.bats` | done |
| `RPR-03` | Flye runs with `--deterministic` by default; `--flye_deterministic false` removes it (d... | `config/reproducibility.bats` | done |
| `RPR-04` | Outputs whose record order depends on the thread count (minimap2 PAF/SAM, DIAMOND tabul... | `config/reproducibility.bats` | done |
| `RPR-05` | Two runs of `-profile demo` with the same seed produce byte-identical final mitogenome... | `config/demo_run.bats` (needs `NFM_DEMO_ENGINE`, `NFM_MITOS_REFDATA`) | done |
| `RPR-06` | Tools that remain non-deterministic at fixed seed and threads are listed in `OBS` with... | `config/thread_pinning.bats` | done |
| `RPR-07` | The seed used is written to `pipeline_info/params.json` and to the run summary printed... | `config/reproducibility.bats` | done |
| `RPR-08` | `-resume` reruns a task whose command line changed (an edited `*_command()` function, a... | `config/resume_cache.bats` | done |
| `RPR-09` | Switching a curation module on or off (`curation` in a platform entry) reruns, on `-res... | `config/resume_curation.bats` | done |

## 6. Environments

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `ENV-01` | Every module that runs an external tool declares its own environment file with exact ve... | `config/environments.bats` | done |
| `ENV-02` | medaka, MITOS2 and devider each live in an environment that contains no other assembler... | `config/environments.bats` | done |
| `ENV-03` | The tool versions installed by CI equal the module pins (drift guard). | `config/environments.bats` | done |

## 7. Provenance

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `PRV-01` | `pipeline_info/software_versions.yml` lists every tool that ran, with its version, grou... | `python/test_collect_versions.py`, `config/provenance.bats` | done |
| `PRV-02` | `pipeline_info/params.json` holds the resolved parameters, including per-platform value... | `config/provenance.bats` | done |
| `PRV-03` | Execution report, timeline, trace and DAG are written under `pipeline_info/`, also unde... | `config/provenance.bats` | done |

## 8. Output layout

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `OUT-01` | All results land under `--outdir`; nothing is written beside the input reads. | `config/outdir.bats` | done |
| `OUT-02` | Per-sample results sit in `<outdir>/<sample>/` with fixed sub-directories (to be listed... | `config/outdir.bats` | done |
| `OUT-03` | `--publish_mode` accepts `copy`, `link`, `symlink`, `rellink`; default `copy`. | `config/params.bats`, `config/outdir.bats` | done |

## 9. Profiles

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `CLU-01` | `-profile docker`, `podman`, `apptainer`, `singularity` and `conda` each resolve (`next... | `config/profiles.bats` | done |
| `CLU-02` | The cluster profiles vendored from nf-pore2taxa resolve on the oldest supported and the... | `config/profiles.bats` | done |

## 10. Stub run and demo

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `STB-01` | Every process that invokes an external tool declares a `stub:`. Exempt: pure standard-l... | `check-stub-run.sh` | done |
| `STB-02` | `nextflow run main.nf -profile demo -stub-run` completes with every external tool shado... | `check-stub-run.sh` | done |
| `STB-03` | No process reaches a real tool, checked independently of the exit status. | `check-stub-run.sh` | done |
| `STB-04` | The declared outputs are published under the stub run (structure only). | `check-stub-run.sh` | done |
| `STB-05` | A four-row samplesheet (one per platform) plus one long+short pair runs under `-stub-ru... | `check-stub-run.sh` | done |
| `DEM-01` | `nextflow run main.nf -profile demo,<engine> --mitos_refdata <path>` runs from a fresh... | `config/demo_run.bats` (needs `NFM_DEMO_ENGINE`, `NFM_MITOS_REFDATA`) | done |
| `DEM-02` | The demo dataset is committed, synthetic and built by `assets/demo/make_demo.sh` with a... | `config/demo.bats` | done |
| `DEM-03` | Re-running `make_demo.sh` reproduces the committed files byte for byte. | `config/demo.bats` | done |
| `DEM-04` | The demo completes in under 10 minutes on 4 CPUs / 8 GB RAM. | `config/demo_run.bats` (needs `NFM_DEMO_ENGINE`, `NFM_MITOS_REFDATA`) | done |
| `DEM-05` | On the demo, the NUMT-like reads are excluded from polishing (structural check on the p... | `config/demo_polish.bats` | done |

## 11. Out of scope (will not be tested)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|

## 12. M1 — ONT path (and M2, M3)

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `QC-01` | Reads of a platform whose `preprocess.filter` is `chopper` (ONT) are filtered with `cho... | `config/qc.bats` | done |
| `QC-02` | `nanoq` statistics (reads, bases, N50, mean quality) of the reads before and after filt... | `config/qc.bats` | done |
| `QC-03` | `--min_read_quality` is a non-negative number and `--min_read_length` a positive intege... | `config/qc.bats` | done |
| `QC-04` | Reads of a platform whose `preprocess.filter` is `length` (PacBio CLR) are filtered wit... | `config/qc.bats` | done |
| `RCR-01` | Protein bait (R1 of §4.1; R3 is not in M1, D18). The filtered reads are searched with `... | `config/recruitment.bats` | done |
| `RCR-02` | Nucleotide bait (optional). When `--bait_nucleotides <fasta>` is given, the filtered re... | `config/recruitment.bats` | done |
| `RCR-03` | The candidate read set is the union of the read IDs hit by the baits, computed by `bin/... | `python/test_merge_read_ids.py` | done |
| `RCR-04` | On a platform whose `preprocess.recruit` is true (the long-read platforms; D14), only t... | `config/recruitment.bats` | done |
| `RCR-05` | `--bait_proteins` and `--bait_nucleotides` must exist when given; the shipped default i... | `python/test_baits.py`, `config/recruitment.bats` | done |
| `RCR-06` | On a platform whose `preprocess.min_bait_density` is above 0 (PacBio CLR: 0.4; absent o... | `python/test_filter_bait_density.py`, `config/bait_density.bats` | done |
| `RCR-07` | An optional platform key `reads_from: [assembler: source]` makes an assembler assemble t... | `config/short_reads.bats` | done |
| `RCR-08` | The nucleotide-bait hits (RCR-02) are filtered before they recruit (D18): `bin/filter_b... | `python/test_filter_bait_hits.py`, `config/bait_filter.bats` | done |
| `ASM-01` | Arm B of §4.2 is the M0 `ASSEMBLE` subworkflow run on the candidate reads (RCR-04): sub... | `config/recruitment.bats` | done |
| `ASM-02` | Mito contig selection (D20). The draft's contigs are searched with `diamond blastx` on ... | `python/test_select_mito_contig.py`, `config/assembly.bats` | done |
| `ASM-03` | The selection thresholds default to 14,000–25,000 bp and 10 PCGs (§4.2); lengths must ... | `python/test_select_mito_contig.py`, `config/assembly.bats` | done |
| `ASM-04` | Before the Autocycler consensus, an assembly with no sequence (an empty FASTA, as an as... | `config/empty_assemblies.bats` | done |
| `ASM-05` | Canu runs with `corOutCoverage=999`: every read is corrected, not only the longest up t... | `config/assembly.bats` | done |
| `ASM-06` | Consensus `select` (PacBio CLR, D24): each assembler of the platform runs once on all c... | `python/test_pool_assemblies.py`, `config/assembly.bats` | done |
| `ASM-07` | Canu runs on any thread count, one included: every Canu step (`cor`, `obtovl`, `utgovl`,... | `config/canu_threads.bats` | done |
| `ASM-08` | **Short reads** (D10 amended, accepted): Illumina uses consensus `select` (ASM-06): GetO... | `config/short_reads.bats` | done |
| `ASM-09` | GetOrganelle runs with `--reduce-reads-for-coverage` set to `--getorganelle_coverage` (defa... | `config/short_reads.bats` | done |
| `ASM-10` | **Read-clipping check** (D33). With `clip_check: true` in the sample's platform entry, b... | `python/test_score_clipping.py`, `python/test_select_mito_contig_clipping.py`, `config/clip_check.bats` | done |
| `ASM-11` | **Unique names in the pool** (developer, 2026-12-01). When a contig name (the header's f... | `python/test_pool_assemblies_paths.py` | done |
| `ASM-12` | **Partial result** (developer, 2026-12-01; *D. braunsi*, two AT-rich dropouts). When the ... | `python/test_partial_pieces.py`, `config/partial.bats` | done |
| `ASM-13` | Canu keeps every read the QC kept (developer, 2026-12-01; CH2061, short ONT reads, Canu f... | `config/canu_length.bats` | done |
| `ASM-14` | **A failed assembler is left out** (developer, 2026-12-01, amends D08; CH2061: Canu fail... | `config/failed_assembler.bats` | done |
| `POL-01` | Selection rule (D17). `bin/select_polish_reads.py` reads the PAF of all filtered reads ... | `python/test_select_polish_reads.py``, `config/polishing.bats` | done |
| `POL-02` | Every read in the PAF gets one row of `<sample>.polish_reads.tsv` (read, length, aligne... | `python/test_select_polish_reads.py` | done |
| `POL-03` | The selection is deterministic: the same PAF lines in any order give byte-identical out... | `python/test_select_polish_reads.py` | done |
| `POL-04` | The draft is doubled (two copies, end to end) by `bin/double_sequence.py` before the se... | `python/test_double_sequence.py`, `config/polishing.bats` | done |
| `POL-05` | The polisher (Medaka, Racon; Polypolish for Illumina) receives only the selected reads,... | `config/polishing.bats` | done |
| `POL-06` | `--polish_min_aligned_fraction` is a number in (0, 1]; anything else is rejected at sta... | `config/polishing.bats` | done |
| `POL-07` | Paired short reads (two read files) are mapped as pairs, and minimap2 names the mates `... | `python/test_select_polish_reads.py`, `config/polishing.bats` | done |
| `POL-08` | **PacBio CLR** (D26): no long-read polisher by default (`polisher: 'none'` in `conf/p... | `config/clr_polishing.bats` | done |
| `POL-09` | **Short reads of a long+short pair** (SRP, SS-05; developer, 2026-11-30, option (a)). The ... | `python/test_parse_samplesheet_srp.py`, `config/srp_selection.bats` | done |
| `FIN-01` | The polished mitogenome (rotation after polishing, to *cox1*: D16) is searched with `di... | `python/test_rotate_mitogenome.py`, `config/rotation_annotation.bats` | done |
| `FIN-02` | Rotation only rotates and reverse-complements: the output has the input's length and, a... | `python/test_rotate_mitogenome.py` | done |
| `FIN-03` | With no *cox1* hit, the sequence is published unrotated and a warning names the sample;... | `python/test_rotate_mitogenome.py`, `config/rotation_annotation.bats` | done |
| `FIN-04` | When annotation runs, MITOS2 first annotates the rotated sequence (this pass is not pub... | `python/test_refine_rotation.py`, `config/rotation_annotation.bats` | done |
| `ANN-01` | MITOS2 runs on the final mitogenome with the sample's genetic code (`-c`) and the `--mi... | `config/rotation_annotation.bats` | done |
| `ANN-02` | tRNAscan-SE 2 runs in organellar mode (`-O`) on the final mitogenome, as the second opi... | `config/rotation_annotation.bats` | done |
| `CUR-01` | **Homopolymer table** (D27). With `curation.homopolymers` true for the sample's... | `python/test_homopolymer_table.py`, `config/curation.bats` | done |
| `CUR-02` | **tRNA rescue** (D28). With `curation.trna_rescue` true and annotation on, `bin... | `python/test_trna_rescue.py`, `config/curation.bats` | done |
| `CUR-03` | **rRNA ends** (D30). With `curation.rrna_ends` true and annotation on, `bin/rr... | `python/test_rrna_ends.py`, `config/curation.bats` | done |
| `CUR-04` | **rRNA profiles** (developer, 2026-11-30). `assets/rrna/build_rrna_hmms.py` builds nucleot... | `python/test_rrna_hmms.py` | done |
| `CUR-05` | **Frame check** (D32). With `curation.frame` true for the sample's platform and an... | `python/test_frame_check.py`, `config/frame_check.bats` | done |
| `CUR-06` | **Homopolymer resolution** (D34). With `curation.resolve` true (it needs `curation.frame`; e... | `python/test_homopolymer_resolve.py`, `config/homopolymer_resolve.bats` | done |
| `CUR-07` | **Gene boundaries** (D39). With `curation.gene_ends` true for the sample's platform a... | `python/test_gene_ends.py`, `config/gene_boundaries.bats` | done |
| `CUR-08` | **Short tRNAs** (D39). With `curation.trna_realign` true for the sample's platform an... | `python/test_trna_realign.py`, `config/gene_boundaries.bats` | done |
| `CUR-09` | **Final annotation** (D39). Whenever annotation is on, `bin/final_annotation.py` writ... | `python/test_final_annotation.py`, `config/gene_boundaries.bats` | done |
| `RPT-01` | **Sample summary** (D29). Every sample gets `<outdir>/<sample>/<sample>.summary... | `python/test_sample_summary.py`, `config/report.bats` | done |
| `RPT-02` | The sample summary also reports (developer, 2026-11-30), from the polishing reads mapped... | `python/test_sample_summary.py`, `config/report.bats` | done |
| `RPT-03` | Every sample of the samplesheet gets a summary row (developer, 2026-12-01): a sample with... | `python/test_failed_summary.py`, `config/failed_assembler.bats` | done |
| `OBS-01` | **MEGAHIT** (1.2.9) takes no seed and is non-deterministic on several threads: two runs... | — | n/a |

## 16. M4 — NUMT and COI modules

| Spec | Behaviour | Test(s) | Status |
|------|-----------|---------|--------|
| `NUM-01` | **Switches** (D37). A `numt` map names only `landscape`, `sites`, `coi` (COI-01), eac... | `config/numt.bats` | done |
| `NUM-02` | **Read classes.** With any `numt` module on, the sample's filtered reads (QC; for a l... | `python/test_numt_classes.py`, `config/numt.bats` | done |
| `NUM-03` | **NUMT landscape.** With `numt.landscape`, `bin/numt_landscape.py` folds onto the cir... | `python/test_numt_landscape.py`, `config/numt.bats` | done |
| `NUM-04` | **The reference.** With `numt.sites`, the final mitogenome is mapped to `--nuclear_re... | `python/test_mito_copy_mask.py`, `config/numt.bats` | done |
| `NUM-05` | **Flanks.** `bin/numt_flanks.py` reads the NUM-02 alignments: a read whose alignments... | `python/test_numt_flanks.py`, `config/numt.bats` | done |
| `NUM-06` | **Junctions and sites.** The flanks are mapped to the reference (platform preset, as... | `python/test_numt_sites.py`, `config/numt.bats` | done |
| `NUM-07` | **Molecule controls** (D37). Two reads are one molecule when they share a `pi` tag (p... | `python/test_numt_sites.py` | done |
| `NUM-08` | **Nuclear depth.** With `numt.sites`, the filtered reads with no NUM-02 alignment are... | `python/test_nuclear_depth.py`, `config/numt.bats` | done |
| `COI-01` | **Parameters.** `--coi_primers`: FASTA of two primers, forward then reverse, 5'→3', I... | `config/coi.bats` | done |
| `COI-02` | **Region.** `bin/coi_region.py` finds each primer on the final mitogenome (forward pr... | `python/test_coi_region.py`, `config/coi.bats` | done |
| `COI-03` | **Spanning reads.** Reads with a NUM-02 alignment covering both primer sites are extr... | `python/test_coi_extract.py`, `config/coi.bats` | done |
| `COI-04` | **Assignment.** `vsearch --usearch_global` of the amplicons against the sample's ampl... | `python/test_coi_assign.py`, `config/coi.bats` | done |
| `COI-05` | **Copies.** `bin/coi_table.py`, one row per group (`mito`, reference, cluster): reads... | `python/test_coi_table.py`, `config/coi.bats` | done |
| `COI-06` | **Primer bias.** The group table also gives, per primer, the median mismatches of its... | `python/test_coi_table.py` | done |
