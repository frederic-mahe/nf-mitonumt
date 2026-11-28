# Open questions / blocked spec items

Each entry is a decision the workflow cannot make for itself. While a
question is `open`, the spec IDs it lists cannot have a green test —
they show as `blocked` in [`tests/COVERAGE.md`](tests/COVERAGE.md).

When a decision lands, record the resolution **inline** (do not delete
the entry) and update the matching IDs in
[`SPECIFICATIONS.md`](SPECIFICATIONS.md) in the same commit.

| Status | |
|--------|---|
| `open` | nobody has answered yet |
| `proposed` | a draft answer exists, awaiting confirmation |
| `resolved` | answer is final; spec and tests reflect it |

---

## Resolved at kick-off (2026-11-28)

| Topic | Resolution |
|---|---|
| Name, owner, licence | `nf-mitonumt`, `github.com/frederic-mahe/nf-mitonumt`, GPL-3 |
| Python test runner | pytest |
| F192 data | private until publication; never in the repository or CI |
| Flye `--deterministic` | on by default (`RPR-03`) |
| MITOS2 reference data | a required path parameter for now, no download (`PRM-05`) |
| Conventions | nf-pore2taxa's: `FAM-NN` IDs, coverage gate, `tests/run_all.sh`, stub run, demo apart from fixtures |

---

## D01 — Which public mitogenome seeds the demo?

**Affects:** `DEM-02`, `RPR-05`
**Status:** `resolved` (2026-11-28) — *Ooceraea biroi* RefSeq mitogenome
(accession and annotation quality to confirm when building the demo).
Confirmed 2026-11-28: **NC_137528.1**, 17,349 bp, circular, RefSeq from a
whole-genome-shotgun assembly (created 2026-03-10). Its annotation lists
the 13 protein-coding genes only (no tRNA or rRNA features): enough for a
demo seed, not a reference annotation.

A RefSeq ant mitogenome (e.g. *Ooceraea biroi*, a doryline, closest
public relative of *Dorylus*) with a permissive reuse status. Proposed:
*O. biroi*; to confirm the accession and its length/annotation quality.

## D02 — Parameter validation: by hand or nf-schema?

**Affects:** `PRM-01`..`PRM-04`
**Status:** `resolved` (2026-11-28) — by hand, as nf-pore2taxa (its D06): no plugin to
pre-seed on air-gapped compute nodes. nf-metabarcoding chose nf-schema.

## D03 — Seed audit: which tools are non-deterministic?

**Affects:** `RPR-02`, `RPR-06`
**Status:** `open` — scheduled (developer, 2026-11-28): first task of
M1, on the developer's workstation: each tool twice, and with 1 vs N
threads, on the demo dataset; verdicts recorded here, then `RPR-06`.

Checked 2026-11-28 on installed versions: seed options in rasusa,
autocycler subsample, seqkit sample, vsearch (`--randseed`); Flye has
`--deterministic`; myloasm warns that one option makes results
non-deterministic (never set it). No seed found for metaMDBG, Raven,
MEGAHIT, DIAMOND, minimap2, medaka. GetOrganelle `--random-seed` to
confirm. To do: run each twice and with 1 vs N threads on the demo, and
record the verdict here.

## D04 — Containers: Wave from conda, or prebuilt images?

**Affects:** `ENV-01`..`ENV-03`, `CLU-01`
**Status:** `resolved` (2026-11-28) — (b) prebuilt pinned images per
module; conda files kept for `-profile conda`.

Options: (a) Wave builds images from each module's conda file
(nf-metabarcoding; needs network at run time); (b) prebuilt BioContainers
/ Seqera community images pinned by tag in each module (works offline
once pulled). medaka and ClairS-TO have official images. Proposed: (b),
with the conda file kept for `-profile conda`.

## D05 — Oldest supported Nextflow

**Affects:** `WF-02`, `CLU-02`
**Status:** `resolved` (2026-11-28) — 25.10.x, as in the nf-pore2taxa CI matrix.

## D06 — Bait proteins: shipped or user-supplied?

**Affects:** `RCR-*` (M1)
**Status:** `resolved` (2026-11-28) — shipped Hymenoptera default in
`assets/`, overridable with `--bait_proteins`; a helper script builds
bait sets for other taxa (outside the run).

The DIAMOND bait (13 PCG proteins of RefSeq Hymenoptera mitogenomes) is
small. Ship a default in `assets/` (taxon-specific, reproducible) and
accept `--bait_proteins` to override, or require it? A helper script to
build a bait set for any taxon (outside the run) is needed either way.

## D07 — Assemblies (FASTA) as input?

**Affects:** none yet
**Status:** `open` — deferred. The *D. orientalis* case (mitogenome
buried in a nuclear scaffold) argues for a depth/circularity check when
the input is an assembly; not before M2.

## D08 — Per-sample isolation (`WF-05`) against a non-zero exit (`WF-04`)

**Affects:** `WF-04`, `WF-05`
**Status:** `resolved` (2026-11-28) — (b). Every process defaults to
`errorStrategy 'ignore'` (after the 137..140 retries), so the other
samples finish and publish; `workflow.failOnIgnore = true` (built into
Nextflow, checked on 25.10.2 and 26.10.4) turns any ignored failure into
a non-zero exit, so no hand-written `onComplete` check is needed. The
failed task, tagged with the sample, is named in the log. A sample with
one failed subset assembly is dropped (incomplete `groupTuple` groups are
discarded), never assembled from fewer assemblies. Tests:
`config/sample_isolation.bats` (`WF-05`), `config/exit_status.bats`
(`WF-04`, unchanged).

`WF-04` asks for a non-zero exit on *any* process failure; `WF-05` asks
that a failure in one sample's assembly leave the other samples'
published outputs unaltered. With Nextflow's `terminate` (the current
default), a failure stops the run, so the other samples' outputs may be
missing (altered, in the sense of `WF-05`). With `ignore`, the other
samples complete, but Nextflow then exits 0, against `WF-04`. Options:

- (a) `terminate` everywhere: `WF-04` holds; reword `WF-05` to "a failure
  never leaves a *partial or wrong* output for another sample" (outputs
  may be missing, never corrupt).
- (b) `ignore` for per-sample steps, plus an `onComplete` check that
  turns ignored failures into a non-zero exit and names the failed
  samples (needs a test that the exit status really changes on 25.10 and
  on the latest Nextflow).
- (c) `finish`: running tasks complete, nothing new is scheduled. Same
  outcome as (a) for samples not yet started.

M0 keeps (a)'s behaviour (`terminate`); `WF-04` is tested, `WF-05` waits
for this decision.

## D09 — Where the samplesheet is parsed

**Affects:** `WF-03`, `SS-*`
**Status:** `resolved` (2026-11-28) — at startup, on the launch host:
`main.nf` runs `python3 bin/parse_samplesheet.py` before the workflow
starts and folds its errors into the single "Parameter validation failed"
report. Requires `python3` >= 3.10 where Nextflow runs. The parser output
(one row per sample) has the columns `sample, biosample, platform,
reads_1, reads_2, sr_reads_1, sr_reads_2, genetic_code`; for a long+short
pair, `platform` and `reads_1` are the long reads', `sr_reads_*` the short
reads'. The `biosample` column is required but may be empty on a
single-row sample; two rows of one sample with different `genetic_code`
values are rejected (an empty cell counts as `--genetic_code`).

## D10 — Draft of a short-read sample with several assemblers

**Affects:** `PLT-01`, `PLT-03`, `ASM-*` (M2)
**Status:** `resolved` (2026-11-28) — GetOrganelle's assembly when it
is circular; otherwise the longest MEGAHIT contig that matches the
mitochondrial reference. A `bin/` selection script, with its own spec
IDs, in M2; the M0 `consensus: 'first'` stand-in stays until then.

Autocycler builds the consensus of long-read assemblies. For short reads
(GetOrganelle, MEGAHIT), no consensus tool is planned, and how the draft
is chosen among the assemblies (circular GetOrganelle path first? depth?
length?) is not specified. M0 uses a `consensus: 'first'` entry in
`conf/platforms.config`: the first listed assembler's output is the
draft. To decide before M2.

## D11 — Platform dispatch table for M0

**Affects:** `PLT-01`..`PLT-04`
**Status:** `resolved` (2026-11-28) — from the Magnan proposal §11.2:

| platform | preset | min identity | assemblers | polisher |
|---|---|---|---|---|
| `ont` | `map-ont` | 0.95 | flye, raven, metamdbg, myloasm | medaka |
| `pacbio_clr` | `map-pb` | 0.85 | flye, raven, canu | racon (2 rounds) |
| `pacbio_hifi` | `map-hifi` | 0.99 | hifiasm, flye | none |
| `illumina` | `sr` | 0.98 | getorganelle, megahit | polypolish + pypolca |

Long-read consensus: Autocycler (`autocycler subsample --seed`); short-read
polishing of a long+short pair: Polypolish + pypolca. Beyond the four keys
`PLT-01` names, each entry carries `consensus` (D10) and `read_type_args`
(per-tool read-type options such as Flye `--nano-hq`), so that no module
tests a platform name. M0 modules carry real (draft) command lines,
exercised for real from M1/M2; the M0 suite runs their stubs.

## D12 — Overrides that make no sense for some platforms

**Affects:** `PLT-02`
**Status:** `resolved` (2026-11-28) — (b). Each entry of
`conf/platforms.config` carries a `suitable` map (`assemblers`,
`polishers`, `mapping_presets`); startup validation rejects an override
that falls outside the lists of any platform present in the samplesheet,
in the aggregated report. The broad table was chosen by the developer
(every tool known to handle the read type; myloasm left out for HiFi
until its module passes `--hifi`). A long+short pair counts as its
long-read platform. Tests: `PLT-01e..h`, `PLT-02f..k`; `PLT-02c` moved to
a long-read-only samplesheet (developer's approval).

`PLT-02` applies an override to every sample of the run. In a mixed run,
`--assemblers flye` also gives Flye to the Illumina samples, and
`--polisher medaka` gives Medaka to them; `--polisher polypolish_pypolca`
on a long+short pair would send the sample through the short-read steps
twice. M0 implements `PLT-02` as written and does not check
compatibility. Options: (a) keep, document "one platform per run when
overriding"; (b) reject an override that names a tool not suitable for a
platform present in the samplesheet (needs a compatibility table in
`conf/platforms.config`); (c) per-platform overrides
(`--ont_assemblers` …).
