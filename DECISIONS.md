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
**Status:** `resolved` (2026-11-29; see the end of this entry) —
scheduled (developer, 2026-11-28): first task of M1, on the developer's workstation: each tool twice, and with 1 vs N
threads, on the demo dataset; verdicts recorded here, then `RPR-06`.

**Results (2026-11-29, demo data, on this workstation; Claude):** each
tool run twice with 4 threads and once with 1, output checksums compared.

| Tool (pinned version) | Same threads, two runs | 4 vs 1 thread |
|---|---|---|
| chopper 0.15.0 | **differs** (same reads, other order) | **differs** (order) |
| minimap2 2.31 (raw PAF) | identical | identical |
| DIAMOND 2.2.9 blastx (raw table) | identical | identical |
| seqkit 2.14.0 grep | identical | identical |
| autocycler subsample (seed 1) | identical | – (seed 2 differs, as it should) |
| Raven 1.8.3 | identical | identical |
| metaMDBG | identical | identical |
| myloasm 0.7.1 | identical | identical |
| hifiasm (`--ont`) | identical | identical |
| Racon (one round) | identical | identical |
| Medaka 2.2.2 | identical | identical |

Fix made: chopper runs with `-t 1` (output in input order; `QC-01e`).
Not audited in this table: Flye (crashes in this sandbox), Canu, the
short-read tools (see the short-read run below), Autocycler's consensus
steps on their own (covered by the whole-run check below). Small inputs can
hide thread effects; a run on F192 would be a stronger test. Status stays
`open` until Canu is audited.

**Whole-run check (2026-11-29):** the M1 chain run for real on the demo
(`-profile demo,conda`, assemblers Raven, metaMDBG, myloasm; Flye left
out, as it cannot run in the sandbox) twice from empty work directories,
once on 8 CPUs and once on 4 CPUs / 8 GB: the published mitogenome,
polishing table, contig report, recruitment counts, MITOS2 BED/GFF and
tRNAscan-SE output are byte-identical. The 4-CPU run took 179 s (DEM-04
budget: 10 min; environments prebuilt). The mitogenome equals NC_137528.1
exactly (17,349 bp, no difference), rotated; MITOS2 puts the cox1 start
6 bp before position 1 (BED start 17,343, 0-based: ATA TTT, two codons
upstream of the ATG where the DIAMOND-based start, FIN-01, puts it).
Resolved by FIN-04 (D16).

**Short-read path (2026-11-29, public *D. kohli* ERR8136047, first 1 M
pairs, real tools; Claude):** the whole Illumina chain run three times
from empty work directories, twice on 4 CPUs and once on 1 CPU; every
task's outputs compared.

| Tool (pinned version) | 4 CPUs, two runs | 4 vs 1 CPU |
|---|---|---|
| GetOrganelle 1.7.7.1 (`--random-seed 1`) | final assembly identical (SPAdes config files differ) | identical |
| MEGAHIT | **differs** (same total length, other contigs) | **differs** |
| MEGAHIT `-t 1`, two runs (outside the pipeline) | – | identical |
| bwa-mem2 2.2.1 | identical (alignments) | identical except the `@PG` line (`-t`) |
| Polypolish, pypolca | identical | identical |
| MITOS2 2.1.10 | BED/GFF identical (intermediate files differ) | identical |
| tRNAscan-SE, DIAMOND, minimap2, seqkit, our scripts | identical | identical |

The published mitogenome is byte-identical in the three runs (15,626 bp,
linear GetOrganelle scaffold, 13 PCGs, 2 rRNAs, 22 tRNAs). It matches the
Magnan GetOrganelle mitogenome (4 M pairs, 15,660 bp) at 100% over
15,596 bp; the rest is the AT-rich control region at the scaffold ends,
unresolved in both. MEGAHIT is today only D10's fallback, which M2
uses whenever GetOrganelle's path is not circular (as here): M2 must run
it with one thread, or on a recruited read set (D14) to keep that
affordable (`-t 1` on 1 M pairs: 458 s).

Found on the way, fixed: paired reads passed to minimap2 as a Groovy
list; pipe failures hidden (now `bash -euo pipefail`, WF-04e/f); mate
names `/1`, `/2` (POL-07, D21). Not fixed (M2): the GetOrganelle
environment resolves BLAST 2.5.0, which cannot read an `animal_mt`
database built by newer BLAST (v5 format); the audit used a v4 copy.

**Flye (2026-11-29, developer's workstation, outside the sandbox):**
Flye 2.9.7 `--nano-hq --genome-size 18k --deterministic` (the module's
command) on all the demo ONT reads, twice on 4 threads and once on 1:
the same `assembly.fasta` three times (9 contigs, all reads, not only the
recruited ones). Script: `~/nf-mitonumt-review/flye_audit.sh`. Same
result on CLR (`--pacbio-raw`, the 122 *orientalis* reads of D24): one
circular contig, identical three times.

**Canu (2026-11-29, Claude, in the sandbox):** Canu 2.3 with the
module's options (`genomeSize=18k corOutCoverage=999`, `-pacbio`) on the
122 *orientalis* reads of D24, twice on 4 threads and once on 1: the same
`contigs.fasta` three times (one 15,502 bp contig). Canu is
deterministic. On the way: with `maxThreads=1` Canu stops ("No available
machine configuration", steps `obtovl` and `cor` want at least 2
threads); fixed by giving every step the task's CPUs (`ASM-07`).

**Status: resolved (2026-11-29).** Every tool is audited. Only MEGAHIT
stays non-deterministic at a fixed thread count; it runs on one thread
(`RPR-06`, `OBS-01`).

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
**Status:** `resolved` (developer, 2026-11-30): the pipeline does not
accept assemblies as input for now. Was: `open` — deferred. The *D. orientalis* case (mitogenome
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

**Amended 2026-12-01 (developer, D35):** a failed assembler is left out
whole and the sample goes on with the assemblers left (ASM-14), instead of
the sample being dropped; WF-05a/c change accordingly (patch 10).

Fixed 2026-11-29 (developer's choice; found on the *orientalis* CLR run):
once the retries of an exit status in 137..140 were used up, the closure
still answered `retry` and Nextflow terminated the run, killing the other
samples' tasks. The last attempt is now ignored like any other failure
(`WF-05f`). 139 (segfault) stays in the retry range.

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

**Amendment accepted (developer, 2026-11-30; proposed by Claude the
night before):** Illumina uses consensus `select` (ASM-06's pooling, ASM-02's
rule: circular first, then more PCGs, then longer) rather than "MEGAHIT's
longest contig whenever GetOrganelle is not circular" (`ASM-08`). On
*D. kohli* ERR8136047 (first 1 M pairs), GetOrganelle gives a linear
scaffold of 15,626 bp (12 PCGs found) that is 100% identical to the
*kohli* guide over 15,596 bp, while MEGAHIT's best mito contig (on
GetOrganelle's recruited reads, D14) is 8,622 bp with 7 PCGs: the literal
D10 rule would have picked the fragment.

## D11 — Platform dispatch table for M0

**Affects:** `PLT-01`..`PLT-04`
**Status:** `resolved` (2026-11-28) — from the Magnan proposal §11.2:

| platform | preset | min identity | assemblers | polisher |
|---|---|---|---|---|
| `ont` | `map-ont` | 0.95 | flye, raven, metamdbg, myloasm | medaka |
| `pacbio_clr` | `map-pb` | 0.85 | flye, raven, canu | racon (2 rounds); `none` since D26 |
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

## M1 draft decisions (2026-11-29, overnight, awaiting review)

The developer asked for M1 to proceed autonomously overnight. Every
choice below was made by Claude where SPECIFICATIONS.md and the Magnan
proposal leave the behaviour open; each is `proposed` until the developer
confirms it. The M1 IDs (SPECIFICATIONS.md §12) rest on them.

## D13 — Where the per-platform read handling lives

**Affects:** `QC-01`, `QC-04`, `RCR-04`, `PLT-01`
**Status:** `resolved` (developer, 2026-11-29): CLR reads get a length
filter now (QC-04); fastp for short reads waits for M2.

A `preprocess` map in each entry of `conf/platforms.config`
(`filter`: `chopper` | `length` | `none`; `recruit`: true | false), checked at
startup on its own, like `suitable` (D12). Not added to `platform_keys()`
because that would change the message the reviewed `PLT-01d` test pins.
ONT filters with chopper; CLR on length only (`length`, seqkit seq:
SRA CLR reads often have no base qualities, all `!`, so a quality cut-off
would drop every read); HiFi keeps `none` (already ~Q20 or better);
Illumina keeps `none` until M2 (§11.2: fastp). The
chopper cut-offs are global parameters (`--min_read_quality 10`,
`--min_read_length 300`), not per platform.

## D14 — Which platforms recruit before assembly

**Affects:** `RCR-04`, `RCR-07`
**Status:** `resolved` (developer, 2026-11-30: accepted, on the evidence
below; proposed by Claude the night of 2026-11-29; was `deferred to M2`)

**Eight small *Dorylus* WGS runs (SRR8195314–42, 1.6–3.3 M pairs,
2026-11-30), whole pipeline:** 7 of 8 give a 15.1–15.8 kb mitogenome with
13 PCGs. MEGAHIT on GetOrganelle's reads supplies it for *D. affinis*
(15,652 bp; GetOrganelle: 2 pieces, longest 15,440) and *D. conradti*
(15,137 bp; GetOrganelle: 3 pieces, longest 13,032). For *D. mayri* the
selection rejects GetOrganelle's 26.6 kb repeat array (> 25 kb) and keeps
its 15,595 bp scaffold. *D. braunsi* fails: both assemblers split it in
the same two pieces (GetOrganelle 6,508 + 9,205; MEGAHIT 6,498 + 9,173;
6 PCGs each), a feature of the sample, not of recruitment.

The three long-read platforms recruit (§11.2: "same" for all); Illumina
does not in M1, because GetOrganelle seeds and extends from its own
`animal_mt` database, and DIAMOND blastx on tens of Gb of short reads is
costly. To revisit in M2 with the *kohli* WGS.

Caveat (2026-11-29): §11.2 does ask for short-read recruitment
(bwa-mem2/minimap2 `-x sr`), and MEGAHIT, unlike GetOrganelle, has no
recruitment of its own: without one it assembles the whole WGS run. So
M2 likely recruits for MEGAHIT, maybe not for GetOrganelle.

**Proposed (Claude, night of 2026-11-29, awaiting the developer):** no
separate recruitment step for Illumina; GetOrganelle runs on all reads
(it seeds and extends on its own), and MEGAHIT assembles the reads
GetOrganelle recruited (`RCR-07`). Measured on *kohli* ERR8136047, first
1 M pairs; truth = pairs mapping to the *kohli* guide (doubled) with
≥ 90% of the read aligned at ≥ 98% identity: 10,938 pairs.

| Recruitment | Pairs kept | Truth recalled | Precision | Time |
|---|---|---|---|---|
| DIAMOND blastx on the reads (bait proteins, either mate) | 12,527 | 6,945 (63%) | 55% | 6 s per 2 M reads, 12 threads |
| GetOrganelle's recruited reads (`extended_*.fq`) | 203,211 | 10,934 (99.96%) | 5% | by-product of its run (125 s) |

DIAMOND misses the rRNAs, the control region and the tRNAs (no protein
there), so a MEGAHIT assembly of its reads breaks there. GetOrganelle's
set is larger but small enough for MEGAHIT on one thread (RPR-06): 94 s
here, where MEGAHIT on one thread over a whole run (176 M pairs) would
take about a day.

## D15 — Arm A and the re-recruitment iteration

**Affects:** `ASM-01`
**Status:** `resolved` (developer, 2026-11-29: agreed)

M1 implements Arm B of §4.2 only (candidates → subsets → assemblers →
Autocycler), which the M0 subworkflow already wires. Arm A (Flye `--meta`
on all reads, with a mito-contig selection script) and the iteration
(remap all reads to the draft, reassemble once) are left out of M1:
both need real runs to specify (contig selection thresholds, stopping
rule). The polishing step already maps all filtered reads, so reads the
baits miss still polish.

## D16 — Rotation: target, method, order

**Affects:** `FIN-01`..`FIN-04`
**Status:** `resolved` (developer, 2026-11-29): *cox1* as position 1;
DIAMOND start first, then MITOS2's start when annotation runs.

Rotate to *cox1* (§4.4 offers trnI or cox1; §11.2 says cox1), found by
DIAMOND blastx of the polished sequence on the same bait proteins as
recruitment (no new database), after polishing. The §4.3 advice to
polish a rotated or doubled copy, so the junction is not a contig edge,
is not in M1: Medaka and Racon still see the draft's own junction.

The DIAMOND start is where the bait protein starts; insect *cox1* start
codons vary, and MITOS2 may call another one a few codons away (demo:
6 bp upstream). So, with annotation (FIN-04): a first MITOS2 pass on the
rotated sequence, unpublished; the start moves onto MITOS2's
forward-strand *cox1* start when it is at most `--rotation_max_shift`
(300) bp away, and the final sequence is annotated again. Cost: two
MITOS2 runs per sample. Without annotation the DIAMOND start stays.

Addendum (2026-12-14, after v1.0.0). MITOS2 can also start *cox1* too
late: on M25 (a *Dorylus* ant) it started 12 codons after the ATG where
the bait proteins start, and the published record began 36 bp inside
the gene. FIN-04 now refuses a downstream move when position 1 is a
start codon, the MITOS2 start is in the same reading frame and no stop
codon lies between them. Upstream moves are followed as before.

## D17 — Identity and aligned-fraction definitions

**Affects:** `POL-01`
**Status:** `resolved` (developer, 2026-11-29: agreed)

As in the F192 analysis (`final/read_best.tsv`, §8b): per read the
primary hit with the most matches; identity = PAF matches / block length
(gaps count against it); aligned fraction = query span / read length,
≥ 0.8 by default (`--polish_min_aligned_fraction`). Cut-offs are compared
exactly (fractions), inclusive.

## D18 — The third bait (R3)

**Affects:** `RCR-*`, `RCR-08`
**Status:** `resolved` (developer, 2026-11-30): no third bait; the
nucleotide bait's hits are filtered (`RCR-08`).

**Measured (2026-11-30):** mito reads = filtered reads aligned to their
own mitogenome (doubled) over ≥ 80% at ≥ 95% identity. The protein bait
(R1) recruits 84.2% of them in F192 (6,934 / 8,234) and 80.7% in F193
(snapshot 1, 1,701 / 2,109); the missed reads lie in the rRNAs and the
control region (no protein there). Both still assemble complete circular
mitogenomes, and polishing uses all filtered reads (RCR-04). F192 v3 as
`--bait_nucleotides` on F193's reads (11% divergent): every minimap2 hit
kept → 99.7% of the mito reads but 16,576 candidates (+5,820 non-mito,
reads carrying NUMT segments) and a failed assembly (one 4.4 kb circle);
hits kept only when ≥ 80% of the read aligns at ≥ 80% identity → 99.2% of
the mito reads, 10,863 candidates (+116 non-mito).

§4.1 names MitoGeneExtractor as R3, §11.2 a k-mer depth bait; neither is
in M1. R1 (DIAMOND, protein) and R2 (minimap2, nucleotide, optional
`--bait_nucleotides`, no default) are. The default bait set is the 252
RefSeq Hymenoptera mitogenomes listed on 2026-11-28 (3,274 proteins); the
*O. biroi* demo genome (NC_137528.1) is not among them (the RefSeq query
`complete genome[title]` misses it), so the demo does not recruit with
its own proteins.
Open (2026-11-29): no F192 record shows R3 was ever run (no Venn
counts, no script), so nothing yet says it is or is not needed. To
measure in the F192 acceptance test: reads that map to the final
mitogenome but that R1 + R2 did not recruit (control-region reads most
likely).

## D19 — Read extraction and files between steps

**Affects:** `RCR-04`, `POL-05`
**Status:** `resolved` (developer, 2026-11-29: agreed)

Our scripts write read IDs; `seqkit grep` (one module, two aliases)
extracts the reads, so each `bin/` script makes one decision. Reads
between steps are gzipped with `gzip -n` (no time stamp), so files are
byte-identical across runs.

## D20 — Selecting the mitogenome among the draft's contigs

**Affects:** `ASM-02`, `ASM-03`
**Status:** `resolved` (developer, 2026-11-29: agreed)

Found on the first real run of the demo (2026-11-29): Autocycler returned
two clusters, the circular mitogenome (17,349 bp, identical to
NC_137528.1) and a linear 17,427 bp nuclear contig carrying the
mito 5,000–8,000 NUMT copy at 88% identity. The recruitment baits pull
NUMT reads and their flanks, and they assemble. Without a selection,
Medaka polished both and rotation failed on a two-record FASTA.

Rule: DIAMOND on the draft (same bait database), keep a contig with
length 14–25 kb and ≥ 10 distinct PCGs (§4.2's Arm A criteria), circular
first, then more PCGs, then longer, then by name; fail the sample if none
passes; keep a linear contig with a warning. Read depth (§4.2: "depth ≫
median") is not used: it needs a mapping step before selection.

## D21 — Polishing-read selection for paired short reads

**Affects:** `POL-07`
**Status:** `resolved` (developer, 2026-11-29): both mates must pass.

Found on the first real Illumina run (*D. kohli* ERR8136047, first 1 M
pairs, 2026-11-29): minimap2 maps the two files as pairs and names the
mates `NAME/1`, `NAME/2`, while the FASTQ ID is `NAME`, so the ID list
matched nothing and Polypolish got no reads. Mates are classified one by
one (21,097 of 32,546 pass at identity ≥ 0.98, aligned ≥ 0.8). Options
were: both mates, either mate, mates as unpaired reads. Both: a fragment
with one NUMT-like or chimeric mate stays out; depth (~430×) is not the
limit.

Not covered: the short reads of a long+short pair (SRP, SS-05) go to
bwa-mem2 without any selection. **Closed (developer, 2026-11-30, option
(a)):** the parser keeps the short-read row's platform (`sr_platform`) and
those reads are selected like the Illumina main path (`POL-09`).

## D22 — Recruitment precision: bait-hit density on CLR reads

**Affects:** `RCR-06`
**Status:** `resolved` (developer, 2026-11-29): a per-platform filter,
on PacBio CLR only for now.

Found on the first real *D. orientalis* CLR run (SRR31046669, first
156,000 subreads, 2.96 Gb, 2026-11-29). DIAMOND recruited 5,615 reads;
mapped to the mito copy of the GenBank assembly (tripled, so reads
longer than the circle align), only 16 reads are mitochondrial (aligned
over ≥ 80% of their length at ≥ 75% identity, about 14× depth). All 16
were recruited (no loss), but the rest are nuclear reads with a NUMT
segment: the Autocycler subsets (102 reads each, sized on an 18 kb
genome) held almost no mito reads; Canu corrected nothing and Raven
crashed.

Bait-hit density (union of DIAMOND hit spans / read length) separates
them: the 16 mito reads score 0.51–1.0; at ≥ 0.5, 27 reads remain, all
16 mito reads among them; at ≥ 0.4, 52. Counting distinct genes per read
loses mito reads (≥ 3 genes: 13/16). First default 0.4 (margin under 0.51),
in `preprocess.min_bait_density`; ONT and HiFi keep no filter until
measured there (F192, demo). The filter applies to the protein bait only;
nucleotide-bait reads (`--bait_nucleotides`) are not filtered.

## D23 — Empty assemblies before the consensus

**Affects:** `ASM-04`
**Status:** `resolved` (developer, 2026-11-29): drop them; at least 2
must remain.

Found on the second *D. orientalis* CLR run (3 Gb, 16 mito reads, after
the RCR-06 filter): of 8 subset assemblies, Raven left 4 empty FASTA files
and Canu 1, and Autocycler stops on any empty input file ("is an empty
file"), so the sample failed even though three Canu assemblies had
contigs. Empty assemblies are now dropped with a warning; fewer than 2
left fails the sample (a consensus of one assembly is no consensus).

**Raised to 0.6 (developer, 2026-11-29),** after the full run (all
22.7 Gb): at 0.4, 456 candidates held all 144 mito reads (~89×; 32%
precision) and the assemblies failed; at 0.6, 122 reads, 92 of them mito
(75% precision, ~36×). Mito reads here are short (median 6.0 kb, the rest
14.6 kb). Polishing still maps all filtered reads, so the mito reads the
filter drops still polish.

## D24 — Canu on a recruited mito read set

**Affects:** `ASM-05`, `ASM-06`
**Status:** `resolved` (developer, 2026-11-29): `corOutCoverage=999` on
every platform; CLR drafts by selection among whole-set assemblies.

On the full *D. orientalis* CLR run, Canu corrected only 31 of 280 reads:
by default it corrects the longest reads up to 40× of `genomeSize`
(18 kb), and the longest recruited reads are nuclear reads with NUMTs.
With `corOutCoverage=999` on the 122 reads at density ≥ 0.6, Canu built one
15,502 bp contig from 86 reads, 99.2–99.4% identical (unpolished) to the
mito copy of the GenBank assembly over ~13.7 kb (the rest: the control
region and tRNAs that copy lacks). On all 456 candidates it still split
into 9 contigs. Raven returned nothing on either set.

How CLR samples reach a draft: Autocycler subsets each get a few noisy
reads, their assemblies disagree and every cluster fails QC; Raven gives
nothing. Flye `--pacbio-raw` on the same 122 reads (developer's run,
twice on 4 threads and once on 1: identical) gives one **circular**
16,004 bp contig (31×), 97.8% identical to the GenBank copy over 15 kb and
98.8% to Canu's contig (both unpolished). Autocycler still cannot combine
the two whole-set assemblies (two clusters, both "present in too few
assemblies"): it expects accurate assemblies. Chosen (developer): a
consensus mode `select` for CLR (ASM-06): every assembler once on all
candidates, contigs pooled, the ASM-02 selection picks (circular first:
here Flye's), with Canu as the fallback when Flye fails. D10's short-read
rule could later use the same mode.

## D25 — F192 acceptance: what one Medaka round reaches

**Affects:** the F192 acceptance test (`tests/acceptance/`); `POL-05`
unchanged
**Status:** `resolved` (developer, 2026-11-29): one Medaka round; full
agreement with v3 waits for the M3 curation modules (Magnan proposal
§11.3).

First F192 acceptance run (all pass reads, 892.7 Mb; default ONT
assemblers, Flye included; 15 min). The Autocycler draft is one circular
15,753 bp contig; 8,219 reads polish (the hand analysis counted 8,233
mtDNA reads). The final mitogenome starts at *cox1* (MITOS2 shift 36),
has v3's gene set, and matches v3 over 15,753 of 15,783 bp with no
substitution. Two deletions remain, both at sites curated by hand for v3
(§8c):

| v3 position | Pipeline | v3 | Reads spanning the site |
|---|---|---|---|
| 6093 (*nad5*) | A11 | A12 | −1: 431, 0: 340; §8c chose A12 from the homopolymer error profile. A11 splits *nad5* in MITOS2. |
| 13,732 (control-region (TA)n) | 29 bp shorter | | two length modes: ~445 reads near v3's length, ~150 about 45 bp shorter; the pipeline's length falls between them (16 reads) |

Medaka rounds (same reads, each round's output as the next draft):
round 1 fixes the draft's *cox3* T11 (3527); round 2 is byte-identical
to round 1, and so is round 3. Medaka keeps the draft's length at the
*nad5* run (as §8c predicted) and settles between the two microsatellite
modes. A second round is therefore not added. The two sites need the M3
curation modules (homopolymer check from per-read run lengths; a
microsatellite / length-heteroplasmy check).

## D26 — Polishing PacBio CLR drafts

**Affects:** `POL-08`
**Status:** `resolved` (developer, 2026-11-29): no long-read polisher for
CLR by default; short reads polish when the sample has them (SRP).

Full *D. orientalis* CLR run in `select` mode (assemblers raven, canu):
the Canu draft (15,502 bp) was 98.95% identical to the mito copy of the
GenBank assembly (which comes from the same CLR data, so it is no
independent truth); 106 reads passed the polishing selection (identity
≥ 0.85, ~53×), and two Racon rounds brought it to 98.72%, with MITOS2
splitting seven protein-coding genes (frameshifts) and listing trnI,
trnM, trnQ twice. Flye's circular 16,004 bp draft on the same 122 reads
(D24), with reads reselected against it (108): MITOS2 splits only *nad1*
unpolished; Racon raises the identity (98.01% → 98.41%, unchanged after
rounds 3–4) but splits *atp6*, *nad1*, *nad4*, lists trnC twice and
removes 255 bp. With ~50 noisy reads Racon does more harm than good.
`select` already prefers the circular contig, so the default assemblers
(Flye first) give Flye's draft. Racon stays available (`--polisher
racon`). *nad1* stays split in every version: a CLR error that short
reads or curation (M3) must fix.

## D27 — The homopolymer table (curation module 1)

**Affects:** `CUR-01`
**Status:** `resolved` (developer, 2026-11-30): on by default for ONT
(PLT-03 patch approved); off for the other platforms. Proposed by Claude
the night before

Magnan proposal §11.3, module 1, from §8c. Choices made: a report, no
edit; the polishing reads (NUMT-like reads already out) mapped to the
final mitogenome with `minimap2 --cs`; runs of ≥ 6 bp; a site is judged
against the median of the other sites (the run's own error profile):
`reads_longer` when ≥ 15% of reads are one base longer and ≥ 5× the
median, `reads_shorter` when ≥ 50% are one base shorter and ≥ 2× the
median (ONT under-calls by one base in 15–30% of reads, so a shorter
majority is needed). Switched on per platform (`curation.homopolymers`),
**off everywhere for now**.

Checked on the F192 acceptance output (pipeline mitogenome, the 8,233
mtDNA reads of §8b): 127 runs ≥ 6 bp, one flag — *nad5* 6093, A11,
`reads_longer` (11: 233 reads, 12: 167; §8c counted 229 / 167 and chose
A12). *cox3* T11 (39.5% one base shorter, the usual under-call) is not
flagged.

To decide: switch it on for ONT by default. That adds two steps to an ONT
run, which the reviewed test PLT-03 pins; patch
`~/nf-mitonumt-review/existing_tests_6.patch` (prepared with this entry).

## D28 — tRNA rescue (curation module 2)

**Affects:** `CUR-02`
**Status:** `resolved` (developer, 2026-11-30): opt-in for every platform
for now — it relies on public data being available for the taxon, which
holds for ants but not for every group. Proposed by Claude the night
before

Magnan proposal §11.3, module 2. Choices made: tRNAscan-SE (organellar
mode, already run, ANN-02) is the second opinion (MiTFi is not run);
names follow MITOS2 (trnL1(tag), trnL2(taa), trnS1(tct|gct), trnS2(tga));
only the gene's stop end moves; overlaps of up to 10 bp are kept (a stop
codon running into a tRNA is common); the trim goes to the tRNA boundary
and then 0–2 bases further, to the first complete stop (TAA, TAG) or
incomplete TA- / T- stop. A curated BED and a report; the mitogenome and
MITOS2's own output are untouched. Off everywhere for now (same PLT-03
patch question as D27 to switch it on for ONT).

Checked on the F192 acceptance output: trnL2(taa) (1494–1561) and
trnS2(tga) (10150–10217) added; cox1 trimmed to 1–1493 (TA- stop), nad1
to 10220–11108 (T- stop); cob's 1 bp overlap with trnS2 kept. The
hand-curated `mito_F192_v3_curated.bed` has the same tRNAs and stops, one
base apart where tRNAscan-SE's tRNA starts differ from the curated ones
(cox1 1–1492, nad1 10221–11109).

## D29 — The sample summary (report, first part)

**Affects:** `RPT-01`
**Status:** `resolved` (developer, 2026-11-30: approved, with the PLT-03
patch); proposed by Claude the night before

The family `RPT` asks for depth, junction, frames, read classes and mito
share. First part: a one-row TSV per sample from files already published
(no new computation besides counting): length, circularity, source,
rotation, PCGs found / split by MITOS2 (frames), tRNAs, rRNAs, polishing
read classes and mean depth, curation counts; gathered in
`pipeline_info/summary.tsv`. Not yet: junction support, per-position depth,
mito share of all reads (needs the read counts of QC joined in). A new
step in every run: the reviewed PLT-03 (exact process list) must learn it:
`~/nf-mitonumt-review/existing_tests_7.patch`. Kept on its own branch
until approved.

## D30 — rRNA ends (curation module 3, first part)

**Affects:** `CUR-03`
**Status:** `resolved` (developer, 2026-11-30): opt-in for every platform
for now (same reason as D28). Proposed by Claude the night before

Magnan proposal §11.3, module 3. Done now, without profile HMMs: MITOS2's
rRNA pieces merged into one feature; an end next to a tRNA (≤ 300 bp, no
other gene between; origins and the control region ignored) set at the
tRNA boundary — §8c found the HMM ends ~30 bp short of the boundaries and
the congener poly(A) site at the boundary; any other end kept from MITOS2
and named approximate. Not done: `nhmmer` with profiles built from RefSeq
mitogenomes of a user-chosen taxon, which §8c used for the end facing the
control region (needs a profile-building helper like
`assets/baits/build_baits.py`, and HMMER/MAFFT environments).

Checked on the F192 acceptance output (after tRNA rescue): rrnL 11,244–
12,634 (−), as curated (one base apart, from trnL1's MITOS2 coordinate);
rrnS 3′ end at trnV as curated; its 5′ end stays at MITOS2's 13,360 and is
flagged approximate (curated, from the HMM: 13,520). Off everywhere for now.

**HMM part (2026-11-30, developer: "create HMMs from RefSeq for our
ants"):** profiles built by `assets/rrna/build_rrna_hmms.py` from the 66
RefSeq ant mitogenomes (CUR-04), used through `--rrna_hmms` (default none:
the profiles are taxon-specific). On F192 v3 they give rrnS 13,516–12,711
(envelope 13,519), as §8c; on F193 the rrnS 5′ end moves from MITOS2's
13,396 to the envelope, 13,554. Default of `--rrna_hmms` (none rather than
the ant profiles) chosen by Claude, to confirm.

## D31 — GetOrganelle on very deep samples

**Affects:** `ASM-09`
**Status:** `resolved` (developer, 2026-11-30: "implement the GetOrganelle
fix for very deep samples")

Full *D. kohli* ERR8136047 (176 M pairs): GetOrganelle's default
(`--reduce-reads-for-coverage 500`, an estimate; ~1,009× reached) split
the mitogenome (14,841 + 1,638 bp; the pipeline kept 14,841, 819 bp
short). Same data, other targets: 100 → 15,626 bp, 150 → 15,637, 300 →
15,658, 400 → 15,600, all 100% identical to the guide; 200 → a circular
15,577 bp with an 83 bp deletion (a collapsed AT-rich repeat). Default
set to 300. On the eight small *Dorylus* runs (1.6–3.3 M pairs) the
option barely changes the depth (GetOrganelle reduces only large inputs)
and the failures there have other causes (D14 entry).

Not done (proposed): a read-evidence check in the mito-contig selection,
so that a collapsed circular path is not preferred: reads mapped back to
the 83-bp-collapsed candidate end clipped (≥ 20 bp) in 41% of the cases
within 400 bp of the collapse, against 4% on the correct candidate. It
adds steps to every run (reviewed test PLT-03).


## D32 — Frame-aware homopolymer check (curation module 4)

**Affects:** `CUR-05`
**Status:** `resolved` (developer, 2026-12-09: resolved as built; the
choices made while building, below, are confirmed). Choices made by the
developer on 2026-11-30, evening; built the night after, off by default.

A homopolymer one base too short or too long in a protein-coding gene
shifts its frame: MITOS2 then splits the gene (`cox3-a`/`cox3-b`) or
leaves stops inside it. Cases: F193 *cox3* T11 at 3,578 (reads 10:39,
11:30, 12:4; only T12 restores the frame); orientalis CLR *nad1* (two
shifts: A6 → A7 at 11,010 and A9 → A10 at 11,174, the site 67% of the
short reads support, decision log item 17).

Developer's choices: a **report, no edit** (no second MITOS2 run); a
frame-restoring length is reported when **at least 2 reads** carry it,
with the read counts alongside so a person judges reads against frame;
**short reads** are used as evidence when the sample has them; the
**genetic code** is the one MITOS2 gets.

Choices made while building (to confirm): sets of up to 3 changes (the
smallest size that works; orientalis *nad1* needs 2); the pieces of a gene
are merged by name, so a homopolymer between two pieces (F193 *cox3*: the
T11 lies in the 32 bp gap between `cox3-a` and `cox3-b`) is inside the
span; stop codons per NCBI table, the last codon excepted (MITOS2 ends
genes on incomplete stops). Not covered: a frameshift MITOS2 hides by
ending the gene early (no internal stop left in the span), and shifts
outside homopolymers. Switching it on for ONT adds a step to an ONT run
(reviewed test PLT-03): patch to be prepared when asked.

Developer, 2026-12-01, after the night's runs (at high depth "≥ 2 reads"
reports noise: orientalis cox3 T6 > 7 with 2 of 690 short reads): keep the
floor at 2 reads and add a `weakest` column, the set's lowest supporting
fraction, sets sorted by it (orientalis: the real T10 > 11 at 0.810, the
noise at 0.003 and 0.010; F193 cox3: T11 > 12 at 0.042, T7 > 8 at 0.021).

## D33 — Read-clipping check in the mito-contig selection

**Affects:** `ASM-10`, `ASM-02`, `PLT-03`, `RPR-02`
**Status:** `resolved` (developer, 2026-12-01): **a report column only**
(no veto), scored on alignments at or above the platform's
`polish_min_identity`, **off by default** until more collapse cases are
seen; rasusa's subsampling to be compared with vsearch's. PLT-03 and
RPR-02 extended (patch 9, approved)

Follow-up of D31: on full *D. kohli*, GetOrganelle's circular candidate
had collapsed an 83 bp AT-rich repeat and "circular first" picked it.
Reads mapped back end clipped there.

Developer's choices: a flagged candidate is **vetoed** (ranked below
every clean one, then the usual order); the check runs on the platforms
whose consensus is `select` (Illumina, PacBio CLR), switched in
`conf/platforms.config`; the reads are a **seeded subsample** of the
reads the assemblers saw (new seeded step: RPR-02 grows); the threshold
is **measured** on the 13 small *Dorylus* runs, the kohli scan, F192 and
F193 before it is fixed.

Built off by default, so that no reviewed test changes before the
threshold is confirmed. Switching it on for Illumina and PacBio CLR
needs two reviewed-test patches (prepared in `~/nf-mitonumt-review/`):
PLT-03 (four more steps for those platforms) and RPR-02 (the subsample
step is seeded; RPR-02c fails on the branch until that patch is applied).

Measurements: see the night file (`night_decisions_20261201.md`).
Calibration on kohli, 1 M pairs: collapsed circular candidate 31% in its
worst window (at 8,300; the collapse is at 8,495), correct candidate 9%.

Measured the same night (12 complete small *Dorylus* runs, every
eligible candidate, 2 M reads per file): correct mitogenomes reach 0.35–0.38
(*D. fulvus*, *Dorylus* sp. SRR31760450), as high as the kohli collapse
(0.35–0.37): **the absolute threshold (0.2) does not separate them**. The
clipped tails there are not adapters; most likely nuclear reads carrying
NUMT segments. A relative rule (flagged when ≥ 3× the lowest fraction
among the sample's eligible candidates, and ≥ 0.2) separates every case
seen, with a single positive case (kohli). To decide: the relative rule,
or the score as a report column only.

Resolution (developer, 2026-12-01, after the measurements above): the
score is published as `clip_fraction` in the contig report and changes no
choice; alignments below the platform's identity cut-off are left out
(this removed most of the NUMT-read clipping on conradti, laevigatus,
rubellus, spininodis); `clip_check` stays off on every platform.

Subsampling tool (developer asked to compare rasusa with vsearch,
2026-12-01): both keep mates paired; vsearch is faster (3.4 s vs 29 s per
small run) but holds the whole input in memory (81–93 GB per file on full
kohli, 176 M pairs) where rasusa stays at 186 MB (338 s). rasusa is kept.

## D34 — Homopolymer resolution (curation module 5)

**Affects:** `CUR-06`
**Status:** `resolved` (developer, 2026-12-09: resolved as built, with
the thresholds below). Developer, 2026-12-01: approach approved; per-read
evidence; extrapolated calibration, marked; thresholds to be measured.

Nanopore reads mis-call long homopolymers, and the polished consensus
keeps the error: F193 *cox3* T10/T11 at 3,578 splits the gene. The frame
check (CUR-05) lists the changes that restore the frame; this module asks
whether the reads support one of them. Developer's choices: report a
resolved length only when the frame and the reads clearly agree, with a
likelihood calibrated on the run itself; otherwise unresolved; flag a
histogram of run lengths too wide for one true length (possible length
heteroplasmy).

Prototype on F193 (2026-12-01): with hundreds of reads a plain likelihood
ratio is always "decisive" (30–600 log10 units between lengths), because
reads are not independent draws of one error profile; hence the **per-read**
log10 likelihood margin (developer's choice). Long runs are poorly
calibrated within one mitogenome (F193's intact genes: 35 runs of 6, 27 of
7, 10 of 8, 5 of 9, 1 of 10, 1 of 11): lengths with fewer than 3 sites
borrow the nearest calibrated profile and are marked `extrapolated`
(developer's choice). On F193 the reads' best length at 3,578 is 11, which
the frame excludes: `reads_disagree`, i.e. unresolved.

Provisional thresholds (to measure on F192, F193, orientalis short reads):
margin 0.05 log10 per read; `wide` at ≥ 2× the calibration's off-by->1
share and ≥ 0.1; at least 10 spanning reads.

Measured with the built module (2026-12-01): F193 final, cox3 T10 at
3,578 (571 reads): best by the reads 10, frame-valid 9 or 12, margin
−0.68 → `reads_disagree`, `wide` (21.5% of reads more than one base off,
4.1% expected); T7 at 3,605: `reads_disagree`, `wide` (10.9% vs 1.7%).
Snapshot 1 (96 reads): the same verdicts (margins −0.54, −0.86).
Orientalis short reads (first 20 M BGISEQ pairs): cox3 T10 → T11
`resolved` (margin 1.03), nad1 A9 → A10 `resolved` (0.54; the site 67% of
short reads support, as GenBank), the noise changes (2–3 reads) `reads_disagree`
(−1.1). Every measured margin is ≥ 0.54 or ≤ −0.54: the provisional 0.05
lies well inside the gap. Not yet measured on F192.

F192 and the calibration of long runs (developer, 2026-12-01). Nanopore
under-calls more and more with run length, the same in F192 and F193
(exact calls: L8 90%, L9 76%, L10 52–64%, L11 23–38%). Borrowing the
nearest calibrated profile (length 8–9) left F192's *nad5* A11 at 6,093
`ambiguous` (manual curation, §8c: A12). Developer's choices: lengths
without 3 sites use a **trend** fitted on every intact-gene length (single
long sites included, read-weighted), and `wide` is judged only at lengths
with their own profile. Results: F192 *nad5* A12 `resolved` (+0.19); F193
cox3 3,578 `reads_disagree` (−0.21; snapshot 1 −0.16); F193 T7 3,605
`reads_disagree`, `wide` (10.9% vs 1.7% for 27 T7 sites); orientalis short
reads cox3 T11 and nad1 A10 `resolved` (+0.45, +0.46), noise `reads_disagree`
(−1.1). Resolved margins ≥ 0.19, disagreements ≤ −0.16: 0.05 lies in the gap.

## D35 — Failed assemblers and samples without a draft

**Affects:** `ASM-13`, `ASM-14`, `RPT-03`, `WF-05` (amends D08)
**Status:** `resolved` (developer, 2026-12-01)

Found by another session on CH2061 (fungal host, ONT, `--assemblers
canu,flye,metamdbg,myloasm`): Canu failed (exit 1) on all 4 subsets; the
12 other assemblies completed, but the gather (a `groupKey` expecting 16)
never completed and `groupTuple` discarded the group: the sample was
dropped (D08) with no message saying why, no summary row and no partial
output. Canu discards reads under its default 1 kb (`minReadLength`); the
candidates were 2,589 reads of mean 853 bp, 552 of them ≥ 1 kb; with
`minReadLength=300 minOverlapLength=200` the same reads gave 17 contigs.

Developer's choices: (1) **Canu follows `--min_read_length`** (ASM-13;
`minOverlapLength` min(500, max(L − 100, ⌈L/2⌉)), the floor for L ≤ 200 is
mine); (2) **a failed assembler is left out whole** and the sample goes on
with ≥ 2 assemblers left (`autocycler`) or ≥ 1 (`select`, `first`), with a
warning and `<sample>.assemblers.tsv`; otherwise an ERROR line (ASM-14);
the run still exits non-zero (WF-04). An assembler is left out even when a
single subset failed: the consensus never gets a smaller share of one
assembler's subsets (D08's concern); (3) **every sample gets a summary
row**: `failed_assembly` or `failed` when there is no mitogenome nor
partial result (RPT-03). The summary columns are pinned (RPT-01), so the
assemblers left out are listed in `<sample>.assemblers.tsv`, not in the
summary row. Reviewed tests WF-05a and WF-05c change: patch 10.

## D36 — Local-executor stall on Nextflow 25.10.x / 26.04.x

**Affects:** `WF-02`, `CLU-02` (D05 unchanged)
**Status:** `resolved` (developer, 2026-12-02)

GitHub CI on Nextflow 25.10.2 hung at a random test (runs 46488566915,
46526140263, 46757637477). With a time limit and a thread dump on every
Nextflow run (`.github/ci/nextflow-timeout.sh`, run 46859334460), the
cause showed: nothing runs (tasks submitted = completed), yet tasks stay
in the local executor's submission queue and the run never ends. In
25.10.2 and 26.04.x, `LocalPollingMonitor` keeps `availCpus` and
`availMemory` as plain fields updated without a common lock by the
submitter thread and the task-finalizer threads; a lost update leaks
CPUs or memory, and once enough has leaked nothing fits. 26.10 replaced
this accounting (`ResourceTracker`). Reproduced locally with a GitHub
runner's resources (4 CPUs, 15.6 GB): 1 stub run in 40 stalled.

Developer's choices: (1) **25.10 stays the oldest supported version**
(D05); the README says that on 25.10/26.04 a local run may stall with
nothing running, that `-resume` recovers, and recommends 26.10 or later;
(2) **CI unchanged**: the 25.10.2 job keeps the time-limit wrapper, so a
stall fails the job in minutes and names its test; failed jobs are
rerun by hand.

## D37 — M4: the NUMT module

**Affects:** `NUM-01` … `NUM-08`
**Status:** `resolved` (developer, 2026-12-09); the details set while
specifying were confirmed as written (developer, 2026-12-13).

Generic version of the NUMT analyses of the Magnan project (F192 §8d,
F193 §8e, M25 `results/minion_M25_20261208/numt/`). The project-specific
parts stay there: the *orientalis* coordinates of its mito copy, the
comparison of sites between samples, the copy numbers of metabarcoding
OTUs.

Developer's choices (2026-12-09):

1. **M4 = NUM + COI** for v1.0.0; RNA-seq gene ends (proposal §11.3
   module 4) is a later `CUR` module.
2. **Opt-in per platform**: an optional `numt` map in each entry of
   `conf/platforms.config`, off everywhere by default, kept out of the
   sample's `meta` like `curation` (RPR-09). Insertion sites only for the
   long-read platforms (a `suitable.numt` list).
3. **The mito copy in the congener genome** is found by mapping the final
   mitogenome onto `--nuclear_reference` and masked; no coordinates from
   the user.
4. **Molecule controls from the read headers** (Dorado/MinKNOW tags
   `ch`, `st`, `du`, `pi`, kept by chopper); without them the controls are
   skipped and the site table says so.
5. **Each site says whether the congener genome has a NUMT there**, from
   BLAST dc-megablast of the mitogenome against the reference (a new
   pinned BLAST environment): minimap2 misses the old NUMTs (M25 median
   site identity 0.79).

Details (confirmed 2026-12-13): the M25 constants are kept, fixed in the scripts
and listed in the specification (classes: the platform's
`polish_min_identity`, 500 bp for mt, 300 bp for NUMT-like; flanks ≥ 300
bp; MAPQ ≥ 20; junction tolerance 100 bp on both axes; sites merged
within 20 kb; duplex pairs ≤ 10 s apart, lengths within 10%; depth on
100 kb windows of contigs ≥ 1 Mb; mito copy: the region covering ≥ 50% of the
mitogenome with the most matched bases, whatever its identity (the
≥ 95% cut found nothing on M25 vs *orientalis*, 85%; developer,
2026-12-09); dc-megablast `-evalue 1e-5`). The control region of the
landscape is the longest stretch the annotation leaves empty (M25:
hard-coded).

## D38 — M4: the COI module

**Affects:** `COI-01` … `COI-06`
**Status:** `resolved` (developer, 2026-12-09); the details set while
specifying were confirmed as written (developer, 2026-12-13).

Generic version of the M25 Leray analysis (`numt/coi/`): the reads that
span a marker region, the mito haplotype against the NUMT copies, their
copies per diploid genome, and the primer-site mismatches that bias a
PCR (the OTU5 family: 3 mismatches in mlCOIintF, ~10× under-counted).

Developer's choices (2026-12-09):

1. **The region is set by a primer pair** (`--coi_primers`, FASTA, IUPAC
   codes), located on the final mitogenome; Leray's mlCOIintF /
   jgHCO2198 shipped as the default.
2. **Optional reference sequences** (`--coi_references`, e.g. a
   metabarcoding OTU set): best hit by vsearch; without them the reads
   are clustered by vsearch and reported as groups.
3. **Primer-site mismatches** reported per group.

Details (confirmed 2026-12-13): a read is `mito` when its best hit is the
sample's own amplicon at ≥ `--coi_mito_identity` (0.95; M25 listed the
mito OTUs by hand); assigned to a reference at ≥ `--coi_min_identity`
(0.93); every other read is clustered at `--coi_cluster_identity`
(0.95), with references too (M25's "divergent" row becomes groups).
Primers located with at most 3 mismatches (inosine written `N`).
Copies per diploid genome = 2 × (reads / f) / d, f = mito spanning reads
/ mito depth over the amplicon, d from NUM-08: empty without insertion
sites.

## D39 — Gene boundaries and the final annotation (1.1.0)

**Affects:** `CUR-07`, `CUR-08`, `CUR-09`
**Status:** `resolved` for the choices below (developer, 2026-12-14);
the details marked *(to confirm)* were set while specifying.

Generic version of the comparative curation "version 2" of the three
*Dorylus* mitogenomes (Magnan, `DoryNUMT-DP_v0.1/05_mitogenomes/curated_v2/`,
2026-12-14): MITOS2 starts some genes late (M25 *cox1* 12 codons, *nad1*
9–66 bp, *nad6* 15 bp), runs others into the next tRNA (*nad2* 20 bp into
trnW, F193 *cox1* 8 bp into trnL2), truncates tRNAs (F193 trnD 55 bp,
trnE 31 bp), and no published BED carries the corrections of CUR-02 and
CUR-03 together. Version 2 used three genomes at once; the pipeline works
per sample, so its tRNA ends may differ by 1 bp (ten cases) and F193 trnD
stays short (below).

Developer's choices (2026-12-14):

1. **Three modules, three IDs**: gene boundaries (`CUR-07`, miniprot),
   short-tRNA realignment (`CUR-08`, Infernal), final BED (`CUR-09`).
   CUR-02 and CUR-03 stay as tested.
2. **miniprot and Infernal** each get their own pinned environment and
   container, a stub and a versions entry; Infernal reads MITOS2's tRNA
   covariance models from `--mitos_refdata`.
3. **Switches**: `curation.gene_ends` and `curation.trna_realign`, off on
   every platform by default; the final BED is written whenever
   annotation is on.
4. **Final BED**: `<outdir>/<sample>/<sample>.mitogenome.bed`, next to
   `<sample>.mitogenome.fa`, every correction that ran, no `OH_*`
   features. MITOS2's output and the per-module BEDs and reports stay
   published unchanged.
5. **Ambiguous start** (*nad6*: ATA 15 bp upstream or MITOS2's codon):
   follow the bait proteins; the report names the alternative codon.
6. **Short tRNAs**: a MITOS2 tRNA under 60 bp takes the tRNAscan-SE call
   of the same name when there is one, else its realignment with its own
   MITOS2 covariance model; a call still under 60 bp is kept and flagged.
   tRNAscan-SE has neither trnD nor trnE in F193; the realignment
   (`cmsearch -g --max`, Infernal 1.1.5, all 22 tRNA models over the
   whole F193 mitogenome, 136 s on 4 CPUs) gives trnE 4825–4894 (version
   2's span, E 1.5e-05) and leaves trnD at 2415–2469 (the model skips 11
   bases of the T-arm; version 2: 2416–2484).
7. **Acceptance** against version 2: sequence identical; features equal
   on columns 2–4 and 6, with 1 bp of tolerance on tRNA ends. Known
   differences, named in the acceptance test with their reason: F193
   trnD (above), the F193 *cox3* split (homopolymer, CUR-05/06), and the
   gene ends version 2 took from the three-genome alignment (developer,
   2026-12-14): the *nad6* start of M25 and F193 (the baits point at
   ATG ACA AA…, 8,507 and 8,493; version 2: an ATA 15 bp upstream of
   MITOS2's start), the F193 *nad1* end (10,247 vs 10,256), and the F193
   *nad4* end (6,706 vs 6,705, next to trnH, whose end differs by 1 bp).

Prototype (2026-12-14, outside the repository: miniprot 0.18 `-T 5
--gff`, the shipped Hymenoptera baits, on the version 2 records of M25
and F193; under 1 s per sample): M25 matches version 2 on 12 of 13
genes, F193 on 9 of 13, the differences being the known ones above. It
needed three rules the handout's wording did not settle (developer,
2026-12-14): (a) MITOS2's start stays when it is a valid start codon,
in frame, within 6 bp of the *chosen* codon (M25/F193 *nad2*); (b) a
start codon with an in-frame stop between it and the bait alignment is
not a candidate (M25 *nad6*: the baits align across a TAA); (c) when the
best bait aligns over its full length, the first in-frame stop lies more
than 30 bp past its C-terminus and no tRNA on the same strand ends the
gene, the gene ends just after the C-terminus on T or TA (M25 *nad1*,
stop 69 bp further; the complete stops 6–12 bp past it, *cob*, *cox2*,
*nad4*, *nad5*, are kept).

Details *(to confirm)*: CUR-07 projects each gene's N-terminus from the
best-scoring bait of that gene (miniprot score) that overlaps the MITOS2
gene on its strand; a gene ends on a partial stop (T or TA) when its
first in-frame stop lies more than 3 bp inside the next tRNA on the same
strand (the 10 bp of CUR-02 was set on F192 *cob*/trnS2, a 1 bp overlap
on a complete TAA, which this rule leaves alone too). CUR-08 keeps a
realigned call only with E ≤ 1e-3 and overlapping the MITOS2 call.
CUR-09 order: MITOS2 → CUR-02 → CUR-08 → CUR-03 → CUR-07 (gene ends see
the corrected tRNAs). Set while building (Claude, 2026-12-14): a gene
whose first in-frame stop lies more than 30 bp before the end of its bait
alignment is a frameshift (F193 *cox3*, split by MITOS2 at a homopolymer)
and keeps its rows, flagged; start codons are searched over 60 codons on
each side of the projection; a moved gene's pieces become one row named
after the gene (the CUR-02 suffix `(T- stop)` is dropped, the report gives
the stop). Checked on F193 with the real tools (CUR-02 → CUR-08 → CUR-07):
the known differences only. These choices were confirmed by the developer
(2026-12-14).

Later the same day (developer, 2026-12-14): the rrnS 5′ end, 1 bp (M25)
and 3 bp (F193) from version 2's (CUR-03 with the ant rRNA profiles;
version 2 took the end homologous to F192's), is accepted as it is.
CUR-09 also writes version 2's `control_region` (its rule 4: between
rrnS and trnM), found per sample as the longest stretch the annotation
leaves empty, as the NUMT landscape already did (NUM-03, D37), so no gene
order is assumed. The NUMT landscape (NUM-03) now reads the final
annotation, and ignores its `control_region` row.
