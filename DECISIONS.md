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

A RefSeq ant mitogenome (e.g. *Ooceraea biroi*, a doryline, closest
public relative of *Dorylus*) with a permissive reuse status. Proposed:
*O. biroi*; to confirm the accession and its length/annotation quality.

## D02 — Parameter validation: by hand or nf-schema?

**Affects:** `PRM-01`..`PRM-04`
**Status:** `resolved` (2026-11-28) — by hand, as nf-pore2taxa (its D06): no plugin to
pre-seed on air-gapped compute nodes. nf-metabarcoding chose nf-schema.

## D03 — Seed audit: which tools are non-deterministic?

**Affects:** `RPR-02`, `RPR-06`
**Status:** `open`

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
