# Contributing

## Documents

- [`SPECIFICATIONS.md`](SPECIFICATIONS.md): what the workflow must do, with
  stable IDs (`FAM-NN`)
- [`DECISIONS.md`](DECISIONS.md): open questions blocking spec IDs
- [`tests/COVERAGE.md`](tests/COVERAGE.md): spec ID → test → status
- [`tests/README.md`](tests/README.md): how to run the suite

## Workflow

Test first: add or find the spec ID, add its `COVERAGE.md` row (`red`),
write a failing test citing the ID, implement, flip the row to `done`, run
`bash tests/run_all.sh`. Commit test and code together.

Branches: work on a branch from `dev`; `dev` is merged into `main` for
releases.

## Layout

```
main.nf                  parameters, samplesheet, run summary, entry workflow
workflows/mitonumt.nf    assemble -> polish -> final mitogenome -> annotation
subworkflows/            assemble.nf, polish.nf
modules/<tool>_<action>.nf   one process = one tool invocation
modules/envs/<module>.yml    one pinned conda environment per module
modules/local/functions.nf   shared Groovy helpers (validation, dispatch)
conf/platforms.config    per-platform settings (presets, cut-offs, tools)
conf/slurm.config, conf/clusters/   cluster profiles
bin/                     our scripts (standard-library Python)
assets/demo/             demo dataset and its generator
tests/                   see tests/README.md
```

## Rules of thumb

- **Platform logic is configuration**: a module or subworkflow never tests
  a platform name; it reads the sample's entry of `conf/platforms.config`
  from its meta map.
- **One pinned environment per module**: a `conda` file in `modules/envs/`
  with exact pins, and a prebuilt image whose tag carries the same version
  (`tests/config/environments.bats` checks both).
- **Seeds**: a module wrapping a seeded tool passes `params.seed` and is
  added to the `SEEDED` list in `tests/config/reproducibility.bats`.
- **Stubs**: every module that runs a tool has a `stub:` that records the
  same command line as its `script:` (both built by one function in the
  module file).
- Python in `bin/`: standard library, type hints, `flake8` clean. Bash:
  `shellcheck -x` clean.
- Real-data acceptance tests live in `tests/acceptance/`, read data from
  outside the repository and never run in CI. Private data never enter the
  repository.
