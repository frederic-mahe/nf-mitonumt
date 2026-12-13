# Tests

Every test cites the specification ID(s) it asserts (`SS-03`, `PLT-02b`,
…) in its name, docstring or a `COVERAGE: FAM-NN` comment.
[`COVERAGE.md`](COVERAGE.md) maps every ID declared in
[`../SPECIFICATIONS.md`](../SPECIFICATIONS.md) to its tests, and
`bash tests/coverage-gate.sh` fails when the two disagree.

## Layout

```
tests/
├── COVERAGE.md          spec ID -> test(s) -> status
├── coverage-gate.sh     keeps the mapping honest
├── check-stub-run.sh    whole pipeline under -stub-run, no tool installed
├── run_all.sh           every layer in sequence (local check and CI)
├── nextflow.config      test-only Nextflow overrides (nf-test)
├── fixtures/            tiny synthetic inputs, built by generate.sh
├── lib/guards.bash      require_tools: skip unless a tool is present AND runs
├── python/              pytest, one test_<helper>.py per bin/<helper>.py
├── bin/                 bats, one file per bin/*.sh
├── config/              bats: config resolution, profiles, startup
│                        validation, whole runs under -stub-run
├── modules/             nf-test, one file per process
├── subworkflows/        nf-test, one file per subworkflow
├── workflow/            nf-test, the whole workflow
└── acceptance/          real-data checks (F192, ERR8136047, SRR31046669):
                         data outside the repository, never run in CI
```

## Dependencies

| Layer | Needs |
| ----- | ----- |
| python | `python3` >= 3.10, `pytest`, `flake8` |
| bats (bin, config) | `bats` >= 1.5, `nextflow`, `python3`; tests that need a tool skip when it is absent (`require_tools`) |
| DEM-03 (demo rebuild) | `badread` (pinned in `assets/demo/make_demo.sh`) |
| nf-test | `nextflow`, `nf-test` 0.9.5 |
| stub run | `nextflow`, `python3` — nothing else, on purpose |

No layer of the M0 suite needs a bioinformatics tool: every process that
runs one has a `stub:`, and the tests drive the pipeline with `-stub-run`.

## Running

```bash
bash tests/run_all.sh                        # everything, then the gate

python3 -m pytest -q tests/python/           # python helpers
bats tests/config/                           # config + startup + stub runs
bats tests/config/samplesheet.bats           # one file
nf-test test tests/                          # nf-test suites
bash tests/check-stub-run.sh                 # tool-free topology check
bash tests/coverage-gate.sh                  # spec <-> coverage <-> tests
```

Run on the oldest supported Nextflow as well (D05) before pushing a change
to `main.nf` or to the config:

```bash
NXF_VER=25.10.2 bats tests/config/
NXF_VER=25.10.2 bash tests/check-stub-run.sh
```

### With the real tools

Two sets of tests run the pipeline with real tools; they skip unless their
settings are given, so CI and `run_all.sh` skip them.

- `tests/config/demo_run.bats` (DEM-01, DEM-04, RPR-05): the demo from a
  fresh clone of the committed HEAD, twice (byte-identical outputs) and
  once on 4 CPUs / 8 GB (under 10 minutes). Settings: `NFM_DEMO_ENGINE`
  (`apptainer`, `docker`, `singularity` or `conda`), `NFM_MITOS_REFDATA`,
  and optionally `NFM_DEMO_CONFIG` (one extra `-c` file).
- `tests/acceptance/acceptance.bats`: F192, *D. kohli* and *D. orientalis*
  against their references; see `tests/acceptance/README.md`.

```bash
NFM_DEMO_ENGINE=apptainer NFM_MITOS_REFDATA=/path/refseq89m \
    bats tests/config/demo_run.bats
```

Both run on the committed state (a clone, or `main.nf` of the checkout for
the acceptance tests): commit first, and do not switch branches in the
checkout while they run.

## Writing a test

1. Find or add the ID in `SPECIFICATIONS.md`; if the behaviour is unclear,
   open a `Dxx` entry in `DECISIONS.md` and stop.
2. Add or update the `COVERAGE.md` row, status `red`.
3. Write the test, cite the ID, watch it fail.
4. Implement until it passes; flip the row to `done`.
5. `bash tests/run_all.sh`.

Fixtures stay tiny (a handful of reads, a toy 2 kb "mitochondrion") and are
built by [`fixtures/generate.sh`](fixtures/generate.sh), seeded. Never write
into `tests/fixtures/` from a test: use `${BATS_TEST_TMPDIR}` (bats) or the
nf-test work directory. The demo dataset (`assets/demo/`) is separate: it
looks like a small healthy run, fixtures encode awkward cases.
