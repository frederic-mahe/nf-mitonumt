#!/usr/bin/env bats
#
# Provenance under pipeline_info/:
#   PRV-01 software_versions.yml lists every tool that ran, by process
#   PRV-02 params.json holds the resolved parameters
#   PRV-03 execution report, timeline, trace and DAG, also under -profile demo
#
# Under -stub-run every tool version is 'n/a' (the stubs do not invent
# numbers); what is checked is that every process that ran has its block.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export SHARED="${BATS_FILE_TMPDIR}/all"
    mkdir -p "${SHARED}"
    if command -v nextflow > /dev/null 2>&1 ; then
        (cd "${SHARED}" && nextflow run "${REPO_ROOT}/main.nf" -ansi-log false \
            -stub-run -work-dir "${SHARED}/work" \
            --input "${SHEETS}/all_platforms.csv" --outdir "${SHARED}/out" \
            --mitos_refdata "${FIXTURES}/mitos_refdata" \
            --force_combine false --flye_deterministic true \
            > "${SHARED}/log" 2>&1) || true
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    INFO="${SHARED}/out/pipeline_info"
}

# Short names of the processes that ran (trace), sorted and unique.
ran() {
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") n = i; next }
                { s = $n; sub(/ \(.*$/, "", s); k = split(s, p, ":"); print p[k] }' \
        "${INFO}/execution_trace.txt" | LC_ALL=C sort -u
}

# ------------------------------------------------------------------ PRV-01

@test "PRV-01h every process that ran a tool has a block in software_versions.yml" {
    [ -s "${INFO}/software_versions.yml" ]
    local process
    for process in $(ran) ; do
        case "${process}" in
            # gather steps that run no external tool
            COLLECT_VERSIONS|FINALIZE_MITOGENOME) continue ;;
        esac
        grep -qx "${process}:" "${INFO}/software_versions.yml" || {
            echo "no block for ${process}"; return 1
        }
    done
}

@test "PRV-01i each block names the process's tool, with a version or n/a" {
    run python3 - "${INFO}/software_versions.yml" <<'PYTHON'
import re
import sys
blocks = {}
current = None
for line in open(sys.argv[1]):
    if not line.startswith(" "):
        current = line.rstrip(":\n")
        blocks[current] = {}
    else:
        tool, _, version = line.strip().partition(": ")
        blocks[current][tool] = version
assert blocks["FLYE_ASSEMBLE"] == {"flye": "n/a"}, blocks["FLYE_ASSEMBLE"]
assert blocks["MEDAKA_CONSENSUS"] == {"medaka": "n/a"}
assert "nextflow" in blocks["Workflow"] and "nf-mitonumt" in blocks["Workflow"]
for name, tools in blocks.items():
    for tool, version in tools.items():
        assert re.fullmatch(r"n/a|\d+\.\d+(\.\d+)*|[0-9][\w.]*", version), \
            (name, tool, version)
print("ok")
PYTHON
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PRV-01j no block for a process that did not run" {
    # --skip_annotation: MITOS2 does not run and must not be listed.
    nf_valid -stub-run --skip_annotation
    [ "${status}" -eq 0 ]
    run grep -c '^MITOS2_ANNOTATE:' "${BATS_TEST_TMPDIR}/out/pipeline_info/software_versions.yml"
    [ "${output}" = "0" ]
}

# ------------------------------------------------------------------ PRV-02

@test "PRV-02a params.json records the resolved, typed parameters" {
    run python3 - "${INFO}/params.json" "${SHEETS}/all_platforms.csv" <<'PYTHON'
import json
import sys
record = json.load(open(sys.argv[1]))
p = record["params"]
assert p["input"] == sys.argv[2], p["input"]
assert p["seed"] == 1
assert p["genetic_code"] == 5
# booleans given as strings on the command line are recorded as booleans
assert p["force_combine"] is False and p["flye_deterministic"] is True
assert p["skip_annotation"] is False
assert p["publish_mode"] == "copy"
assert record["platforms"]["pacbio_hifi"]["assemblers"] == ["hifiasm",
                                                            "flye"]
for key in ("pipeline", "nextflow", "profile", "params", "platforms"):
    assert key in record, key
print("ok")
PYTHON
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PRV-02b params.json is written even when the run fails" {
    printf "process { withName: 'AUTOCYCLER_SUBSAMPLE' { beforeScript = 'exit 1' } }\n" \
        > "${BATS_TEST_TMPDIR}/fail.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/fail.config"
    [ "${status}" -ne 0 ]
    [ -s "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" ]
}

# ------------------------------------------------------------------ PRV-03

@test "PRV-03a report, timeline, trace and DAG are under pipeline_info/" {
    local f
    for f in execution_report.html execution_timeline.html \
             execution_trace.txt pipeline_dag.html ; do
        [ -s "${INFO}/${f}" ] || { echo "missing ${f}"; return 1; }
    done
}

@test "PRV-03b the same four under -profile demo, in demo_results/" {
    [ -s "${REPO_ROOT}/assets/demo/samplesheet.csv" ] || {
        echo "no demo samplesheet"; return 1
    }
    nf_run -stub-run -profile demo --skip_annotation
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local f
    for f in execution_report.html execution_timeline.html \
             execution_trace.txt pipeline_dag.html params.json \
             software_versions.yml ; do
        [ -s "${BATS_TEST_TMPDIR}/demo_results/pipeline_info/${f}" ] || {
            echo "missing ${f}"; return 1
        }
    done
    [ ! -e "${BATS_TEST_TMPDIR}/results" ]
}

@test "PRV-03c under -profile demo, --outdir moves the reports too" {
    nf_run -stub-run -profile demo --skip_annotation --outdir elsewhere
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local f
    for f in execution_report.html execution_timeline.html \
             execution_trace.txt pipeline_dag.html params.json ; do
        [ -s "${BATS_TEST_TMPDIR}/elsewhere/pipeline_info/${f}" ] || {
            echo "missing ${f}"; ls -R "${BATS_TEST_TMPDIR}" | head -40; return 1
        }
    done
    [ ! -e "${BATS_TEST_TMPDIR}/demo_results" ]
}
