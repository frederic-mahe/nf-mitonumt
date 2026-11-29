#!/usr/bin/env bash
#
# STB-01..STB-05: the whole pipeline runs under `nextflow -stub-run` with no
# bioinformatics tool installed.
#
#   layer 1  static: every process that runs an external tool declares a
#            `stub:` (STB-01)
#   layer 2  `-profile demo -stub-run`, every tool shadowed by a stub that
#            exits 1 (STB-02), no real tool reached (STB-03), the declared
#            outputs published (STB-04)
#   layer 3  the four-platform samplesheet plus a long+short pair, same
#            shadowing: every platform branch and short-read polishing
#            (STB-05)
#
# Seconds, no tools, no data of one's own: the fastest check that a wiring
# change did not break the graph. Modelled on nf-pore2taxa's.
#
#   bash tests/check-stub-run.sh
#
# Needs Nextflow and python3 (the samplesheet parser and COLLECT_VERSIONS
# run for real), nothing else.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
readonly REPO_ROOT
cd "${REPO_ROOT}"

export NXF_DISABLE_CHECK_LATEST=true

# Processes with no `stub:`: standard-library Python with no external tool,
# more useful running for real (STB-01's exemption).
readonly -a STUB_EXEMPT=(
    COLLECT_VERSIONS DOUBLE_SEQUENCE FILTER_BAIT_DENSITY MERGE_READ_IDS
    POOL_ASSEMBLIES REFINE_ROTATION ROTATE_MITOGENOME SELECT_POLISH_READS
)

# Every executable the modules' script: blocks call. A process that fell
# through to its script dies on one of these.
readonly -a SHADOWED=(
    autocycler bwa-mem2 canu chopper diamond flye
    get_organelle_from_reads.py hifiasm medaka medaka_consensus megahit
    metaMDBG minimap2 myloasm nanoq polypolish pypolca racon raven runmitos
    seqkit tRNAscan-SE
)

fail=0

is_exempt() {
    local -r name="${1}"
    local e
    for e in "${STUB_EXEMPT[@]}" ; do
        [[ "${e}" == "${name}" ]] && return 0
    done
    return 1
}

# ---- layer 1: every tool-invoking process declares a stub --------------------

# STB-01
echo "===== layer 1: stub: declarations ====="
while IFS= read -r module ; do
    while IFS= read -r name ; do
        [[ -z "${name}" ]] && continue
        if is_exempt "${name}" ; then
            printf '  exempt  %-24s (%s)\n' "${name}" "${module#"${REPO_ROOT}"/}"
            continue
        fi
        if awk -v want="${name}" '
                $1 == "process" && $2 == want { inproc = 1 ; next }
                inproc && $1 == "process"     { exit }
                inproc                        { print }
            ' "${module}" | grep -qE '^[[:space:]]*stub:' ; then
            printf '  OK      %-24s declares stub:\n' "${name}"
        else
            printf '  FAIL    %-24s (%s) declares no stub:\n' \
                "${name}" "${module#"${REPO_ROOT}"/}"
            fail=1
        fi
    done < <(sed -nE 's/^process[[:space:]]+([A-Za-z0-9_]+).*/\1/p' "${module}")
done < <(grep -rl '^process ' "${REPO_ROOT}/modules" --include='*.nf' | sort)

# An exempt process must really be tool-free Python: it may call python3 and
# our own bin/*.py, nothing from SHADOWED.
for name in "${STUB_EXEMPT[@]}" ; do
    module="$(grep -rl "^process ${name} " "${REPO_ROOT}/modules")"
    for tool in "${SHADOWED[@]}" ; do
        if grep -qw -- "${tool}" "${module}" ; then
            printf '  FAIL    %-24s is exempt but calls %s\n' "${name}" "${tool}"
            fail=1
        fi
    done
done
echo

sandbox="$(mktemp -d)"
readonly sandbox
trap 'rm -rf "${sandbox}"' EXIT

mkdir "${sandbox}/bin"
for tool in "${SHADOWED[@]}" ; do
    printf '#!/bin/sh\necho "FAIL: the real %s was invoked under -stub-run" >&2\nexit 1\n' \
        "${tool}" > "${sandbox}/bin/${tool}"
    chmod +x "${sandbox}/bin/${tool}"
done

# run_stub NAME ARGS... : one tool-free run from its own directory, so the
# relative demo_results/ of the demo profile lands in the sandbox.
run_stub() {
    local -r name="${1}"
    shift
    mkdir -p "${sandbox}/${name}"
    (cd "${sandbox}/${name}" \
        && PATH="${sandbox}/bin:${PATH}" nextflow run "${REPO_ROOT}/main.nf" \
            -ansi-log false -stub-run -work-dir "${sandbox}/${name}/work" "$@" \
            > "${sandbox}/${name}/log" 2>&1)
}

# check_run NAME : STB-02/STB-03 verdicts for a run.
check_run() {
    local -r name="${1}"
    local -r status="${2}"
    local -r log="${sandbox}/${name}/log"
    if (( status == 0 )) ; then
        echo "  OK      the pipeline completed with no tool installed"
    else
        echo "  FAIL    the run did not complete"
        grep -iE 'FAIL: the real|ERROR|Caused by|terminated' "${log}" \
            | head -n 8 | sed 's/^/          /'
        fail=1
    fi
    # Checked independently of the exit status: a fallthrough must not pass
    # even if something swallowed the failure.
    if grep -rq 'FAIL: the real' "${log}" "${sandbox}/${name}/work" 2> /dev/null ; then
        echo "  FAIL    a process fell through to a real tool:"
        grep -rhoE 'FAIL: the real [A-Za-z0-9_.-]+' "${log}" "${sandbox}/${name}/work" \
            | sort -u | sed 's/^/          /'
        fail=1
    else
        echo "  OK      no process reached a real tool"
    fi
}

# check_published DIR FILE... : STB-04
check_published() {
    local -r dir="${1}"
    shift
    local artefact
    for artefact in "$@" ; do
        if [[ -s "${dir}/${artefact}" || -d "${dir}/${artefact}" ]] ; then
            echo "  OK      published ${artefact}"
        else
            echo "  FAIL    not published: ${artefact}"
            fail=1
        fi
    done
}

# ---- layer 2: -profile demo -stub-run -----------------------------------------

# STB-02, STB-03, STB-04
echo "===== layer 2: -profile demo -stub-run, no tools installed ====="
status=0
run_stub demo -profile demo --mitos_refdata "${REPO_ROOT}/tests/fixtures/mitos_refdata" || status=$?
check_run demo "${status}"
check_published "${sandbox}/demo/demo_results" \
    biroi_demo/biroi_demo.mitogenome.fa \
    biroi_demo/annotation \
    pipeline_info/software_versions.yml \
    pipeline_info/params.json \
    pipeline_info/execution_report.html \
    pipeline_info/execution_trace.txt
# COLLECT_VERSIONS ran for real over the stubs' fragments.
yml="${sandbox}/demo/demo_results/pipeline_info/software_versions.yml"
if grep -qx 'MEDAKA_CONSENSUS:' "${yml}" 2> /dev/null ; then
    echo "  OK      software_versions.yml is real (COLLECT_VERSIONS ran)"
else
    echo "  FAIL    software_versions.yml is empty or malformed"
    fail=1
fi
echo

# ---- layer 3: every platform branch and short-read polishing ------------------

# STB-05
echo "===== layer 3: four platforms + a long+short pair, no tools installed ====="
status=0
run_stub platforms --input "${REPO_ROOT}/tests/fixtures/samplesheets/all_platforms.csv" \
    --outdir "${sandbox}/platforms/out" \
    --mitos_refdata "${REPO_ROOT}/tests/fixtures/mitos_refdata" || status=$?
check_run platforms "${status}"
check_published "${sandbox}/platforms/out" \
    ont_s/ont_s.mitogenome.fa clr_s/clr_s.mitogenome.fa \
    hifi_s/hifi_s.mitogenome.fa ill_s/ill_s.mitogenome.fa \
    pair_s/pair_s.mitogenome.fa
# Each branch really ran: one step that only it has.
trace="${sandbox}/platforms/out/pipeline_info/execution_trace.txt"
for step in MEDAKA_CONSENSUS POOL_ASSEMBLIES HIFIASM_ASSEMBLE \
            GETORGANELLE_ASSEMBLE "PYPOLCA_POLISH (pair_s)" ; do
    if grep -qF ":${step}" "${trace}" 2> /dev/null ; then
        echo "  OK      ran ${step}"
    else
        echo "  FAIL    did not run ${step}"
        fail=1
    fi
done

echo
if (( fail != 0 )) ; then
    echo "stub-run: FAILED"
    exit 1
fi
echo "stub-run: OK"
