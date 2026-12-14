#!/usr/bin/env bats
#
# Platform dispatch (conf/platforms.config):
#   PLT-01 every platform has a complete entry
#   PLT-02 command-line overrides apply to every sample and are recorded
#   PLT-03 under -stub-run, each platform drives exactly the processes its
#          entry names
#   PLT-04 an assembler with no module is rejected at startup
#
# The expected process set of PLT-03 is derived from the resolved config
# (`nextflow config -flat`), not hard-coded: the test asserts that the
# graph follows the entry, whatever the entry says. Only the polisher ->
# processes table below is written out, because that mapping is the
# workflow's (subworkflows/polish.nf), not the config's.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# The platforms SS-02 accepts, from the parser itself.
ss02_platforms() {
    python3 -c "
import sys
sys.path.insert(0, '${REPO_ROOT}/bin')
import parse_samplesheet
print('\n'.join(parse_samplesheet.PLATFORMS))"
}

# The keys PLT-01 requires, from functions.nf.
required_keys() {
    sed -n "/^def platform_keys()/,/^}/p" "${REPO_ROOT}/modules/local/functions.nf" \
        | grep -o "'[a-z_]*'" | tr -d "'"
}

# A value of the resolved per-platform table: config_value ont polisher
config_value() {
    nf_props | sed -nE "s/^params\.platforms\.${1}\.${2}=(.*)$/\1/p"
}

# The processes a stub run launched, one "NAME COUNT" line each, sorted:
# the short process name (alias included) and how many tasks it ran.
# Reads the trace of the last run in ${BATS_TEST_TMPDIR}/out.
launched() {
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") col = i; next }
                { sub(/ \(.*$/, "", $col); n = split($col, parts, ":"); print parts[n] }' \
        "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt" \
        | LC_ALL=C sort | uniq -c | awk '{ print $2, $1 }'
}

# The processes the polisher of an entry implies (subworkflows/polish.nf).
polisher_processes() {
    case "${1}" in
        medaka)             echo "DOUBLE_SEQUENCE MINIMAP2_ALIGN SELECT_POLISH_READS SEQKIT_POLISH MEDAKA_CONSENSUS" ;;
        racon)              echo "DOUBLE_SEQUENCE MINIMAP2_ALIGN SELECT_POLISH_READS SEQKIT_POLISH MINIMAP2_RACON1 RACON_POLISH1 MINIMAP2_RACON2 RACON_POLISH2" ;;
        polypolish_pypolca) echo "DOUBLE_SEQUENCE MINIMAP2_ALIGN SELECT_POLISH_READS SEQKIT_POLISH BWAMEM2_ALIGN POLYPOLISH_POLISH PYPOLCA_POLISH" ;;
        none)               echo "" ;;
    esac
}

# Expected "NAME COUNT" lines for a one-row samplesheet of platform $1.
expected_for() {
    local -r platform="${1}"
    local assemblers
    assemblers="$(config_value "${platform}" assemblers | tr -d "[]' " | tr ',' ' ')"
    local consensus
    consensus="$(config_value "${platform}" consensus | tr -d "'")"
    local polisher
    polisher="$(config_value "${platform}" polisher | tr -d "'")"
    local filter
    filter="$(config_value "${platform}" preprocess.filter | tr -d "'")"
    local recruit
    recruit="$(config_value "${platform}" preprocess.recruit)"
    local density
    density="$(config_value "${platform}" preprocess.min_bait_density)"
    local homopolymers
    homopolymers="$(config_value "${platform}" curation.homopolymers)"
    local frame
    frame="$(config_value "${platform}" curation.frame)"
    local clip_check
    clip_check="$(config_value "${platform}" clip_check)"
    local per_assembler=1
    {
        if [[ "${filter}" == "chopper" ]] ; then
            printf '%s\n' "NANOQ_RAW 1" "CHOPPER_FILTER 1" "NANOQ_FILTERED 1"
        fi
        if [[ "${filter}" == "length" ]] ; then
            printf '%s\n' "NANOQ_RAW 1" "SEQKIT_LENGTH_FILTER 1" "NANOQ_FILTERED 1"
        fi
        if [[ "${recruit}" == "true" ]] ; then
            printf '%s\n' "DIAMOND_READS 1" "MERGE_READ_IDS 1" "SEQKIT_CANDIDATES 1"
            if [[ -n "${density}" && "${density}" != "0" ]] ; then
                echo "FILTER_BAIT_DENSITY 1"
            fi
        fi
        if [[ "${consensus}" == "autocycler" ]] ; then
            per_assembler=4   # AUTOCYCLER_SUBSAMPLE --count 4
            echo "AUTOCYCLER_SUBSAMPLE 1"
            echo "AUTOCYCLER_CONSENSUS 1"
        fi
        if [[ "${consensus}" == "select" ]] ; then
            echo "POOL_ASSEMBLIES 1"
        fi
        local a
        for a in ${assemblers} ; do
            echo "${a^^}_ASSEMBLE ${per_assembler}"
        done
        local p
        for p in $(polisher_processes "${polisher}") ; do
            echo "${p} 1"
        done
        echo "DIAMOND_MAKEDB 1"
        echo "DIAMOND_DRAFT 1"
        if [[ "${clip_check}" == "true" ]] ; then
            printf '%s\n' "RASUSA_SUBSAMPLE 1" "DOUBLE_DRAFT 1" "MINIMAP2_CLIP 1" "SCORE_CLIPPING 1"   # ASM-10
        fi
        echo "SELECT_MITO_CONTIG 1"
        echo "DIAMOND_MITO 1"
        echo "ROTATE_MITOGENOME 1"
        echo "MITOS2_LOCATE 1"
        echo "REFINE_ROTATION 1"
        echo "FINALIZE_MITOGENOME 1"
        echo "MITOS2_ANNOTATE 1"
        echo "TRNASCAN_SE 1"
        echo "FINAL_ANNOTATION 1"   # CUR-09: every annotated sample
        if [[ "${homopolymers}" == "true" ]] ; then
            printf '%s\n' "MINIMAP2_CS 1" "HOMOPOLYMER_TABLE 1"   # CUR-01
        fi
        if [[ "${frame}" == "true" ]] ; then
            echo "FRAME_CHECK 1"   # CUR-05 (one-row sheet: no short-read table)
        fi
        echo "SAMPLE_SUMMARY 1"   # RPT-01
        echo "COLLECT_VERSIONS 1"
    } | LC_ALL=C sort
}

# ------------------------------------------------------------------ PLT-01

@test "PLT-01a every platform of SS-02 has every key in conf/platforms.config" {
    local props
    props="$(nf_props)"
    local platform key
    for platform in $(ss02_platforms) ; do
        for key in $(required_keys) ; do
            grep -qE "^params\.platforms\.${platform}\.${key}(=|\.)" <<< "${props}" || {
                echo "platform ${platform} lacks ${key}"; return 1
            }
        done
    done
}

@test "PLT-01b conf/platforms.config holds no platform SS-02 rejects" {
    local configured
    configured="$(nf_props | sed -nE 's/^params\.platforms\.([a-z_]+)\..*/\1/p' | sort -u)"
    [ "${configured}" = "$(ss02_platforms | sort)" ]
}

@test "PLT-01c the four keys named by PLT-01 are among the required keys" {
    local key
    for key in mapping_preset polish_min_identity assemblers polisher ; do
        required_keys | grep -qx "${key}" || { echo "${key} not required"; return 1; }
    done
}

@test "PLT-01d a platform entry with a missing key fails startup validation" {
    # A -c file merges into params.platforms rather than replacing it, so
    # a key cannot be removed from a shipped entry this way; an incomplete
    # extra entry exercises the same check.
    cat > "${BATS_TEST_TMPDIR}/broken.config" <<'EOF'
params.platforms.nanopore_r9 = [mapping_preset: 'map-ont', assemblers: ['flye']]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/broken.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'nanopore_r9' in conf/platforms.config lacks polish_min_identity, consensus, polisher, read_type_args"* ]]
    no_process_ran
}

# ------------------------------------------------------------------ PLT-02

@test "PLT-02a overrides apply to every platform entry in params.json" {
    nf_valid -stub-run --assemblers 'flye, raven' --polish_min_identity 0.9 \
             --mapping_preset lr:hq --polisher none
    [ "${status}" -eq 0 ]
    run python3 - "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" <<'PYTHON'
import json
import sys
record = json.load(open(sys.argv[1]))
assert record["params"]["assemblers"] == ["flye", "raven"], record["params"]
assert record["params"]["polish_min_identity"] == 0.9
assert record["params"]["mapping_preset"] == "lr:hq"
assert record["params"]["polisher"] == "none"
assert set(record["platforms"]) == {"ont", "pacbio_clr", "pacbio_hifi",
                                    "illumina"}
for name, entry in record["platforms"].items():
    assert entry["assemblers"] == ["flye", "raven"], name
    assert entry["polish_min_identity"] == 0.9, name
    assert entry["mapping_preset"] == "lr:hq", name
    assert entry["polisher"] == "none", name
print("ok")
PYTHON
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PLT-02b without overrides params.json holds the config values" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ]
    run python3 - "${BATS_TEST_TMPDIR}/out/pipeline_info/params.json" <<'PYTHON'
import json
import sys
record = json.load(open(sys.argv[1]))
assert record["params"]["assemblers"] is None
assert record["platforms"]["ont"]["polish_min_identity"] == 0.95
assert record["platforms"]["pacbio_clr"]["polisher"] == "none"
assert record["platforms"]["illumina"]["mapping_preset"] == "sr"
print("ok")
PYTHON
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PLT-02c an override reaches every sample of a mixed run" {
    # Long-read platforms only: Raven does not suit Illumina reads, and
    # D12 rejects such an override (PLT-02f).
    nf_run -stub-run --input "${SHEETS}/long_reads.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation \
           --assemblers raven --polisher none
    [ "${status}" -eq 0 ]
    run launched
    # Only Raven assembles, for all three samples: 4 autocycler subsets
    # each for ONT and HiFi, one whole-set assembly for CLR (consensus
    # 'select', ASM-06).
    [[ "${output}" == *"RAVEN_ASSEMBLE 9"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" != *"FLYE_ASSEMBLE"* ]]
    [[ "${output}" != *"GETORGANELLE_ASSEMBLE"* ]]
    [[ "${output}" != *"MEDAKA_CONSENSUS"* ]]
    [[ "${output}" != *"SELECT_POLISH_READS"* ]]
}

@test "PLT-02d the command-line values reach the tools' command lines" {
    nf_valid -stub-run --mapping_preset lr:hq --polish_min_identity 0.9
    [ "${status}" -eq 0 ]
    run find "${BATS_TEST_TMPDIR}/work" -name .command.sh \
        -exec grep -l -e "minimap2 -x lr:hq " {} +
    [ -n "${output}" ]
    run find "${BATS_TEST_TMPDIR}/work" -name .command.sh \
        -exec grep -l -e "--min-identity 0.9 " {} +
    [ -n "${output}" ]
}

@test "PLT-02e invalid override values are rejected at startup" {
    local args
    for args in "--polish_min_identity 1.5" "--polish_min_identity 0" \
                "--polish_min_identity abc" "--mapping_preset map-foo" \
                "--polisher pilon" ; do
        # shellcheck disable=SC2086 # word splitting is the point
        nf_valid ${args}
        [ "${status}" -ne 0 ] || { echo "accepted: ${args}"; return 1; }
        [[ "${output}" == *"Parameter validation failed"* ]]
        no_process_ran
    done
}

# PLT-02 / D12: an override must suit every platform present in the
# samplesheet, by the `suitable` lists of conf/platforms.config.

@test "PLT-02f an assembler unsuitable for a platform present is rejected" {
    nf_run --input "${SHEETS}/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation \
           --assemblers raven --polisher none
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"Parameter validation failed"* ]]
    # pair_s (ONT + Illumina) is an ONT sample whose short reads polish:
    # its platform is ont, where Raven suits.
    [[ "${output}" == *"--assemblers: raven does not suit platform illumina (sample ill_s); suitable there: getorganelle, megahit"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-02g a polisher unsuitable for a platform present is rejected" {
    # Short-read polishing on a long+short pair runs through the pair's
    # short reads already; as the long-read polisher it would run twice.
    nf_run --input "${SHEETS}/pair.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --skip_annotation --polisher polypolish_pypolca
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--polisher: polypolish_pypolca does not suit platform pacbio_clr (sample pair_s); suitable there: racon, none"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
    nf_run --input "${SHEETS}/illumina.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --skip_annotation --polisher medaka
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--polisher: medaka does not suit platform illumina (sample ill_s)"* ]]
}

@test "PLT-02h a mapping preset unsuitable for a platform present is rejected" {
    nf_valid --mapping_preset sr
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--mapping_preset: sr does not suit platform ont (sample ont_s); suitable there: map-ont, lr:hq"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-02i only the platforms present are checked" {
    # Canu suits ONT, not Illumina; no Illumina sample here.
    nf_valid -stub-run --assemblers canu --skip_annotation
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
}

@test "PLT-02j unsuitable overrides join the aggregated report" {
    nf_run --input "${SHEETS}/illumina.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --skip_annotation --assemblers flye --polisher racon \
           --mapping_preset map-ont --publish_mode bogus
    [ "${status}" -ne 0 ]
    local fragment
    for fragment in "--assemblers: flye does not suit" \
                    "--polisher: racon does not suit" \
                    "--mapping_preset: map-ont does not suit" \
                    "publish_mode" ; do
        [[ "${output}" == *"${fragment}"* ]] || { echo "missing: ${fragment}"; echo "${output}"; return 1; }
    done
}

@test "PLT-02k every assembler in a list must suit, not just one" {
    nf_run --input "${SHEETS}/pacbio_clr.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --skip_annotation --assemblers flye,hifiasm,myloasm
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"--assemblers: hifiasm, myloasm do not suit platform pacbio_clr (sample clr_s); suitable there: flye, raven, canu"* ]] \
        || { echo "${output}"; return 1; }
}

# The suitable lists themselves (conf/platforms.config).

# Items of a list-valued config entry, one per line: config_list ont suitable.assemblers
config_list() {
    config_value "${1}" "${2}" | tr -d "[]' " | tr ',' '\n'
}

@test "PLT-01e each entry's own values are among its suitable lists" {
    local platform value
    for platform in $(ss02_platforms) ; do
        for value in $(config_list "${platform}" assemblers) ; do
            config_list "${platform}" suitable.assemblers | grep -qx "${value}" \
                || { echo "${platform}: ${value} not suitable"; return 1; }
        done
        value="$(config_value "${platform}" polisher | tr -d "'")"
        config_list "${platform}" suitable.polishers | grep -qx "${value}" \
            || { echo "${platform}: ${value} not suitable"; return 1; }
        value="$(config_value "${platform}" mapping_preset | tr -d "'")"
        config_list "${platform}" suitable.mapping_presets | grep -qx "${value}" \
            || { echo "${platform}: ${value} not suitable"; return 1; }
    done
}

@test "PLT-01f a platform entry with incomplete suitable lists fails startup validation" {
    # A -c file merges into the shipped entries (see PLT-01d): an extra
    # entry carries the incomplete lists.
    cat > "${BATS_TEST_TMPDIR}/broken.config" <<'EOF'
params.platforms.nanopore_r9 = [mapping_preset: 'map-ont', polish_min_identity: 0.9, assemblers: ['flye'], consensus: 'autocycler', polisher: 'medaka', read_type_args: [flye: '--nano-raw'], suitable: [assemblers: ['flye']]]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/broken.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'nanopore_r9' in conf/platforms.config: suitable lacks polishers, mapping_presets"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PLT-01g a suitable list naming an unknown tool or preset fails validation" {
    cat > "${BATS_TEST_TMPDIR}/bad.config" <<'EOF'
params.platforms.ont.suitable = [assemblers: ['flye', 'spades'], polishers: ['medaka'], mapping_presets: ['map-ont']]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'ont' in conf/platforms.config: suitable.assemblers names spades"* ]] \
        || { echo "${output}"; return 1; }
}

@test "PLT-01h a suitable assembler that takes a read-type option has one there" {
    # Flye, Canu and metaMDBG need to be told the read type; an entry that
    # lists one as suitable must give its option, or an override would run
    # it with the wrong (default) read model. (hifiasm reads HiFi by
    # default and takes --ont for ONT: not checkable without naming a
    # platform, so it is left out.)
    local props
    props="$(nf_props)"
    local platform assembler
    for platform in $(ss02_platforms) ; do
        for assembler in $(config_list "${platform}" suitable.assemblers) ; do
            case "${assembler}" in
                flye|canu|metamdbg)
                    grep -qE "^params\.platforms\.${platform}\.read_type_args\.${assembler}=.*[^' ]" <<< "${props}" || {
                        echo "${platform}: ${assembler} suitable but no read-type option"; return 1
                    } ;;
            esac
        done
    done
}

# ------------------------------------------------------------------ PLT-03

@test "PLT-03 each platform drives exactly the processes its entry names" {
    local platform
    for platform in $(ss02_platforms) ; do
        nf_run -stub-run --input "${SHEETS}/${platform}.csv" \
               --outdir "${BATS_TEST_TMPDIR}/out" \
               --mitos_refdata "${FIXTURES}/mitos_refdata"
        [ "${status}" -eq 0 ] || { echo "${platform}: run failed"; echo "${output}"; return 1; }
        diff <(expected_for "${platform}") <(launched) || {
            echo "${platform}: launched processes differ from its entry (< expected, > launched)"
            return 1
        }
        rm -rf "${BATS_TEST_TMPDIR}/out"
    done
}

@test "PLT-03b a long+short pair adds the short-read polishing steps" {
    nf_run -stub-run --input "${SHEETS}/pair.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" \
           --mitos_refdata "${FIXTURES}/mitos_refdata"
    [ "${status}" -eq 0 ]
    diff <( { expected_for pacbio_clr
              printf '%s\n' "BWAMEM2_ALIGN 1" "POLYPOLISH_POLISH 1" "PYPOLCA_POLISH 1"
              # the short reads are selected first (POL-09)
              printf '%s\n' "DOUBLE_SR 1" "MINIMAP2_SR 1" "SELECT_SR_READS 1" "SEQKIT_SR 1"
            } | LC_ALL=C sort) <(launched)
}

# ------------------------------------------------------------------ PLT-04

@test "PLT-04a an assembler with no module is rejected, listing the valid names" {
    nf_valid --assemblers flye,spades
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'assemblers' must list one or more of canu, flye, getorganelle, hifiasm, megahit, metamdbg, myloasm, raven (got: 'flye,spades')"* ]]
    no_process_ran
}

@test "PLT-04b an empty assembler list is rejected" {
    nf_valid --assemblers ','
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'assemblers' must list one or more of"* ]]
}

@test "PLT-04c an unknown assembler in conf/platforms.config is rejected too" {
    cat > "${BATS_TEST_TMPDIR}/bad.config" <<'EOF'
params.platforms.ont.assemblers = ['flye', 'spades']
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'ont' in conf/platforms.config names unknown assembler(s) spades"* ]]
    no_process_ran
}

@test "PLT-04d the implemented names and the assembler modules agree" {
    local listed
    listed="$(sed -n "/^def implemented_assemblers()/,/^}/p" \
                  "${REPO_ROOT}/modules/local/functions.nf" \
              | grep -o "'[a-z0-9]*'" | tr -d "'" | sort)"
    local modules
    modules="$(find "${REPO_ROOT}/modules" -maxdepth 1 -name '*_assemble.nf' \
               | sed -E 's#^.*/(.*)_assemble\.nf$#\1#' | sort)"
    [ "${listed}" = "${modules}" ] || {
        echo "functions.nf: ${listed}"; echo "modules/: ${modules}"; return 1
    }
    # and each module is wired into the assemble subworkflow
    local name
    for name in ${listed} ; do
        grep -q "'${name}' in meta.assemblers" "${REPO_ROOT}/subworkflows/assemble.nf" || {
            echo "${name} is not dispatched in subworkflows/assemble.nf"; return 1
        }
    done
}
