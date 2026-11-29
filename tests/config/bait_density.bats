#!/usr/bin/env bats
#
# Bait-hit density filter on recruited reads (M1, D22):
#   RCR-06 on a platform whose preprocess.min_bait_density is above 0
#          (PacBio CLR: 0.6), a read recruited by the protein bait is kept
#          only when its DIAMOND hits cover at least that fraction of its
#          length; the per-read table is published in <sample>/qc/
#
# The rule itself is tested in tests/python/test_filter_bait_density.py.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export RUN="${BATS_FILE_TMPDIR}/all"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${RUN}" --input "${SHEETS}/all_platforms.csv" \
            --mitos_refdata "${FIXTURES}/mitos_refdata"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${RUN}/status")" = "0" ] || { cat "${RUN}/log"; return 1; }
}

@test "RCR-06a CLR protein-bait hits go through the density filter before the merge" {
    grep -q "filter_bait_density.py --reads clr_s.filtered.fastq.gz --hits clr_s.reads.diamond.tsv --min-density 0.6 --table clr_s.bait_density.tsv --out clr_s.reads.dense.tsv" \
        "$(task_script FILTER_BAIT_DENSITY clr_s "${RUN}")"
    grep -q "clr_s.reads.dense.tsv" "$(task_script MERGE_READ_IDS clr_s "${RUN}")"
}

@test "RCR-06b platforms with min_bait_density 0 (or none) are not filtered" {
    run awk -F'\t' 'NR > 1 && $3 ~ /FILTER_BAIT_DENSITY/ { sub(/.*\(/, "", $3); sub(/\)/, "", $3); print $3 }' \
        "${RUN}/out/pipeline_info/execution_trace.txt"
    [ "${output}" = "clr_s" ]
    grep -q "ont_s.reads.diamond.tsv" "$(task_script MERGE_READ_IDS ont_s "${RUN}")"
}

@test "RCR-06c the per-read density table is published in <sample>/qc/" {
    [ -f "${RUN}/out/clr_s/qc/clr_s.bait_density.tsv" ]
    [ ! -e "${RUN}/out/ont_s/qc/ont_s.bait_density.tsv" ]
}

@test "RCR-06d min_bait_density outside [0, 1] fails startup validation" {
    local value
    for value in 1.5 -0.1 "'x'" ; do
        cat > "${BATS_TEST_TMPDIR}/broken.config" <<EOF
params.platforms.nanopore_r9 = [mapping_preset: 'map-ont', polish_min_identity: 0.9, assemblers: ['flye'], consensus: 'autocycler', polisher: 'medaka', read_type_args: [flye: '--nano-raw'], suitable: [assemblers: ['flye'], polishers: ['medaka'], mapping_presets: ['map-ont']], preprocess: [filter: 'chopper', recruit: true, min_bait_density: ${value}]]
EOF
        nf_valid -c "${BATS_TEST_TMPDIR}/broken.config"
        [ "${status}" -ne 0 ] || { echo "accepted: ${value}"; return 1; }
        [[ "${output}" == *"platform 'nanopore_r9' in conf/platforms.config: preprocess.min_bait_density must be a number from 0 to 1"* ]] \
            || { echo "${output}"; return 1; }
        no_process_ran
    done
}
