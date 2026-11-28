#!/usr/bin/env bats
#
# The demo dataset (assets/demo/):
#   DEM-02 committed, synthetic, built by make_demo.sh with a fixed seed:
#          ONT reads at ~40x from the O. biroi mitogenome (D01), a
#          nuclear-like background, NUMT-like copies at ~88% identity, and
#          no private data
#   DEM-03 re-running make_demo.sh reproduces the committed files byte for
#          byte (needs the pinned badread; skipped otherwise)
#
# DEM-01, DEM-04 and DEM-05 need the real tools and come with M1.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    DEMO="${REPO_ROOT}/assets/demo"
}

# Read origins from the badread headers: "<id> <contig>,<strand>,<a>-<b> ...".
origins() {
    gzip -dc "${DEMO}/ont_reads.fastq.gz" | awk 'NR % 4 == 1 { split($2, f, ","); print f[1] }'
}

# ------------------------------------------------------------------ DEM-02

@test "DEM-02a the demo files are committed" {
    local f
    for f in make_demo.sh simulate_genome.py NC_137528.1.fasta \
             ont_reads.fastq.gz numts.tsv samplesheet.csv ; do
        git -C "${REPO_ROOT}" ls-files --error-unmatch "assets/demo/${f}" > /dev/null || {
            echo "assets/demo/${f} is not tracked"; return 1
        }
    done
}

@test "DEM-02b the seed mitogenome is the O. biroi RefSeq NC_137528.1 (17,349 bp)" {
    run head -n 1 "${DEMO}/NC_137528.1.fasta"
    [[ "${output}" == ">NC_137528.1 Ooceraea biroi mitochondrial"* ]]
    [ "$(grep -v '^>' "${DEMO}/NC_137528.1.fasta" | tr -d '\n' | wc -c)" -eq 17349 ]
}

@test "DEM-02c the samplesheet is valid and names one ONT sample" {
    run python3 "${REPO_ROOT}/bin/parse_samplesheet.py" "${DEMO}/samplesheet.csv"
    [ "${status}" -eq 0 ]
    [ "${#lines[@]}" -eq 2 ]
    [[ "${lines[1]}" == "biroi_demo"$'\t'*$'\t'"ont"$'\t'*"/assets/demo/ont_reads.fastq.gz"* ]]
}

@test "DEM-02d the reads come only from the mitogenome and the synthetic background" {
    run bash -c "$(declare -f origins); DEMO='${DEMO}'; origins | LC_ALL=C sort -u | tr '\n' ' '"
    # badread's own junk and random reads (1% each) are the only others
    [ "${output}" = "NC_137528.1 junk_seq nuclear random_seq " ]
}

@test "DEM-02e the mitogenome is at ~40x" {
    local bases
    bases="$(gzip -dc "${DEMO}/ont_reads.fastq.gz" \
        | awk 'NR % 4 == 1 { mito = ($2 ~ /^NC_137528/) } NR % 4 == 2 && mito { n += length($0) } END { print n }')"
    # 40x of 17,349 bp, within 15%
    [ "${bases}" -gt $(( 17349 * 34 )) ] && [ "${bases}" -lt $(( 17349 * 46 )) ] || {
        echo "mito bases: ${bases}"; return 1
    }
}

@test "DEM-02f the background carries NUMT-like copies at ~88% identity, and reads cover them" {
    run awk -F'\t' 'NR > 1 && ($6 < 0.85 || $6 > 0.91) { print }' "${DEMO}/numts.tsv"
    [ -z "${output}" ] || { echo "identity out of range: ${output}"; return 1; }
    [ "$(tail -n +2 "${DEMO}/numts.tsv" | wc -l)" -ge 3 ]
    local covering
    covering="$(gzip -dc "${DEMO}/ont_reads.fastq.gz" | awk -v numts="${DEMO}/numts.tsv" '
        BEGIN { while ((getline line < numts) > 0) { if (line ~ /^nuclear_start/) continue
                split(line, f, "\t"); n++; s[n] = f[1]; e[n] = f[2] } }
        NR % 4 == 1 && $2 ~ /^nuclear,/ {
            split($2, f, ","); split(f[3], r, "-")
            for (i = 1; i <= n; i++) if (r[1] < e[i] && r[2] > s[i]) { c++; break } }
        END { print c + 0 }')"
    [ "${covering}" -ge 10 ] || { echo "reads over NUMT-like copies: ${covering}"; return 1; }
}

@test "DEM-02g make_demo.sh is seeded and pins badread" {
    grep -q '^readonly SEED=[0-9]' "${DEMO}/make_demo.sh"
    # shellcheck disable=SC2016 # the literal text of make_demo.sh
    grep -q -e '--seed "${seed}"' "${DEMO}/make_demo.sh"
    grep -q '^readonly BADREAD_VERSION="[0-9.]*"' "${DEMO}/make_demo.sh"
}

@test "DEM-02h no private sample is named in the demo data" {
    # The data files only: make_demo.sh's header names F192 to say it is
    # not used.
    run bash -c "gzip -dc '${DEMO}/ont_reads.fastq.gz' \
        | cat - '${DEMO}/NC_137528.1.fasta' '${DEMO}/numts.tsv' '${DEMO}/samplesheet.csv' \
        | grep -ciE 'F192|Boundou|emeryi'"
    [ "${output}" = "0" ]
}

# ------------------------------------------------------------------ DEM-03

@test "DEM-03 make_demo.sh reproduces the committed files byte for byte" {
    require_tools badread
    local -r pinned="$(sed -nE 's/^readonly BADREAD_VERSION="(.*)"$/\1/p' "${DEMO}/make_demo.sh")"
    [[ "$(badread --version 2>&1)" == *"${pinned}"* ]] || skip "badread is not ${pinned}"
    run bash "${DEMO}/make_demo.sh" "${BATS_TEST_TMPDIR}/rebuilt"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local f
    for f in ont_reads.fastq.gz numts.tsv samplesheet.csv ; do
        cmp "${DEMO}/${f}" "${BATS_TEST_TMPDIR}/rebuilt/${f}" || {
            echo "${f} differs"; return 1
        }
    done
}
