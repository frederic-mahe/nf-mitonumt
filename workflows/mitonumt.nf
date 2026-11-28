// The per-sample analysis: assemble -> polish -> final mitogenome ->
// annotation. main.nf validates the parameters, reads the samplesheet and
// builds the sample tuples; everything here reads each sample's resolved
// platform entry from its meta map (conf/platforms.config, PLT-*).

include { ASSEMBLE            } from '../subworkflows/assemble'
include { POLISH              } from '../subworkflows/polish'
include { FINALIZE_MITOGENOME } from '../modules/finalize_mitogenome'
include { MITOS2_ANNOTATE     } from '../modules/mitos2_annotate'
include { coerce_bool         } from '../modules/local/functions'

workflow MITONUMT {
    take:
    samples   // [meta, reads, sr_reads]: sr_reads is [] unless SRP is on
    refdata   // value channel: the MITOS2 reference data, [] when skipped

    main:
    ASSEMBLE(samples.map { meta, reads, sr_reads -> [meta, reads] })

    // Back to the full tuple, keyed by sample id: the drafts come out of a
    // groupTuple, so their order is not the samples' order.
    def drafts = ASSEMBLE.out.draft
        .map { meta, draft -> [meta.id, draft] }
        .join(samples.map { meta, reads, sr_reads -> [meta.id, meta, reads, sr_reads] })
        .map { id, draft, meta, reads, sr_reads -> [meta, draft, reads, sr_reads] }

    POLISH(drafts)

    FINALIZE_MITOGENOME(POLISH.out.polished)

    def ch_versions = ASSEMBLE.out.versions
        .mix(POLISH.out.versions)
        .mix(FINALIZE_MITOGENOME.out.versions)

    if (!coerce_bool(params.skip_annotation)) {
        MITOS2_ANNOTATE(FINALIZE_MITOGENOME.out.mitogenome, refdata)
        ch_versions = ch_versions.mix(MITOS2_ANNOTATE.out.versions)
    }

    emit:
    mitogenome = FINALIZE_MITOGENOME.out.mitogenome
    versions   = ch_versions
}
