// Read QC and filtering (QC-01, QC-02), dispatched on the sample's
// preprocess.filter (conf/platforms.config):
//
//   chopper  nanoq stats -> chopper -> nanoq stats (ONT)
//   none     the reads as they are (the other platforms until M2)

include { NANOQ_STATS as NANOQ_RAW      } from '../modules/nanoq_stats'
include { NANOQ_STATS as NANOQ_FILTERED } from '../modules/nanoq_stats'
include { CHOPPER_FILTER                } from '../modules/chopper_filter'

workflow QC {
    take:
    samples   // [meta, reads, sr_reads]

    main:
    def to_filter = samples.filter { meta, reads, sr -> meta.preprocess.filter == 'chopper' }

    NANOQ_RAW(to_filter.map { meta, reads, sr -> [meta, reads] }, 'raw')
    CHOPPER_FILTER(to_filter.map { meta, reads, sr -> [meta, reads] })
    NANOQ_FILTERED(CHOPPER_FILTER.out.reads, 'filtered')

    def filtered = CHOPPER_FILTER.out.reads
        .join(to_filter.map { meta, reads, sr -> [meta, sr] })

    def ch_versions = NANOQ_RAW.out.versions
        .mix(CHOPPER_FILTER.out.versions)
        .mix(NANOQ_FILTERED.out.versions)

    emit:
    reads = filtered.mix(samples.filter { meta, reads, sr -> meta.preprocess.filter == 'none' })
    versions = ch_versions
}
