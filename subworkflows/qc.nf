// Read QC and filtering (QC-01, QC-02, QC-04), dispatched on the sample's
// preprocess.filter (conf/platforms.config):
//
//   chopper  nanoq stats -> chopper (quality, length) -> nanoq stats (ONT)
//   length   nanoq stats -> seqkit seq (length only) -> nanoq stats (CLR)
//   none     the reads as they are (HiFi; Illumina until M2)

include { NANOQ_STATS as NANOQ_RAW      } from '../modules/nanoq_stats'
include { NANOQ_STATS as NANOQ_FILTERED } from '../modules/nanoq_stats'
include { CHOPPER_FILTER                } from '../modules/chopper_filter'
include { SEQKIT_LENGTH_FILTER          } from '../modules/seqkit_length_filter'

workflow QC {
    take:
    samples   // [meta, reads, sr_reads]

    main:
    def by_filter = samples.branch { meta, reads, sr ->
        chopper: meta.preprocess.filter == 'chopper'
        length:  meta.preprocess.filter == 'length'
        none:    true
    }

    CHOPPER_FILTER(by_filter.chopper.map { meta, reads, sr -> [meta, reads] })
    SEQKIT_LENGTH_FILTER(by_filter.length.map { meta, reads, sr -> [meta, reads] })
    def filtered_reads = CHOPPER_FILTER.out.reads.mix(SEQKIT_LENGTH_FILTER.out.reads)

    def to_filter = by_filter.chopper.mix(by_filter.length)
    NANOQ_RAW(to_filter.map { meta, reads, sr -> [meta, reads] }, 'raw')
    NANOQ_FILTERED(filtered_reads, 'filtered')

    def filtered = filtered_reads
        .join(to_filter.map { meta, reads, sr -> [meta, sr] })

    def ch_versions = NANOQ_RAW.out.versions
        .mix(CHOPPER_FILTER.out.versions)
        .mix(SEQKIT_LENGTH_FILTER.out.versions)
        .mix(NANOQ_FILTERED.out.versions)

    emit:
    reads = filtered.mix(by_filter.none)
    // read statistics of the filtered reads, [meta, nanoq.txt] (RPT-02)
    filtered_stats = NANOQ_FILTERED.out.stats
    versions = ch_versions
}
