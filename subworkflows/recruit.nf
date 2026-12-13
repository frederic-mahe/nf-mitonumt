// Recruitment of candidate mito reads (RCR-*), on samples whose platform
// has preprocess.recruit (the long-read platforms, D14):
//
//   DIAMOND blastx on the bait proteins            (protein bait, RCR-01)
//   bait-hit density filter, when the platform's
//   preprocess.min_bait_density is above 0 (CLR)   (RCR-06)
//   minimap2 on --bait_nucleotides, when given     (nucleotide bait, RCR-02)
//   union of the hit read IDs                      (RCR-03)
//   seqkit grep: the candidate reads               (RCR-04)
//
// Other samples pass through with all their reads.

include { DIAMOND_BLASTX as DIAMOND_READS     } from '../modules/diamond_blastx'
include { MINIMAP2_ALIGN as MINIMAP2_BAITS    } from '../modules/minimap2_align'
include { FILTER_BAIT_HITS                  } from '../modules/filter_bait_hits'
include { FILTER_BAIT_DENSITY                 } from '../modules/filter_bait_density'
include { MERGE_READ_IDS                      } from '../modules/merge_read_ids'
include { SEQKIT_GREP as SEQKIT_CANDIDATES    } from '../modules/seqkit_grep'

workflow RECRUIT {
    take:
    reads   // [meta, reads]: the filtered reads
    db      // value channel: the DIAMOND bait database

    main:
    def to_recruit = reads.filter { meta, files -> meta.preprocess.recruit }

    DIAMOND_READS(to_recruit, db, 'reads')
    def protein_hits = DIAMOND_READS.out.hits.branch { meta, tsv ->
        dense: (meta.preprocess.min_bait_density ?: 0) > 0
        all:   true
    }
    FILTER_BAIT_DENSITY(to_recruit.join(protein_hits.dense))
    def hits = protein_hits.all.mix(FILTER_BAIT_DENSITY.out.hits)
        .map { meta, tsv -> [meta, [tsv]] }
    def ch_versions = DIAMOND_READS.out.versions.mix(FILTER_BAIT_DENSITY.out.versions)

    if (params.bait_nucleotides) {
        def baits = file("${params.bait_nucleotides}", checkIfExists: true)
        MINIMAP2_BAITS(to_recruit.map { meta, files -> [meta, baits, files] }, 'baits')
        // only hits covering most of the read recruit it (RCR-08)
        FILTER_BAIT_HITS(MINIMAP2_BAITS.out.paf)
        hits = hits.join(FILTER_BAIT_HITS.out.paf)
            .map { meta, tables, paf -> [meta, tables + [paf]] }
        ch_versions = ch_versions.mix(MINIMAP2_BAITS.out.versions)
            .mix(FILTER_BAIT_HITS.out.versions)
    }

    MERGE_READ_IDS(hits)
    SEQKIT_CANDIDATES(to_recruit.join(MERGE_READ_IDS.out.ids), 'candidates')

    ch_versions = ch_versions
        .mix(MERGE_READ_IDS.out.versions)
        .mix(SEQKIT_CANDIDATES.out.versions)

    emit:
    candidates = SEQKIT_CANDIDATES.out.reads
        .mix(reads.filter { meta, files -> !meta.preprocess.recruit })
    versions = ch_versions
}
