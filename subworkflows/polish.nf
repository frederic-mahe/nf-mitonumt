// Draft -> polished mitogenome, dispatched on the sample's `polisher`.
//
//   medaka              select reads -> Medaka
//   racon               select reads -> (minimap2 -> Racon) x 2
//   polypolish_pypolca  select reads -> bwa-mem2 -> Polypolish -> pypolca
//   none                the draft as is
//
// "select reads" maps the reads to the draft with the sample's minimap2
// preset and keeps those at or above its polish_min_identity: NUMT-like
// reads stay out of polishing (POL-*, M1). In M1: the draft is doubled
// (POL-04), minimap2 maps the filtered reads to it, SELECT_POLISH_READS
// writes the IDs of the reads that pass (POL-01) and seqkit extracts them
// (POL-05).
//
// Short-read polishing (SRP, a long+short pair, SS-05) runs after the
// long-read polisher, through the same bwa-mem2 -> Polypolish -> pypolca
// steps as the illumina main path: the two inputs are mixed, so each
// sample goes through those steps at most once.

include { DOUBLE_SEQUENCE                   } from '../modules/double_sequence'
include { MINIMAP2_ALIGN                    } from '../modules/minimap2_align'
include { MINIMAP2_ALIGN as MINIMAP2_RACON1 } from '../modules/minimap2_align'
include { MINIMAP2_ALIGN as MINIMAP2_RACON2 } from '../modules/minimap2_align'
include { SELECT_POLISH_READS               } from '../modules/select_polish_reads'
include { SEQKIT_GREP as SEQKIT_POLISH       } from '../modules/seqkit_grep'
include { MEDAKA_CONSENSUS                  } from '../modules/medaka_consensus'
include { RACON_POLISH as RACON_POLISH1     } from '../modules/racon_polish'
include { RACON_POLISH as RACON_POLISH2     } from '../modules/racon_polish'
include { BWAMEM2_ALIGN                     } from '../modules/bwamem2_align'
include { POLYPOLISH_POLISH                 } from '../modules/polypolish_polish'
include { PYPOLCA_POLISH                    } from '../modules/pypolca_polish'
include { DOUBLE_SEQUENCE as DOUBLE_SR      } from '../modules/double_sequence'
include { MINIMAP2_ALIGN as MINIMAP2_SR     } from '../modules/minimap2_align'
include { SELECT_POLISH_READS as SELECT_SR_READS } from '../modules/select_polish_reads'
include { SEQKIT_GREP as SEQKIT_SR          } from '../modules/seqkit_grep'

workflow POLISH {
    take:
    drafts   // [meta, draft, reads, sr_reads]

    main:
    def to_polish = drafts.filter { meta, draft, reads, sr -> meta.polisher != 'none' }

    DOUBLE_SEQUENCE(to_polish.map { meta, draft, reads, sr -> [meta, draft] })
    MINIMAP2_ALIGN(DOUBLE_SEQUENCE.out.doubled
        .join(to_polish.map { meta, draft, reads, sr -> [meta, reads] }), 'select')
    SELECT_POLISH_READS(MINIMAP2_ALIGN.out.paf
        .join(to_polish.map { meta, draft, reads, sr -> [meta, [reads].flatten().size() == 2] }))
    SEQKIT_POLISH(to_polish
        .map { meta, draft, reads, sr -> [meta, reads] }
        .join(SELECT_POLISH_READS.out.ids), 'polish')

    // [meta, draft, selected reads]
    def selected = to_polish
        .map { meta, draft, reads, sr -> [meta, draft] }
        .join(SEQKIT_POLISH.out.reads)

    MEDAKA_CONSENSUS(selected.filter { meta, draft, reads -> meta.polisher == 'medaka' })

    def racon_in = selected.filter { meta, draft, reads -> meta.polisher == 'racon' }
    MINIMAP2_RACON1(racon_in, 'racon1')
    RACON_POLISH1(racon_in.join(MINIMAP2_RACON1.out.paf), 1)
    def racon_round2 = RACON_POLISH1.out.polished
        .join(racon_in.map { meta, draft, reads -> [meta, reads] })
    MINIMAP2_RACON2(racon_round2, 'racon2')
    RACON_POLISH2(racon_round2.join(MINIMAP2_RACON2.out.paf), 2)

    def long_polished = MEDAKA_CONSENSUS.out.polished
        .mix(RACON_POLISH2.out.polished)
        .mix(drafts
            .filter { meta, draft, reads, sr -> meta.polisher == 'none' }
            .map { meta, draft, reads, sr -> [meta, draft] })

    // [meta, draft, short reads]: the illumina main path and SRP.
    def short_main = selected.filter { meta, draft, reads -> meta.polisher == 'polypolish_pypolca' }
    // SRP: the short reads are selected like the Illumina main path, on
    // the long-read-polished draft, with the short-read platform's preset
    // and identity cut-off (POL-09). The selection steps see a meta map
    // carrying those settings; the selected reads go back onto the
    // sample's own meta map (by id) for bwa-mem2 -> Polypolish -> pypolca.
    def srp_in = long_polished
        .filter { meta, draft -> meta.srp }
        .join(drafts.map { meta, draft, reads, sr -> [meta, sr] })
    def srp_sel = srp_in.map { meta, draft, sr ->
        [meta + [mapping_preset: meta.sr_mapping_preset, polish_min_identity: meta.sr_polish_min_identity,
                 polish_label: 'sr_polish_reads'], draft, sr]
    }
    DOUBLE_SR(srp_sel.map { meta, draft, sr -> [meta, draft] })
    MINIMAP2_SR(DOUBLE_SR.out.doubled
        .join(srp_sel.map { meta, draft, sr -> [meta, sr] }), 'sr_select')
    SELECT_SR_READS(MINIMAP2_SR.out.paf
        .join(srp_sel.map { meta, draft, sr -> [meta, [sr].flatten().size() == 2] }))
    SEQKIT_SR(srp_sel
        .map { meta, draft, sr -> [meta, sr] }
        .join(SELECT_SR_READS.out.ids), 'sr_polish')
    def srp = srp_in
        .map { meta, draft, sr -> [meta.id, meta, draft] }
        .join(SEQKIT_SR.out.reads.map { meta, reads -> [meta.id, reads] })
        .map { id, meta, draft, reads -> [meta, draft, reads] }
    def short_in = short_main.mix(srp)

    BWAMEM2_ALIGN(short_in)
    POLYPOLISH_POLISH(short_in.join(BWAMEM2_ALIGN.out.sam))
    PYPOLCA_POLISH(POLYPOLISH_POLISH.out.polished
        .join(short_in.map { meta, draft, reads -> [meta, reads] }))

    def ch_versions = DOUBLE_SEQUENCE.out.versions
        .mix(MINIMAP2_ALIGN.out.versions)
        .mix(SELECT_POLISH_READS.out.versions)
        .mix(SEQKIT_POLISH.out.versions)
        .mix(MEDAKA_CONSENSUS.out.versions)
        .mix(MINIMAP2_RACON1.out.versions)
        .mix(RACON_POLISH1.out.versions)
        .mix(MINIMAP2_RACON2.out.versions)
        .mix(RACON_POLISH2.out.versions)
        .mix(BWAMEM2_ALIGN.out.versions)
        .mix(POLYPOLISH_POLISH.out.versions)
        .mix(PYPOLCA_POLISH.out.versions)
        .mix(DOUBLE_SR.out.versions)
        .mix(MINIMAP2_SR.out.versions)
        .mix(SELECT_SR_READS.out.versions)
        .mix(SEQKIT_SR.out.versions)

    emit:
    polished = long_polished
        .filter { meta, draft -> !meta.srp }
        .mix(PYPOLCA_POLISH.out.polished)
    versions = ch_versions
    // The selected polishing reads, [meta, reads] (none when the polisher
    // is 'none'): the curation modules count bases on them (CUR-01).
    polish_reads = SEQKIT_POLISH.out.reads
    // The selected short polishing reads of a long+short sample (POL-09),
    // [meta, reads], meta carrying the short-read preset: the frame check
    // counts bases on them too (CUR-05).
    sr_polish_reads = SEQKIT_SR.out.reads
    // The per-read table (POL-02), for the sample summary (RPT-01), and the
    // map it comes from (reads on the doubled draft, RPT-02).
    polish_table = SELECT_POLISH_READS.out.table
    select_paf = MINIMAP2_ALIGN.out.paf
}
