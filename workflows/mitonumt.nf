// The per-sample analysis: read QC -> recruitment -> assembly -> polishing
// -> rotation (refined on a first MITOS2 pass when annotating) -> final
// mitogenome -> annotation. main.nf validates the
// parameters, reads the samplesheet and builds the sample tuples;
// everything here reads each sample's resolved platform entry from its
// meta map (conf/platforms.config, PLT-*).

include { QC                                } from '../subworkflows/qc'
include { RECRUIT                           } from '../subworkflows/recruit'
include { ASSEMBLE                          } from '../subworkflows/assemble'
include { POLISH                            } from '../subworkflows/polish'
include { DIAMOND_MAKEDB                    } from '../modules/diamond_makedb'
include { DIAMOND_BLASTX as DIAMOND_DRAFT   } from '../modules/diamond_blastx'
include { SELECT_MITO_CONTIG                } from '../modules/select_mito_contig'
include { RASUSA_SUBSAMPLE                  } from '../modules/rasusa_subsample'
include { DOUBLE_SEQUENCE as DOUBLE_DRAFT   } from '../modules/double_sequence'
include { MINIMAP2_ALIGN as MINIMAP2_CLIP   } from '../modules/minimap2_align'
include { SCORE_CLIPPING                    } from '../modules/score_clipping'
include { MINIMAP2_ALIGN as MINIMAP2_PARTIAL } from '../modules/minimap2_align'
include { PARTIAL_PIECES                    } from '../modules/partial_pieces'
include { DIAMOND_BLASTX as DIAMOND_MITO    } from '../modules/diamond_blastx'
include { ROTATE_MITOGENOME                 } from '../modules/rotate_mitogenome'
include { FINALIZE_MITOGENOME               } from '../modules/finalize_mitogenome'
include { MITOS2_ANNOTATE as MITOS2_LOCATE  } from '../modules/mitos2_annotate'
include { REFINE_ROTATION                   } from '../modules/refine_rotation'
include { MITOS2_ANNOTATE                   } from '../modules/mitos2_annotate'
include { TRNASCAN_SE                       } from '../modules/trnascan_se'
include { MINIMAP2_CS                       } from '../modules/minimap2_cs'
include { HOMOPOLYMER_TABLE                 } from '../modules/homopolymer_table'
include { MINIMAP2_CS as MINIMAP2_CS_SR    } from '../modules/minimap2_cs'
include { HOMOPOLYMER_TABLE as HOMOPOLYMER_TABLE_SR } from '../modules/homopolymer_table'
include { FRAME_CHECK                       } from '../modules/frame_check'
include { HOMOPOLYMER_RESOLVE               } from '../modules/homopolymer_resolve'
include { TRNA_RESCUE                       } from '../modules/trna_rescue'
include { INFERNAL_CMSEARCH                 } from '../modules/infernal_cmsearch'
include { TRNA_REALIGN                      } from '../modules/trna_realign'
include { RRNA_ENDS                         } from '../modules/rrna_ends'
include { NHMMER_RRNA                       } from '../modules/nhmmer_rrna'
include { MINIPROT_ALIGN                    } from '../modules/miniprot_align'
include { GENE_ENDS                         } from '../modules/gene_ends'
include { FINAL_ANNOTATION                  } from '../modules/final_annotation'
include { SAMPLE_SUMMARY                    } from '../modules/sample_summary'
include { FAILED_SUMMARY                    } from '../modules/failed_summary'
include { NUMT                              } from '../subworkflows/numt'
include { coerce_bool                       } from '../modules/local/functions'
include { curation_of                       } from '../modules/local/functions'

workflow MITONUMT {
    take:
    samples   // [meta, reads, sr_reads]: sr_reads is [] unless SRP is on
    refdata   // value channel: the MITOS2 reference data, [] when skipped
    baits     // value channel: the bait proteins (FASTA)

    main:
    QC(samples)
    DIAMOND_MAKEDB(baits)
    RECRUIT(QC.out.reads.map { meta, reads, sr_reads -> [meta, reads] }, DIAMOND_MAKEDB.out.db)
    ASSEMBLE(RECRUIT.out.candidates)

    // The mitogenome among the draft's contigs (ASM-02).
    DIAMOND_DRAFT(ASSEMBLE.out.draft, DIAMOND_MAKEDB.out.db, 'draft')

    // Read-clipping check (ASM-10), where the platform entry asks for it:
    // a seeded subsample of the reads the assemblers saw, mapped to the
    // doubled draft; the selection ranks flagged contigs last.
    def clip_drafts = ASSEMBLE.out.draft.filter { meta, draft -> meta.clip_check == true }
    RASUSA_SUBSAMPLE(RECRUIT.out.candidates.filter { meta, reads -> meta.clip_check == true })
    DOUBLE_DRAFT(clip_drafts)
    MINIMAP2_CLIP(DOUBLE_DRAFT.out.doubled
        .map { meta, doubled -> [meta.id, meta, doubled] }
        .join(RASUSA_SUBSAMPLE.out.reads.map { meta, reads -> [meta.id, reads] })
        .map { id, meta, doubled, reads -> [meta, doubled, reads] }, 'clip')
    SCORE_CLIPPING(clip_drafts
        .map { meta, draft -> [meta.id, meta, draft] }
        .join(MINIMAP2_CLIP.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, draft, paf -> [meta, draft, paf] })

    SELECT_MITO_CONTIG(ASSEMBLE.out.draft.join(DIAMOND_DRAFT.out.hits)
        .map { meta, draft, hits -> [meta.id, meta, draft, hits] }
        .join(SCORE_CLIPPING.out.table.map { meta, table -> [meta.id, table] }, remainder: true)
        .filter { row -> row[1] != null }
        .map { id, meta, draft, hits, table -> [meta, draft, hits, table ?: []] })

    // Partial result (ASM-12): a sample whose selection found no candidate
    // emits no draft (its task failed; the sample still fails). Its draft's
    // contigs with PCGs, with the reads the assemblers saw mapped to them.
    def unselected = ASSEMBLE.out.draft.join(DIAMOND_DRAFT.out.hits)
        .map { meta, draft, hits -> [meta.id, meta, draft, hits] }
        .join(SELECT_MITO_CONTIG.out.draft.map { meta, chosen -> [meta.id, chosen] }, remainder: true)
        .filter { row -> row[1] != null && row[4] == null }
        .map { id, meta, draft, hits, chosen -> [id, meta, draft, hits] }
    MINIMAP2_PARTIAL(unselected
        .map { id, meta, draft, hits -> [id, meta, draft] }
        .join(RECRUIT.out.candidates.map { meta, reads -> [meta.id, reads] })
        .map { id, meta, draft, reads -> [meta, draft, reads] }, 'partial')
    PARTIAL_PIECES(unselected
        .join(MINIMAP2_PARTIAL.out.paf.map { meta, paf -> [meta.id, paf] })
        .map { id, meta, draft, hits, paf -> [meta, draft, hits, paf] })

    // Back to the full tuple, keyed by sample id: the drafts come out of a
    // groupTuple, so their order is not the samples' order. Polishing gets
    // all the filtered reads, not only the candidates (RCR-04).
    def drafts = SELECT_MITO_CONTIG.out.draft
        .map { meta, draft -> [meta.id, draft] }
        .join(QC.out.reads.map { meta, reads, sr_reads -> [meta.id, meta, reads, sr_reads] })
        .map { id, draft, meta, reads, sr_reads -> [meta, draft, reads, sr_reads] }

    POLISH(drafts)

    // cox1 to position 1, forward strand (FIN-01).
    DIAMOND_MITO(POLISH.out.polished, DIAMOND_MAKEDB.out.db, 'mito')
    ROTATE_MITOGENOME(POLISH.out.polished.join(DIAMOND_MITO.out.hits))
    ROTATE_MITOGENOME.out.rotated.subscribe { meta, fasta ->
        if (fasta.withReader { reader -> reader.readLine() }.contains('rotated=no'))
            log.warn "${meta.id}: no cox1 hit on the bait proteins, mitogenome left unrotated (FIN-03)"
    }

    // With annotation, the start moves onto MITOS2's cox1 start (FIN-04).
    def annotate = !coerce_bool(params.skip_annotation)
    def rotated = ROTATE_MITOGENOME.out.rotated
    def ch_refine_versions = channel.empty()
    if (annotate) {
        MITOS2_LOCATE(rotated, refdata)
        REFINE_ROTATION(rotated.join(MITOS2_LOCATE.out.annotation))
        rotated = REFINE_ROTATION.out.refined
        ch_refine_versions = MITOS2_LOCATE.out.versions.mix(REFINE_ROTATION.out.versions)
    }

    FINALIZE_MITOGENOME(rotated)

    def ch_versions = QC.out.versions
        .mix(DIAMOND_MAKEDB.out.versions)
        .mix(RECRUIT.out.versions)
        .mix(ASSEMBLE.out.versions)
        .mix(DIAMOND_DRAFT.out.versions)
        .mix(RASUSA_SUBSAMPLE.out.versions)
        .mix(DOUBLE_DRAFT.out.versions)
        .mix(MINIMAP2_CLIP.out.versions)
        .mix(SCORE_CLIPPING.out.versions)
        .mix(MINIMAP2_PARTIAL.out.versions)
        .mix(PARTIAL_PIECES.out.versions)
        .mix(SELECT_MITO_CONTIG.out.versions)
        .mix(POLISH.out.versions)
        .mix(DIAMOND_MITO.out.versions)
        .mix(ROTATE_MITOGENOME.out.versions)
        .mix(ch_refine_versions)
        .mix(FINALIZE_MITOGENOME.out.versions)

    def ch_annotation = channel.empty()
    def ch_rescue = channel.empty()
    def ch_beds = channel.empty()
    if (annotate) {
        MITOS2_ANNOTATE(FINALIZE_MITOGENOME.out.mitogenome, refdata)
        TRNASCAN_SE(FINALIZE_MITOGENOME.out.mitogenome)
        ch_annotation = MITOS2_ANNOTATE.out.annotation
        ch_versions = ch_versions
            .mix(MITOS2_ANNOTATE.out.versions)
            .mix(TRNASCAN_SE.out.versions)

        // tRNA rescue (CUR-02): MITOS2's BED and tRNAscan-SE's hits.
        def rescue_in = FINALIZE_MITOGENOME.out.mitogenome
            .filter { meta, fasta -> curation_of(meta).trna_rescue == true }
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(MITOS2_ANNOTATE.out.annotation.map { meta, dir -> [meta.id, dir] })
            .join(TRNASCAN_SE.out.trnas.map { meta, txt, ss -> [meta.id, txt] })
            .map { id, meta, fasta, dir, txt -> [meta, fasta, dir, txt] }
        TRNA_RESCUE(rescue_in)
        ch_rescue = TRNA_RESCUE.out.report
        ch_versions = ch_versions.mix(TRNA_RESCUE.out.versions)

        // Short tRNAs (CUR-08): on the tRNA-rescue BED when that runs for
        // the sample, else on MITOS2's.
        def wants_realign = { meta -> curation_of(meta).trna_realign == true }
        def mitos_bed = MITOS2_ANNOTATE.out.annotation
            .map { meta, dir -> [meta, dir.resolve('result.bed')] }
        def rescued_bed = mitos_bed
            .filter { meta, bed -> !(curation_of(meta).trna_rescue == true) }
            .mix(TRNA_RESCUE.out.bed)
        INFERNAL_CMSEARCH(FINALIZE_MITOGENOME.out.mitogenome
            .filter { meta, fasta -> wants_realign.call(meta) }, refdata)
        def realign_in = rescued_bed
            .filter { meta, bed -> wants_realign.call(meta) }
            .map { meta, bed -> [meta.id, meta, bed] }
            .join(TRNASCAN_SE.out.trnas.map { meta, txt, ss -> [meta.id, txt] })
            .join(INFERNAL_CMSEARCH.out.table.map { meta, tbl -> [meta.id, tbl] })
            .map { id, meta, bed, txt, tbl -> [meta, bed, txt, tbl] }
        TRNA_REALIGN(realign_in)
        ch_versions = ch_versions
            .mix(INFERNAL_CMSEARCH.out.versions)
            .mix(TRNA_REALIGN.out.versions)
        // The tRNAs as corrected so far: the short-tRNA BED when that runs,
        // else the tRNA-rescue BED, else MITOS2's.
        def trna_bed = rescued_bed
            .filter { meta, bed -> !wants_realign.call(meta) }
            .mix(TRNA_REALIGN.out.bed)

        // rRNA ends (CUR-03): on the tRNA-rescue BED when that runs for
        // the sample, else on MITOS2's.
        // With curation.trna_realign: on the short-tRNA BED (CUR-08).
        def wants_rrna = { meta -> curation_of(meta).rrna_ends == true }
        def rrna_in = trna_bed
            .filter { meta, bed -> wants_rrna.call(meta) }
        // with --rrna_hmms, the profiles set the ends no tRNA fixes
        def rrna_tables = channel.empty()
        if (params.rrna_hmms) {
            NHMMER_RRNA(FINALIZE_MITOGENOME.out.mitogenome.filter { meta, fasta -> wants_rrna.call(meta) },
                file("${params.rrna_hmms}", checkIfExists: true))
            rrna_tables = NHMMER_RRNA.out.table
            ch_versions = ch_versions.mix(NHMMER_RRNA.out.versions)
        }
        def rrna_with_tables = params.rrna_hmms
            ? rrna_in.map { meta, bed -> [meta.id, meta, bed] }
                .join(rrna_tables.map { meta, tbl -> [meta.id, tbl] })
                .map { id, meta, bed, tbl -> [meta, bed, tbl] }
            : rrna_in.map { meta, bed -> [meta, bed, []] }
        RRNA_ENDS(rrna_with_tables)
        ch_versions = ch_versions.mix(RRNA_ENDS.out.versions)

        // Gene boundaries (CUR-07): on the last corrected BED, the rRNA-ends
        // BED when that runs, else the tRNAs as corrected so far.
        def wants_genes = { meta -> curation_of(meta).gene_ends == true }
        def rrna_bed = trna_bed
            .filter { meta, bed -> !wants_rrna.call(meta) }
            .mix(RRNA_ENDS.out.bed)
        MINIPROT_ALIGN(FINALIZE_MITOGENOME.out.mitogenome
            .filter { meta, fasta -> wants_genes.call(meta) }, baits)
        def genes_in = FINALIZE_MITOGENOME.out.mitogenome
            .filter { meta, fasta -> wants_genes.call(meta) }
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(rrna_bed.map { meta, bed -> [meta.id, bed] })
            .join(MINIPROT_ALIGN.out.gff.map { meta, gff -> [meta.id, gff] })
            .map { id, meta, fasta, bed, gff -> [meta, fasta, bed, gff] }
        GENE_ENDS(genes_in, baits)
        ch_versions = ch_versions
            .mix(MINIPROT_ALIGN.out.versions)
            .mix(GENE_ENDS.out.versions)

        // Final annotation (CUR-09): the last BED of the chain, for every
        // annotated sample.
        FINAL_ANNOTATION(rrna_bed
            .filter { meta, bed -> !wants_genes.call(meta) }
            .mix(GENE_ENDS.out.bed))
        ch_versions = ch_versions.mix(FINAL_ANNOTATION.out.versions)

        // The final annotation's BED, per sample (NUM-03): the rRNA-ends
        // BED when that runs, else the tRNA-rescue BED, else MITOS2's.
        ch_beds = MITOS2_ANNOTATE.out.annotation
            .map { meta, dir -> [meta.id, meta, dir.resolve('result.bed')] }
            .join(TRNA_RESCUE.out.bed.map { meta, bed -> [meta.id, bed] }, remainder: true)
            .join(RRNA_ENDS.out.bed.map { meta, bed -> [meta.id, bed] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { id, meta, mitos, rescued, rrna -> [meta, rrna ?: rescued ?: mitos] }
    }

    // Curation (M3), per platform entry: the homopolymer table (CUR-01) on
    // the polishing reads mapped to the final mitogenome.
    def curated = FINALIZE_MITOGENOME.out.mitogenome
        .filter { meta, fasta -> curation_of(meta).homopolymers == true }
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(POLISH.out.polish_reads.map { meta, reads -> [meta.id, reads] })
        .map { id, meta, fasta, reads -> [meta, fasta, reads] }
    MINIMAP2_CS(curated)
    def hp_in = MINIMAP2_CS.out.paf
        .map { meta, paf -> [meta.id, meta, paf] }
        .join(curated.map { meta, fasta, reads -> [meta.id, fasta] })
    def hp_annotated = annotate
        ? hp_in.join(ch_annotation.map { meta, dir -> [meta.id, dir] })
            .map { id, meta, paf, fasta, dir -> [meta, fasta, paf, dir] }
        : hp_in.map { id, meta, paf, fasta -> [meta, fasta, paf, []] }
    HOMOPOLYMER_TABLE(hp_annotated)
    ch_versions = ch_versions
        .mix(MINIMAP2_CS.out.versions)
        .mix(HOMOPOLYMER_TABLE.out.versions)

    // Frame check (CUR-05), per platform entry, with annotation: the
    // homopolymer table when built and, for a long+short sample, a second
    // table from its selected short polishing reads (their meta map carries
    // the short-read preset, POL-09).
    if (annotate) {
        def wants_frame = { meta -> curation_of(meta).frame == true }
        def sr_curated = FINALIZE_MITOGENOME.out.mitogenome
            .filter { meta, fasta -> wants_frame.call(meta) && meta.srp }
            .map { meta, fasta -> [meta.id, fasta] }
            .join(POLISH.out.sr_polish_reads.map { meta, reads -> [meta.id, meta, reads] })
            .map { id, fasta, meta, reads -> [meta + [hp_label: 'homopolymers_sr'], fasta, reads] }
        MINIMAP2_CS_SR(sr_curated)
        HOMOPOLYMER_TABLE_SR(MINIMAP2_CS_SR.out.paf
            .map { meta, paf -> [meta.id, meta, paf] }
            .join(sr_curated.map { meta, fasta, reads -> [meta.id, fasta] })
            .join(ch_annotation.map { meta, dir -> [meta.id, dir] })
            .map { id, meta, paf, fasta, dir -> [meta, fasta, paf, dir] })
        def frame_in = FINALIZE_MITOGENOME.out.mitogenome
            .filter { meta, fasta -> wants_frame.call(meta) }
            .map { meta, fasta -> [meta.id, meta, fasta] }
            .join(ch_annotation.map { meta, dir -> [meta.id, dir] })
            .join(HOMOPOLYMER_TABLE.out.table.map { meta, f -> [meta.id, f] }, remainder: true)
            .join(HOMOPOLYMER_TABLE_SR.out.table.map { meta, f -> [meta.id, f] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { id, meta, fasta, dir, long_table, short_table ->
                [meta, fasta, dir, long_table ?: [], short_table ?: []] }
        FRAME_CHECK(frame_in)

        // Homopolymer resolution (CUR-06): the frame check's proposals
        // scored on the same read tables.
        def wants_resolve = { meta -> curation_of(meta).resolve == true }
        def resolve_in = FRAME_CHECK.out.report
            .filter { meta, report -> wants_resolve.call(meta) }
            .map { meta, report -> [meta.id, meta, report] }
            .join(HOMOPOLYMER_TABLE.out.table.map { meta, f -> [meta.id, f] }, remainder: true)
            .join(HOMOPOLYMER_TABLE_SR.out.table.map { meta, f -> [meta.id, f] }, remainder: true)
            .filter { row -> row[1] != null }
            .map { id, meta, report, long_table, short_table ->
                [meta, report, long_table ?: [], short_table ?: []] }
        HOMOPOLYMER_RESOLVE(resolve_in)
        ch_versions = ch_versions
            .mix(MINIMAP2_CS_SR.out.versions)
            .mix(HOMOPOLYMER_TABLE_SR.out.versions)
            .mix(FRAME_CHECK.out.versions)
            .mix(HOMOPOLYMER_RESOLVE.out.versions)
    }

    // NUMT and COI modules (M4), per platform entry.
    NUMT(FINALIZE_MITOGENOME.out.mitogenome,
         QC.out.reads.map { meta, reads, sr_reads -> [meta, reads] },
         ch_beds)
    ch_versions = ch_versions.mix(NUMT.out.versions)

    // One summary row per sample (RPT-01); an input a sample does not have
    // is passed as [] (column left empty). Keyed by sample id.
    def summary_in = FINALIZE_MITOGENOME.out.mitogenome
        .map { meta, fasta -> [meta.id, meta, fasta] }
        .join(SELECT_MITO_CONTIG.out.report.map { meta, f -> [meta.id, f] })
        .join(POLISH.out.polish_table.map { meta, f -> [meta.id, f] }, remainder: true)
        .join(ch_annotation.map { meta, f -> [meta.id, f] }, remainder: true)
        .join(HOMOPOLYMER_TABLE.out.table.map { meta, f -> [meta.id, f] }, remainder: true)
        .join(ch_rescue.map { meta, f -> [meta.id, f] }, remainder: true)
        .join(POLISH.out.select_paf.map { meta, f -> [meta.id, f] }, remainder: true)
        .join(QC.out.filtered_stats.map { meta, f -> [meta.id, f] }, remainder: true)
        .filter { row -> row[1] != null }
        .map { id, meta, fasta, contigs, polish, dir, hp, rescue, paf, stats ->
            [meta, fasta, contigs, polish ?: [], dir ?: [], hp ?: [], rescue ?: [], paf ?: [], stats ?: []] }
    SAMPLE_SUMMARY(summary_in)
    // Every sample gets a row (RPT-03): one with neither a mitogenome nor a
    // partial result says why (failed_assembly: dropped at the gather,
    // ASM-14; failed: any other step).
    def summarised = SAMPLE_SUMMARY.out.summary
        .mix(PARTIAL_PIECES.out.summary)
        .map { meta, f -> [meta.id, f] }
    def unsummarised = samples
        .map { meta, reads, sr_reads -> [meta.id, meta] }
        .join(summarised, remainder: true)
        .filter { id, meta, f -> meta != null && f == null }
        .map { id, meta, f -> [id, meta] }
        .join(ASSEMBLE.out.dropped.map { meta -> [meta.id, true] }, remainder: true)
        .filter { row -> row[1] != null }
        .map { id, meta, dropped -> [meta, dropped ? 'failed_assembly' : 'failed'] }
    FAILED_SUMMARY(unsummarised)

    SAMPLE_SUMMARY.out.summary
        .mix(PARTIAL_PIECES.out.summary)
        .mix(FAILED_SUMMARY.out.summary)
        .map { meta, f -> f }
        .collectFile(name: 'summary.tsv', keepHeader: true, skip: 1, sort: { it.name },
                     storeDir: "${params.outdir}/pipeline_info")
    ch_versions = ch_versions.mix(SAMPLE_SUMMARY.out.versions).mix(FAILED_SUMMARY.out.versions)

    emit:
    mitogenome = FINALIZE_MITOGENOME.out.mitogenome
    versions   = ch_versions
}
