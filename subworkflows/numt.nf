// The NUMT and COI modules (M4; D37, D38), per sample, on the final
// mitogenome. Each module runs where the `numt` map of the sample's
// platform entry switches it on (NUM-01): read with numt_of(), since the
// map is kept out of meta (RPR-09). Reports only: nothing here changes the
// mitogenome.
//
//   landscape  read classes (NUM-02) and NUMT depth per gene (NUM-03)
//   sites      the congener genome's mito copy and NUMTs (NUM-04), flanks
//              (NUM-05), insertion sites (NUM-06, NUM-07), nuclear depth
//              (NUM-08)
//   coi        the marker region's reads (COI-02 .. COI-06)
//
// The read classes (one mapping with the cs tag) serve all three.

include { DOUBLE_SEQUENCE as DOUBLE_MITO   } from '../modules/double_sequence'
include { MINIMAP2_CS as MINIMAP2_NUMT     } from '../modules/minimap2_cs'
include { NUMT_CLASSES                     } from '../modules/numt_classes'
include { NUMT_LANDSCAPE                   } from '../modules/numt_landscape'
include { MINIMAP2_ALIGN as MINIMAP2_MITOCOPY } from '../modules/minimap2_align'
include { BLAST_MAKEDB                     } from '../modules/blast_makedb'
include { BLASTN_DB                        } from '../modules/blastn_db'
include { MITO_COPY_MASK                   } from '../modules/mito_copy_mask'
include { NUMT_FLANKS                      } from '../modules/numt_flanks'
include { BLASTN_SUBJECT                   } from '../modules/blastn_subject'
include { MINIMAP2_ALIGN as MINIMAP2_FLANKS } from '../modules/minimap2_align'
include { NUMT_SITES                       } from '../modules/numt_sites'
include { MINIMAP2_ALIGN as MINIMAP2_NUCLEAR } from '../modules/minimap2_align'
include { NUCLEAR_DEPTH                    } from '../modules/nuclear_depth'
include { COI_REGION                       } from '../modules/coi_region'
include { COI_EXTRACT                      } from '../modules/coi_extract'
include { VSEARCH_GLOBAL                   } from '../modules/vsearch_global'
include { COI_ASSIGN                       } from '../modules/coi_assign'
include { VSEARCH_CLUSTER                  } from '../modules/vsearch_cluster'
include { COI_TABLE                        } from '../modules/coi_table'
include { numt_of                          } from '../modules/local/functions'

// [id, meta, ...rest] from [meta, ...rest], for joins by sample id.
def keyed(ch) {
    ch.map { row -> [row[0].id] + row }
}

// [id, ...rest without meta], to join onto a keyed channel.
def values(ch) {
    ch.map { row -> [row[0].id] + row.drop(1) }
}

workflow NUMT {
    take:
    mitogenome  // [meta, fasta]: the final mitogenomes
    reads       // [meta, reads]: the filtered long reads (QC)
    beds        // [meta, bed]: the final annotation's BED (empty without)

    main:
    def wants = { meta -> numt_of(meta).findAll { k, v -> v == true } as boolean }
    def mito = mitogenome.filter { meta, fasta -> wants.call(meta) }

    // NUM-02: the reads on the doubled mitogenome, with the cs tag.
    DOUBLE_MITO(mito)
    MINIMAP2_NUMT(keyed(DOUBLE_MITO.out.doubled)
        .join(values(reads))
        .map { id, meta, doubled, files -> [meta, doubled, files] })
    def paf = MINIMAP2_NUMT.out.paf
    NUMT_CLASSES(keyed(mito).join(values(paf))
        .map { id, meta, fasta, p -> [meta, fasta, p] })
    def classes = NUMT_CLASSES.out.classes

    // NUM-03
    def landscape_in = keyed(mito.filter { meta, fasta -> numt_of(meta).landscape == true })
        .join(values(paf))
        .join(values(classes))
        .join(values(beds), remainder: true)
        .filter { row -> row[1] != null }
        .map { id, meta, fasta, p, c, bed -> [meta, fasta, p, c, bed ?: []] }
    NUMT_LANDSCAPE(landscape_in)

    // NUM-04 .. NUM-08, on --nuclear_reference (startup checked that it is
    // given when a sample needs it). One BLAST database per run, built only
    // when a sample asks for sites.
    def sites_mito = mito.filter { meta, fasta -> numt_of(meta).sites == true }
    def reference = sites_mito.first().map { meta, fasta -> file("${params.nuclear_reference}", checkIfExists: true) }
    BLAST_MAKEDB(reference)
    MINIMAP2_MITOCOPY(sites_mito.combine(reference)
        .map { meta, fasta, ref -> [meta, ref, fasta] }, 'mitocopy')
    BLASTN_DB(sites_mito, BLAST_MAKEDB.out.db)
    MITO_COPY_MASK(keyed(sites_mito)
        .join(values(MINIMAP2_MITOCOPY.out.paf))
        .join(values(BLASTN_DB.out.hits))
        .map { id, meta, fasta, p, hits -> [meta, fasta, p, hits] })
    NUMT_FLANKS(keyed(sites_mito)
        .join(values(paf))
        .join(values(reads))
        .map { id, meta, fasta, p, files -> [meta, fasta, p, files] })
    BLASTN_SUBJECT(keyed(NUMT_FLANKS.out.fasta)
        .join(values(sites_mito))
        .map { id, meta, flanks, fasta -> [meta, flanks, fasta] })
    MINIMAP2_FLANKS(NUMT_FLANKS.out.fasta.combine(reference)
        .map { meta, flanks, ref -> [meta, ref, flanks] }, 'flanks')
    NUMT_SITES(keyed(sites_mito)
        .join(values(NUMT_FLANKS.out.table))
        .join(values(MINIMAP2_FLANKS.out.paf))
        .join(values(MITO_COPY_MASK.out.mask))
        .join(values(BLASTN_SUBJECT.out.hits))
        .join(values(MITO_COPY_MASK.out.numts))
        .map { id, meta, fasta, flanks, p, mask, mitolike, numts ->
            [meta, fasta, flanks, p, mask, mitolike, numts] })
    MINIMAP2_NUCLEAR(keyed(sites_mito)
        .join(values(reads))
        .combine(reference)
        .map { id, meta, fasta, files, ref -> [meta, ref, files] }, 'nuclear')
    NUCLEAR_DEPTH(keyed(MINIMAP2_NUCLEAR.out.paf)
        .join(values(classes))
        .join(values(MITO_COPY_MASK.out.mask))
        .map { id, meta, p, c, mask -> [meta, p, c, mask] },
        reference)

    // COI-02 .. COI-06. A primer not found leaves an empty amplicon FASTA:
    // the module stops there for that sample.
    def primers = file("${params.coi_primers}", checkIfExists: true)
    def coi_refs = params.coi_references ? file("${params.coi_references}", checkIfExists: true) : []
    COI_REGION(mito.filter { meta, fasta -> numt_of(meta).coi == true }, primers)
    def region = COI_REGION.out.region.filter { meta, tsv, amplicon -> amplicon.size() > 0 }
    COI_EXTRACT(keyed(mito)
        .join(values(region))
        .join(values(paf))
        .join(values(reads))
        .map { id, meta, fasta, tsv, amplicon, p, files -> [meta, fasta, tsv, p, files] },
        primers)
    VSEARCH_GLOBAL(keyed(COI_EXTRACT.out.fasta)
        .join(values(region))
        .map { id, meta, amplicons, tsv, amplicon -> [meta, amplicons, amplicon] },
        coi_refs)
    COI_ASSIGN(keyed(VSEARCH_GLOBAL.out.hits)
        .join(values(COI_EXTRACT.out.fasta))
        .map { id, meta, hits, amplicons -> [meta, hits, amplicons] })
    VSEARCH_CLUSTER(COI_ASSIGN.out.unassigned)
    COI_TABLE(keyed(mito)
        .join(values(region))
        .join(values(paf))
        .join(values(classes))
        .join(values(COI_ASSIGN.out.assignments))
        .join(values(VSEARCH_CLUSTER.out.clusters))
        .join(values(COI_EXTRACT.out.table))
        .join(values(NUCLEAR_DEPTH.out.depth), remainder: true)
        .filter { row -> row[1] != null && row[2] != null }
        .map { id, meta, fasta, tsv, amplicon, p, c, assignments, clusters, extract, depth ->
            [meta, fasta, tsv, p, c, assignments, clusters, extract, depth ?: []] })

    def ch_versions = DOUBLE_MITO.out.versions
        .mix(MINIMAP2_NUMT.out.versions)
        .mix(NUMT_CLASSES.out.versions)
        .mix(NUMT_LANDSCAPE.out.versions)
        .mix(BLAST_MAKEDB.out.versions)
        .mix(MINIMAP2_MITOCOPY.out.versions)
        .mix(BLASTN_DB.out.versions)
        .mix(MITO_COPY_MASK.out.versions)
        .mix(NUMT_FLANKS.out.versions)
        .mix(BLASTN_SUBJECT.out.versions)
        .mix(MINIMAP2_FLANKS.out.versions)
        .mix(NUMT_SITES.out.versions)
        .mix(MINIMAP2_NUCLEAR.out.versions)
        .mix(NUCLEAR_DEPTH.out.versions)
        .mix(COI_REGION.out.versions)
        .mix(COI_EXTRACT.out.versions)
        .mix(VSEARCH_GLOBAL.out.versions)
        .mix(COI_ASSIGN.out.versions)
        .mix(VSEARCH_CLUSTER.out.versions)
        .mix(COI_TABLE.out.versions)

    emit:
    versions = ch_versions
}
