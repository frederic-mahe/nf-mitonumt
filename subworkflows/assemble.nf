// Reads -> one draft per sample.
//
// Each assembler named in the sample's `assemblers` list runs on each read
// set (PLT-03). With consensus 'autocycler' the read sets are Autocycler
// subsamples and the assemblies are combined by Autocycler; with 'first'
// the whole read set is assembled and the first listed assembler's output
// is the draft (a stand-in until short-read contig selection is specified,
// DECISIONS.md D10).

include { AUTOCYCLER_SUBSAMPLE  } from '../modules/autocycler_subsample'
include { AUTOCYCLER_CONSENSUS  } from '../modules/autocycler_consensus'
include { POOL_ASSEMBLIES       } from '../modules/pool_assemblies'
include { CANU_ASSEMBLE         } from '../modules/canu_assemble'
include { FLYE_ASSEMBLE         } from '../modules/flye_assemble'
include { GETORGANELLE_ASSEMBLE } from '../modules/getorganelle_assemble'
include { HIFIASM_ASSEMBLE      } from '../modules/hifiasm_assemble'
include { MEGAHIT_ASSEMBLE      } from '../modules/megahit_assemble'
include { METAMDBG_ASSEMBLE     } from '../modules/metamdbg_assemble'
include { MYLOASM_ASSEMBLE      } from '../modules/myloasm_assemble'
include { RAVEN_ASSEMBLE        } from '../modules/raven_assemble'

// The assembler whose recruited reads `name` assembles (platform key
// reads_from, RCR-07), when that source is among the sample's assemblers;
// null otherwise (all the reads).
def reads_source(meta, name) {
    meta.reads_from instanceof Map && meta.reads_from[name] in meta.assemblers ? meta.reads_from[name] : null
}

workflow ASSEMBLE {
    take:
    samples   // [meta, reads]

    main:
    AUTOCYCLER_SUBSAMPLE(samples.filter { meta, reads -> meta.consensus == 'autocycler' })

    // One read set per subsample; n_assemblies tells the gather below how
    // many assemblies to wait for, so a sample moves on as soon as its own
    // assemblies are done.
    def subsets = AUTOCYCLER_SUBSAMPLE.out.subsets.flatMap { meta, files ->
        def list = [files].flatten()
        list.collect { f ->
            [meta + [subset: f.baseName, n_assemblies: list.size() * meta.assemblers.size()], f]
        }
    }
    def whole = samples
        .filter { meta, reads -> meta.consensus != 'autocycler' }
        .map { meta, reads -> [meta + [subset: 'all', n_assemblies: meta.assemblers.size()], reads] }
    def readsets = subsets.mix(whole)

    CANU_ASSEMBLE(readsets.filter { meta, reads -> 'canu' in meta.assemblers })
    FLYE_ASSEMBLE(readsets.filter { meta, reads -> 'flye' in meta.assemblers })
    // --getorganelle_db: staged when given, else GetOrganelle's own
    // default location (PRM-07).
    def getorganelle_db = params.getorganelle_db
        ? channel.value(file("${params.getorganelle_db}", checkIfExists: true))
        : channel.value([])
    GETORGANELLE_ASSEMBLE(readsets.filter { meta, reads -> 'getorganelle' in meta.assemblers },
        getorganelle_db)
    HIFIASM_ASSEMBLE(readsets.filter { meta, reads -> 'hifiasm' in meta.assemblers })
    // An assembler with a reads_from source among the sample's assemblers
    // assembles that source's recruited reads; otherwise all the reads
    // (RCR-07, D14).
    MEGAHIT_ASSEMBLE(readsets
        .filter { meta, reads -> 'megahit' in meta.assemblers && !reads_source(meta, 'megahit') }
        .mix(GETORGANELLE_ASSEMBLE.out.recruited
            .filter { meta, reads -> 'megahit' in meta.assemblers && reads_source(meta, 'megahit') == 'getorganelle' }))
    METAMDBG_ASSEMBLE(readsets.filter { meta, reads -> 'metamdbg' in meta.assemblers })
    MYLOASM_ASSEMBLE(readsets.filter { meta, reads -> 'myloasm' in meta.assemblers })
    RAVEN_ASSEMBLE(readsets.filter { meta, reads -> 'raven' in meta.assemblers })

    def assemblies = CANU_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'canu', f] }
        .mix(FLYE_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'flye', f] })
        .mix(GETORGANELLE_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'getorganelle', f] })
        .mix(HIFIASM_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'hifiasm', f] })
        .mix(MEGAHIT_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'megahit', f] })
        .mix(METAMDBG_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'metamdbg', f] })
        .mix(MYLOASM_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'myloasm', f] })
        .mix(RAVEN_ASSEMBLE.out.assembly.map { meta, f -> [meta, 'raven', f] })

    // Gather per sample, back on the sample's own meta map (ASM-14). Each
    // read set adds a marker (name ''), so a sample whose assembly tasks
    // failed still comes out, with what arrived, once every task has
    // finished (remainder: true); an assembler missing any read set's
    // assembly is left out whole. Sorted by file name so the consensus
    // input does not depend on which task finished first (RPR-05).
    def checked = readsets.map { meta, reads -> [meta, '', []] }
        .mix(assemblies)
        .map { meta, name, f ->
            def key = meta.findAll { k, v -> !(k in ['subset', 'n_assemblies']) }
            def n_sets = meta.n_assemblies.intdiv(meta.assemblers.size())
            [groupKey(key, meta.n_assemblies + n_sets), name, f]
        }
        .groupTuple(remainder: true)
        .map { key, names, files ->
            def meta = key.getGroupTarget()
            def n_sets = names.count('')
            def pairs = [names, files].transpose().findAll { it[0] != '' }.sort { it[1].name }
            def received = meta.assemblers.collectEntries { a -> [a, pairs.count { it[0] == a }] }
            def failed = meta.assemblers.findAll { a -> received[a] < n_sets }
            failed.each { a ->
                log.warn "${meta.id}: ${a} failed on ${n_sets - received[a]} of ${n_sets} read sets, left out (ASM-14)"
            }
            def table = "assembler\tread_sets\tassemblies\tstatus\n" + meta.assemblers.collect { a ->
                "${a}\t${n_sets}\t${received[a]}\t${a in failed ? 'failed' : 'used'}\n" }.join('')
            def dir = file("${params.outdir}/${meta.id}/assembly")
            dir.mkdirs()
            file("${dir}/${meta.id}.assemblers.tsv").text = table
            def kept = pairs.findAll { !(it[0] in failed) }
            def needed = meta.consensus == 'autocycler' ? 2 : 1
            def left = meta.assemblers.size() - failed.size()
            if (left < needed)
                log.error "ERROR: ${meta.id}: ${left} assembler(s) left (at least ${needed} needed); failed: ${failed.sort().join(', ')} (ASM-14)"
            [meta, kept.collect { it[0] }, kept.collect { it[1] }, left >= needed]
        }
    def gathered = checked
        .filter { meta, names, files, ok -> ok }
        .map { meta, names, files, ok -> [meta, names, files] }

    // An assembler that finds nothing leaves an empty FASTA, which stops
    // Autocycler: drop it, with a warning (ASM-04); the consensus step
    // fails the sample when fewer than 2 assemblies are left.
    AUTOCYCLER_CONSENSUS(gathered
        .filter { meta, names, files -> meta.consensus == 'autocycler' }
        .map { meta, names, files ->
            def empty = files.findAll { f -> f.size() == 0 || !f.text.contains('>') }
            if (empty)
                log.warn "${meta.id}: empty assembly dropped before the consensus: ${empty*.name.join(', ')} (ASM-04)"
            [meta, files - empty]
        })

    // 'select' (ASM-06): all whole-set assemblies pooled; the mito-contig
    // selection downstream picks among their contigs.
    POOL_ASSEMBLIES(gathered.filter { meta, names, files -> meta.consensus == 'select' })

    // 'first': the first listed assembler left (ASM-14)
    def first = gathered
        .filter { meta, names, files -> meta.consensus == 'first' }
        .map { meta, names, files -> [meta, files[names.indexOf(meta.assemblers.find { it in names })]] }

    def ch_versions = AUTOCYCLER_SUBSAMPLE.out.versions
        .mix(AUTOCYCLER_CONSENSUS.out.versions)
        .mix(POOL_ASSEMBLIES.out.versions)
        .mix(CANU_ASSEMBLE.out.versions)
        .mix(FLYE_ASSEMBLE.out.versions)
        .mix(GETORGANELLE_ASSEMBLE.out.versions)
        .mix(HIFIASM_ASSEMBLE.out.versions)
        .mix(MEGAHIT_ASSEMBLE.out.versions)
        .mix(METAMDBG_ASSEMBLE.out.versions)
        .mix(MYLOASM_ASSEMBLE.out.versions)
        .mix(RAVEN_ASSEMBLE.out.versions)

    emit:
    draft    = AUTOCYCLER_CONSENSUS.out.draft.mix(first).mix(POOL_ASSEMBLIES.out.draft)
    // samples dropped at the gather, too few assemblers left (ASM-14)
    dropped  = checked.filter { meta, names, files, ok -> !ok }.map { meta, names, files, ok -> meta }
    versions = ch_versions
}
