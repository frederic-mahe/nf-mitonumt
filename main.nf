#!/usr/bin/env nextflow

include { MITONUMT               } from './workflows/mitonumt'
include { COLLECT_VERSIONS       } from './modules/collect_versions'
include { coerce_bool            } from './modules/local/functions'
include { valid_bool             } from './modules/local/functions'
include { valid_memory           } from './modules/local/functions'
include { known_params           } from './modules/local/functions'
include { nearest_param          } from './modules/local/functions'
include { platform_keys          } from './modules/local/functions'
include { implemented_assemblers } from './modules/local/functions'
include { implemented_polishers  } from './modules/local/functions'
include { implemented_consensus  } from './modules/local/functions'
include { mapping_presets        } from './modules/local/functions'
include { split_list             } from './modules/local/functions'
include { valid_identity         } from './modules/local/functions'
include { resolve_platforms      } from './modules/local/functions'
include { parse_samplesheet      } from './modules/local/functions'
include { suitable_errors        } from './modules/local/functions'
include { unsuitable_overrides   } from './modules/local/functions'
include { preprocess_errors      } from './modules/local/functions'
include { reads_from_errors      } from './modules/local/functions'
include { no_value               } from './modules/local/functions'
include { curation_errors        } from './modules/local/functions'
include { numt_errors            } from './modules/local/functions'
include { clip_check_errors      } from './modules/local/functions'


// Hand-written help (WF-01). Kept in sync with the params block in
// nextflow.config and with the validation below; tests/config/help.bats
// checks that every user-facing parameter is mentioned.
def helpMessage() {
    """
    ${workflow.manifest.name} ${workflow.manifest.version}
    ${workflow.manifest.description}

    Usage:

      nextflow run main.nf -profile <engine> --input samplesheet.csv \\
          --outdir results --mitos_refdata /path/to/refseq89m

    A parameter this pipeline does not declare is rejected at startup, with
    the nearest declared name suggested.

    Required:
      --input              Samplesheet, CSV or TSV, with the columns
                           sample, biosample, platform, reads_1 and,
                           optionally, reads_2, genetic_code. platform is
                           ont, pacbio_clr, pacbio_hifi or illumina. Two
                           rows of one sample (one long-read, one
                           short-read, same biosample) add short-read
                           polishing. Relative paths resolve against the
                           samplesheet's directory.
      --outdir             Output directory.
      --mitos_refdata      MITOS2 reference data directory (e.g. refseq89m),
                           unless --skip_annotation is set.

    Samplesheet:
      --genetic_code       Translation table for rows with no genetic_code
                           (default: ${params.genetic_code}, invertebrate mitochondrial).
      --force_combine      Combine a long-read and a short-read row of one
                           sample even when their biosample differs
                           (default: ${params.force_combine}).

    Reproducibility:
      --seed               Seed given to every tool that takes one
                           (default: ${params.seed}).
      --flye_deterministic Run Flye with --deterministic
                           (default: ${params.flye_deterministic}).

    Read QC (platforms whose reads are filtered: ONT):
      --min_read_quality   chopper minimum mean read quality
                           (default: ${params.min_read_quality}).
      --min_read_length    chopper minimum read length
                           (default: ${params.min_read_length}).

    Recruitment and rotation:
      --bait_proteins      Bait proteins (FASTA) for DIAMOND: recruit the
                           candidate mito reads, find cox1 for rotation
                           (default: the shipped Hymenoptera set).
      --bait_nucleotides   Optional nucleotide baits (FASTA of related
                           mitogenomes), mapped with minimap2.
      --bait_nucleotides_min_aligned_fraction, --bait_nucleotides_min_identity
                           A nucleotide-bait hit recruits its read when the
                           read aligns over this fraction of its length at
                           this identity (defaults: ${params.bait_nucleotides_min_aligned_fraction}, ${params.bait_nucleotides_min_identity}).

    Short reads (Illumina):
      --getorganelle_db    GetOrganelle database directory (SeedDatabase,
                           LabelDatabase), built with the pipeline's
                           GetOrganelle environment (default: GetOrganelle's
                           own location).
      --getorganelle_coverage
                           Mito coverage GetOrganelle aims at: it reads only
                           as many reads as needed (default: ${params.getorganelle_coverage}).

    Read-clipping check (on per platform, conf/platforms.config `clip_check`):
      --clip_reads         Reads per file mapped back to the draft's contigs
                           (seeded subsample; default: ${params.clip_reads});
                           the contig report gains the clipped fraction of
                           each contig's worst window.

    Curation (on per platform, conf/platforms.config `curation`):
      --homopolymer_min_run
                           Shortest homopolymer in the homopolymer table
                           (default: ${params.homopolymer_min_run}).
      --resolve_margin     Homopolymer resolution: per-read log10 likelihood
                           margin a frame-restoring length needs over every
                           other length (default: ${params.resolve_margin}).
      --rrna_hmms          rRNA profile HMMs (nhmmer) for the rRNA ends, e.g.
                           assets/rrna/formicidae_rrna.hmm for ants
                           (default: none, MITOS2's ends are kept).

    NUMT and COI modules (on per platform, conf/platforms.config `numt`):
      --nuclear_reference  Congener genome (FASTA) for the NUMT insertion
                           sites and the nuclear depth (numt.sites;
                           default: none).
      --coi_primers        Primer pair setting the marker region, forward
                           then reverse, IUPAC (default: Leray's
                           mlCOIintF / jgHCO2198, assets/coi/).
      --coi_references     Reference sequences for the marker reads, e.g.
                           metabarcoding OTUs (default: none; the reads
                           are clustered).
      --coi_mito_identity  A read is the sample's mito haplotype at this
                           identity to its own amplicon
                           (default: ${params.coi_mito_identity}).
      --coi_min_identity   ... else a reference's at this identity
                           (default: ${params.coi_min_identity}).
      --coi_cluster_identity
                           Clustering identity of the other reads
                           (default: ${params.coi_cluster_identity}).

    Mitogenome contig (among the draft's contigs):
      --mito_min_length    Minimum length (default: ${params.mito_min_length}).
      --mito_max_length    Maximum length (default: ${params.mito_max_length}).
      --mito_min_pcgs      Minimum number of distinct protein-coding genes
                           found on it (default: ${params.mito_min_pcgs}).

    Rotation (cox1 at position 1):
      --rotation_max_shift With annotation, move the start onto MITOS2's
                           cox1 start when it is at most this many bp away
                           (default: ${params.rotation_max_shift}).

    Polishing:
      --polish_min_aligned_fraction
                           A read polishes when it aligns over at least this
                           fraction of its length, at or above the
                           platform's identity cut-off
                           (default: ${params.polish_min_aligned_fraction}).

    Annotation:
      --skip_annotation    Do not run MITOS2 and tRNAscan-SE
                           (default: ${params.skip_annotation}).

    Per-platform settings (conf/platforms.config). Each override applies to
    every sample of the run, and must suit every platform in the samplesheet
    (the `suitable` lists of conf/platforms.config):
      --mapping_preset     minimap2 preset for reads -> draft
                           (${mapping_presets().join(', ')}).
      --polish_min_identity
                           Identity cut-off below which reads are kept out
                           of polishing (0 < x <= 1).
      --assemblers         Comma-separated assemblers
                           (${implemented_assemblers().join(', ')}).
      --polisher           ${implemented_polishers().join(', ')}.

    Output and resources:
      --publish_mode       copy, link, symlink or rellink (default: ${params.publish_mode}).
      --max_cpus           Ceiling on any task's cpus (default: ${params.max_cpus}).
      --max_memory         Ceiling on any task's memory (default: ${params.max_memory}).
      --max_time           Ceiling on any task's walltime (default: ${params.max_time}).
      --help               Show this message and exit.

    Profiles (-profile):
      standard             Local executor (default).
      demo                 Synthetic ONT reads from the Ooceraea biroi
                           mitogenome (assets/demo/), into demo_results/.
      docker, podman,      Run each step in its pinned prebuilt image.
      apptainer, singularity
      conda                Build each step's pinned conda environment.
      slurm                SLURM executor (--slurm_queue, --slurm_account).
      abims, genotoul,     Institutional clusters; each implies slurm.
      ifb_core, meso, saga
    """.stripIndent()
}


// Effective parameters as JSON, for pipeline_info/params.json (PRV-02).
// An explicit record rather than a dump of `params`: booleans coerced,
// per-platform values after the overrides, and a stable shape across
// releases.
def paramsJson(Map platforms) {
    def record = [
        pipeline: "${workflow.manifest.name} ${workflow.manifest.version}",
        nextflow: "${workflow.nextflow.version}",
        revision: "${workflow.revision ?: 'n/a'}",
        commitId: "${workflow.commitId ?: 'n/a'}",
        profile : "${workflow.profile}",
        params  : [
            input              : "${params.input}",
            outdir             : "${params.outdir}",
            publish_mode       : "${params.publish_mode}",
            genetic_code       : "${params.genetic_code}" as int,
            force_combine      : coerce_bool(params.force_combine),
            seed               : "${params.seed}".toBigInteger(),
            flye_deterministic : coerce_bool(params.flye_deterministic),
            mitos_refdata      : params.mitos_refdata ? "${params.mitos_refdata}" : null,
            skip_annotation    : coerce_bool(params.skip_annotation),
            mapping_preset     : params.mapping_preset != null ? "${params.mapping_preset}" : null,
            polish_min_identity: params.polish_min_identity != null ? "${params.polish_min_identity}".toBigDecimal() : null,
            assemblers         : params.assemblers != null ? split_list(params.assemblers) : null,
            polisher           : params.polisher != null ? "${params.polisher}" : null,
            max_cpus           : "${params.max_cpus}" as int,
            max_memory         : "${params.max_memory}",
            max_time           : "${params.max_time}",
        ],
        platforms: platforms,
    ]
    groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(record)) + '\n'
}


// One-screen record of what this run does (RPR-07), for the run log.
def runSummary(List samples, Map platforms) {
    def rows = [
        'input'          : "${params.input}",
        'samples'        : samples.collect { s ->
                               "${s.sample} (${s.platform}" + (s.sr_reads_1 ? ' + short-read polishing' : '') + ')'
                           }.join(', '),
        'outdir'         : "${params.outdir}",
        'seed'           : "${params.seed}",
        'flye'           : coerce_bool(params.flye_deterministic) ? '--deterministic' : 'non-deterministic mode',
        'annotation'     : coerce_bool(params.skip_annotation) ? 'skipped' : "MITOS2, refdata ${params.mitos_refdata}",
        'publish_mode'   : "${params.publish_mode}",
        'resource ceiling': "${params.max_cpus} cpus / ${params.max_memory} / ${params.max_time}",
    ]
    samples.collect { s -> s.platform }.unique().each { name ->
        def p = platforms[name]
        rows["platform ${name}"] = "preset ${p.mapping_preset}, min identity ${p.polish_min_identity}, " +
                                   "assemblers ${p.assemblers.join(',')} -> ${p.consensus}, polisher ${p.polisher}"
    }
    def width = rows.keySet()*.length().max()
    def body = rows.collect { key, value -> "  ${key.padRight(width)} : ${value}" }.join('\n')
    "${workflow.manifest.name} ${workflow.manifest.version}\n${body}\n"
}


// Startup validation (WF-03): every problem goes into one list, reported
// once, before any channel or process exists.
def validateParams() {
    def errors = []

    // Undeclared names first: if a name is wrong, the complaints after it
    // may be about values the user did not mean to set (PRM-01).
    params.keySet().sort().each { name ->
        if (!("${name}".toString() in known_params())) {
            def suggestion = nearest_param("${name}", known_params())
            errors << "  - unknown parameter '${name}'." +
                      (suggestion ? " Did you mean '${suggestion}'?" : '') +
                      " Run with --help for the full list."
        }
    }

    // Booleans (PRM-04).
    ['force_combine', 'flye_deterministic', 'skip_annotation', 'help'].each { name ->
        if (!valid_bool(params[name]))
            errors << "  - '${name}' must be true or false (got: '${params[name]}')."
    }

    if (no_value(params.input))
        errors << "  - 'input' is required (the samplesheet)."
    if (no_value(params.outdir))
        errors << "  - 'outdir' is required (the output directory)."

    // PRM-05: a path, no download.
    if (valid_bool(params.skip_annotation) && !coerce_bool(params.skip_annotation)) {
        if (no_value(params.mitos_refdata))
            errors << "  - 'mitos_refdata' is required unless 'skip_annotation' is set (the MITOS2 reference data directory, e.g. refseq89m)."
        else if (!file("${params.mitos_refdata}").exists())
            errors << "  - 'mitos_refdata' (${params.mitos_refdata}) does not exist."
    }

    // RCR-08
    ['bait_nucleotides_min_aligned_fraction', 'bait_nucleotides_min_identity'].each { name ->
        if (!valid_identity(params[name]))
            errors << "  - '${name}' must be a number in (0, 1] (got: '${params[name]}')."
    }

    // CUR-01
    if (!("${params.homopolymer_min_run}" ==~ /\d+/) || "${params.homopolymer_min_run}".toInteger() < 2)
        errors << "  - 'homopolymer_min_run' must be an integer of 2 or more (got: '${params.homopolymer_min_run}')."

    // ASM-09 (GetOrganelle requires more than 10)
    if (!("${params.getorganelle_coverage}" ==~ /\d+/) || "${params.getorganelle_coverage}".toInteger() <= 10)
        errors << "  - 'getorganelle_coverage' must be an integer above 10 (got: '${params.getorganelle_coverage}')."

    // CUR-06
    if (!valid_identity(params.resolve_margin))
        errors << "  - 'resolve_margin' must be a number in (0, 1] (got: '${params.resolve_margin}')."

    // ASM-10
    if (!("${params.clip_reads}" ==~ /\d+/) || "${params.clip_reads}".toBigInteger() < 1)
        errors << "  - 'clip_reads' must be a positive integer (got: '${params.clip_reads}')."

    // CUR-03 / CUR-04: optional rRNA profiles
    if (params.rrna_hmms != null && no_value(params.rrna_hmms))
        errors << "  - 'rrna_hmms' needs a file (nhmmer profiles, e.g. assets/rrna/formicidae_rrna.hmm)."
    else if (params.rrna_hmms && !file("${params.rrna_hmms}").exists())
        errors << "  - 'rrna_hmms' (${params.rrna_hmms}) does not exist."

    // NUM-01: the congener genome (needed by numt.sites, checked against
    // the samplesheet's platforms in the workflow block).
    if (params.nuclear_reference != null && no_value(params.nuclear_reference))
        errors << "  - 'nuclear_reference' needs a file (the congener genome, FASTA)."
    else if (params.nuclear_reference && !file("${params.nuclear_reference}").exists())
        errors << "  - 'nuclear_reference' (${params.nuclear_reference}) does not exist."

    // COI-01
    if (!params.coi_primers || no_value(params.coi_primers))
        errors << "  - 'coi_primers' must be a file path (two primers, FASTA)."
    else if (!file("${params.coi_primers}").exists())
        errors << "  - 'coi_primers' (${params.coi_primers}) does not exist."
    else {
        def n = file("${params.coi_primers}").readLines().count { it.startsWith('>') }
        if (n != 2)
            errors << "  - 'coi_primers' (${params.coi_primers}) must hold two primers, forward then reverse (got ${n})."
    }
    if (params.coi_references != null && no_value(params.coi_references))
        errors << "  - 'coi_references' needs a file (reference sequences, FASTA)."
    else if (params.coi_references && !file("${params.coi_references}").exists())
        errors << "  - 'coi_references' (${params.coi_references}) does not exist."
    ['coi_mito_identity', 'coi_min_identity', 'coi_cluster_identity'].each { name ->
        if (!valid_identity(params[name]))
            errors << "  - '${name}' must be a number in (0, 1] (got: '${params[name]}')."
    }

    // PRM-07: optional; GetOrganelle's own default location otherwise.
    if (params.getorganelle_db != null && no_value(params.getorganelle_db))
        errors << "  - 'getorganelle_db' needs a directory (GetOrganelle's database: SeedDatabase, LabelDatabase)."
    else if (params.getorganelle_db && !file("${params.getorganelle_db}").exists())
        errors << "  - 'getorganelle_db' (${params.getorganelle_db}) does not exist."

    // QC-03, POL-06, RCR-05.
    if (!("${params.min_read_quality}" ==~ /\d+(\.\d+)?/))
        errors << "  - 'min_read_quality' must be a non-negative number (got: '${params.min_read_quality}')."
    if (!("${params.min_read_length}" ==~ /[1-9]\d*/))
        errors << "  - 'min_read_length' must be a positive integer (got: '${params.min_read_length}')."
    if (!valid_identity(params.polish_min_aligned_fraction))
        errors << "  - 'polish_min_aligned_fraction' must be a number in (0, 1] (got: '${params.polish_min_aligned_fraction}')."
    // ASM-03
    ['mito_min_length', 'mito_max_length'].each { name ->
        if (!("${params[name]}" ==~ /[1-9]\d*/))
            errors << "  - '${name}' must be a positive integer (got: '${params[name]}')."
    }
    if ("${params.mito_min_length}" ==~ /\d+/ && "${params.mito_max_length}" ==~ /\d+/
            && ("${params.mito_min_length}" as long) > ("${params.mito_max_length}" as long))
        errors << "  - 'mito_min_length' (${params.mito_min_length}) is above 'mito_max_length' (${params.mito_max_length})."
    if (!("${params.mito_min_pcgs}" ==~ /\d+/) || ("${params.mito_min_pcgs}" as int) > 13)
        errors << "  - 'mito_min_pcgs' must be an integer from 0 to 13 (got: '${params.mito_min_pcgs}')."
    // FIN-04
    if (!("${params.rotation_max_shift}" ==~ /\d+/))
        errors << "  - 'rotation_max_shift' must be an integer of 0 or more (got: '${params.rotation_max_shift}')."
    ['bait_proteins', 'bait_nucleotides'].each { name ->
        if ((params[name] != null && no_value(params[name])) || (name == 'bait_proteins' && !params[name]))
            errors << "  - '${name}' must be a file path."
        else if (params[name] && !file("${params[name]}").exists())
            errors << "  - '${name}' (${params[name]}) does not exist."
    }

    // RPR-01. A CLI value arrives as a String, a config value as an Integer:
    // match the string form of both.
    if (!("${params.seed}" ==~ /\d+/))
        errors << "  - 'seed' must be a non-negative integer (got: '${params.seed}')."
    // SS-07: an integer here; whether it is an NCBI table is the parser's call.
    if (!("${params.genetic_code}" ==~ /\d+/))
        errors << "  - 'genetic_code' must be an NCBI translation table number (got: '${params.genetic_code}')."

    // OUT-03
    def modes = ['copy', 'link', 'symlink', 'rellink']
    if (!("${params.publish_mode}".toString() in modes))
        errors << "  - 'publish_mode' must be one of ${modes.join(', ')} (got: '${params.publish_mode}')."

    // Per-platform table and its overrides (PLT-01, PLT-02, PLT-04).
    if (!(params.platforms instanceof Map)) {
        errors << "  - 'platforms' is the per-platform table of conf/platforms.config, not a command-line option."
    }
    else {
        params.platforms.each { name, entry ->
            def missing = platform_keys().findAll { key -> !(entry instanceof Map) || !entry.containsKey(key) }
            if (missing)
                errors << "  - platform '${name}' in conf/platforms.config lacks ${missing.join(', ')}."
            errors += suitable_errors("${name}".toString(), entry)
            errors += preprocess_errors("${name}".toString(), entry)
            errors += reads_from_errors("${name}".toString(), entry)
            errors += curation_errors("${name}".toString(), entry)
            errors += numt_errors("${name}".toString(), entry)
            errors += clip_check_errors("${name}".toString(), entry)
        }
    }
    if (params.mapping_preset != null && !("${params.mapping_preset}".toString() in mapping_presets()))
        errors << "  - 'mapping_preset' must be one of ${mapping_presets().join(', ')} (got: '${params.mapping_preset}')."
    if (params.polish_min_identity != null && !valid_identity(params.polish_min_identity))
        errors << "  - 'polish_min_identity' must be a number in (0, 1] (got: '${params.polish_min_identity}')."
    if (params.assemblers != null) {
        def names = split_list(params.assemblers)
        def unknown = names.findAll { !(it in implemented_assemblers()) }
        if (!names || unknown)
            errors << "  - 'assemblers' must list one or more of ${implemented_assemblers().join(', ')} (got: '${params.assemblers}')."
    }
    if (params.polisher != null && !("${params.polisher}".toString() in implemented_polishers()))
        errors << "  - 'polisher' must be one of ${implemented_polishers().join(', ')} (got: '${params.polisher}')."
    if (params.platforms instanceof Map) {
        params.platforms.each { name, entry ->
            if (!(entry instanceof Map))
                return
            def unknown = (entry.assemblers ?: []).findAll { !(it in implemented_assemblers()) }
            if (unknown)
                errors << "  - platform '${name}' in conf/platforms.config names unknown assembler(s) ${unknown.join(', ')} (valid: ${implemented_assemblers().join(', ')})."
            if (entry.polisher != null && !(entry.polisher in implemented_polishers()))
                errors << "  - platform '${name}' in conf/platforms.config names unknown polisher '${entry.polisher}'."
            if (entry.consensus != null && !(entry.consensus in implemented_consensus()))
                errors << "  - platform '${name}' in conf/platforms.config names unknown consensus '${entry.consensus}'."
        }
    }

    // Resources.
    if (!("${params.max_cpus}" ==~ /[1-9]\d*/))
        errors << "  - 'max_cpus' must be a positive integer (got: '${params.max_cpus}')."
    if (!valid_memory(params.max_memory))
        errors << "  - 'max_memory' must be a positive memory size such as '32.GB' (got: '${params.max_memory}')."
    if (coerce_bool(params.require_slurm_account ?: false) && !params.slurm_account)
        errors << "  - 'slurm_account' is required on this cluster (the profile sets require_slurm_account)."

    errors
}


workflow {

    // --help short-circuits with if/else: Nextflow 26.10+ rejects `return`
    // in a workflow body (WF-02b).
    if (coerce_bool(params.help)) {
        println helpMessage()
    }
    else {
        def errors = validateParams()

        // The samplesheet is read here, on the launch host, so its errors
        // join the same report (D09, WF-03). Only when the inputs to the
        // parser are themselves valid, or it would report noise.
        def sheet = [rows: [], errors: [], warnings: []]
        if (params.input && params.input != true && valid_bool(params.force_combine)
                && "${params.genetic_code}" ==~ /\d+/) {
            sheet = parse_samplesheet("${projectDir}/bin/parse_samplesheet.py",
                                      "${params.input}", params.genetic_code,
                                      coerce_bool(params.force_combine))
            errors += sheet.errors.collect { "  - samplesheet: ${it}" }
        }

        // D12: an override must suit every platform in the samplesheet.
        // Checked only on override values that are valid in themselves.
        if (params.platforms instanceof Map && sheet.rows) {
            def assemblers = params.assemblers != null ? split_list(params.assemblers) : null
            def polisher = params.polisher != null ? "${params.polisher}".toString() : null
            def preset = params.mapping_preset != null ? "${params.mapping_preset}".toString() : null
            errors += unsuitable_overrides(params.platforms, [
                assemblers    : assemblers && assemblers.every { it in implemented_assemblers() } ? assemblers : null,
                polisher      : polisher in implemented_polishers() ? polisher : null,
                mapping_preset: preset in mapping_presets() ? preset : null,
            ], sheet.rows)
        }

        // NUM-01: numt.sites for a platform of the samplesheet needs the
        // congener genome.
        if (params.platforms instanceof Map && !params.nuclear_reference) {
            sheet.rows.collect { it.platform }.unique().each { platform ->
                def entry = params.platforms[platform]
                if (entry instanceof Map && entry.numt instanceof Map && entry.numt.sites == true)
                    errors << "  - numt.sites (platform ${platform}) needs --nuclear_reference (the congener genome, FASTA)."
            }
        }

        if (errors)
            error "Parameter validation failed:\n${errors.join('\n')}\nRun with --help for the full parameter list."

        sheet.warnings.each { log.warn "samplesheet: ${it}" }

        def platforms = resolve_platforms(params.platforms, [
            mapping_preset     : params.mapping_preset,
            polish_min_identity: params.polish_min_identity,
            assemblers         : params.assemblers,
            polisher           : params.polisher,
        ])

        log.info runSummary(sheet.rows, platforms)

        // Provenance written up front, so a run that fails part-way still
        // records what it was attempting (PRV-02).
        def info = file("${params.outdir}/pipeline_info")
        info.mkdirs()
        file("${info}/params.json").text = paramsJson(platforms)

        // One tuple per sample: meta carries the sample's resolved platform
        // entry, so downstream steps read configuration, never a platform
        // name (design rule "platform logic is configuration"). Not its
        // `curation` map: meta is an input of every task, and switching a
        // report-only curation module would rerun the whole sample on
        // -resume (RPR-09); the curation steps read it with curation_of().
        // The same for the `numt` map (M4), read with numt_of().
        def samples = channel.fromList(sheet.rows).map { row ->
            def meta = [
                id          : row.sample,
                biosample   : row.biosample,
                platform    : row.platform,
                genetic_code: row.genetic_code as int,
                srp         : row.sr_reads_1 != '',
            ] + platforms[row.platform].findAll { k, v -> !(k in ['curation', 'numt']) } + (row.sr_platform ? [
                // the short-read platform's settings, for selecting the
                // short reads of a long+short pair (POL-09)
                sr_mapping_preset     : platforms[row.sr_platform].mapping_preset,
                sr_polish_min_identity: platforms[row.sr_platform].polish_min_identity,
            ] : [:])
            def reads = [file(row.reads_1)] + (row.reads_2 ? [file(row.reads_2)] : [])
            def sr_reads = row.sr_reads_1 ? [file(row.sr_reads_1)] + (row.sr_reads_2 ? [file(row.sr_reads_2)] : []) : []
            [meta, reads, sr_reads]
        }

        def refdata = coerce_bool(params.skip_annotation)
            ? channel.value([])
            : channel.value(file("${params.mitos_refdata}", checkIfExists: true))

        def baits = channel.value(file("${params.bait_proteins}", checkIfExists: true))

        MITONUMT(samples, refdata, baits)

        COLLECT_VERSIONS(MITONUMT.out.versions.collect())
    }
}
