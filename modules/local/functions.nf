// Shared helper functions for nf-mitonumt.
//
// Nextflow scopes `include` per file, so every consumer imports what it
// needs. Several helpers are adapted from nf-pore2taxa (same author), where
// each one closed a defect: they are kept close to the original.


// ---- booleans (PRM-04) -------------------------------------------------------

// A config value is a Boolean; a command-line `--flag false` arrives as the
// String 'false', which Groovy treats as true. `"${v}" == 'true'` normalises
// both. Pair with valid_bool() so 'yes' is rejected instead of read as false.
def coerce_bool(v) {
    "${v}" == 'true'
}

// `.toString()` is needed: `in` compares with equals(), a GString never
// equals a String, and only Nextflow >= 26.04 folds `"${v}"` to a String.
// Without it every boolean is rejected on 25.10 (nf-pore2taxa, v1.15.0).
def valid_bool(v) {
    "${v}".toString() in ['true', 'false']
}


// ---- parameter surface (PRM-01, PRM-02) --------------------------------------

// Every parameter this pipeline declares. Nextflow accepts any `--foo bar`
// silently, so startup validation compares the given names with this list
// (PRM-01). tests/config/known_params.bats checks it against what
// `nextflow config -flat` declares, in both directions (PRM-02).
def known_params() {
    [
        // inputs and outputs
        'input', 'outdir', 'publish_mode',
        // samplesheet
        'genetic_code', 'force_combine',
        // reproducibility
        'seed', 'flye_deterministic',
        // read QC, recruitment, polishing (M1)
        'min_read_quality', 'min_read_length', 'bait_proteins',
        'bait_nucleotides', 'polish_min_aligned_fraction',
        'mito_min_length', 'mito_max_length', 'mito_min_pcgs',
        'rotation_max_shift',
        // annotation
        'mitos_refdata', 'skip_annotation', 'getorganelle_db',
        'homopolymer_min_run', 'bait_nucleotides_min_aligned_fraction',
        'bait_nucleotides_min_identity', 'rrna_hmms', 'getorganelle_coverage',
        'clip_reads', 'resolve_margin',
        // NUMT and COI modules (M4)
        'nuclear_reference', 'coi_primers', 'coi_references',
        'coi_mito_identity', 'coi_min_identity', 'coi_cluster_identity',
        // per-platform table (conf/platforms.config) and its overrides
        'platforms',
        'mapping_preset', 'polish_min_identity', 'assemblers', 'polisher',
        // resources
        'max_cpus', 'max_memory', 'max_time',
        // slurm (injected by conf/slurm.config; accepted always, so passing
        // one without a cluster profile is inert rather than an error)
        'slurm_queue', 'slurm_account', 'slurm_clusterOptions',
        'slurm_queue_size', 'slurm_array_size', 'require_slurm_account',
        'help',
    ]
}

// Edit distance, for "did you mean ...?".
def levenshtein(String a, String b) {
    def previous = (0..b.length()).collect { it }
    a.each { ch ->
        def current = [previous[0] + 1]
        b.eachWithIndex { other, j ->
            current << [ previous[j] + (ch == other ? 0 : 1),
                         current[j] + 1,
                         previous[j + 1] + 1 ].min()
        }
        previous = current
    }
    previous[-1]
}

// The declared parameter closest to `name`, or null when nothing is close
// enough: one edit in a short name, up to three in a long one.
def nearest_param(String name, List candidates) {
    def limit = Math.max(1, Math.min(3, (name.length() / 3) as int))
    def scored = candidates.collect { [it, levenshtein(name.toLowerCase(), it.toLowerCase())] }
    def best = scored.min { it[1] }
    (best && best[1] <= limit) ? best[0] : null
}

// True when v is a usable, strictly positive memory size (a MemoryUnit from
// the config, or a String such as '32.GB' from the command line).
def valid_memory(v) {
    try {
        new nextflow.util.MemoryUnit("${v}").toBytes() > 0
    }
    catch (Exception ignored) {
        false
    }
}


// ---- platform dispatch (PLT-*) -------------------------------------------------

// Keys every entry of params.platforms must carry (PLT-01).
def platform_keys() {
    ['mapping_preset', 'polish_min_identity', 'assemblers', 'consensus',
     'polisher', 'read_type_args']
}

// Assemblers with a module (modules/<name>_assemble.nf). PLT-04 rejects any
// other name at startup; tests/config/platforms.bats checks that each name
// has its module and that each module is listed.
def implemented_assemblers() {
    ['canu', 'flye', 'getorganelle', 'hifiasm', 'megahit', 'metamdbg',
     'myloasm', 'raven']
}

def implemented_polishers() {
    ['medaka', 'none', 'polypolish_pypolca', 'racon']
}

def implemented_consensus() {
    ['autocycler', 'first', 'select']
}

// minimap2 presets accepted by --mapping_preset.
def mapping_presets() {
    ['lr:hq', 'map-hifi', 'map-ont', 'map-pb', 'sr']
}

// '--assemblers flye, raven' -> ['flye', 'raven']
def split_list(v) {
    "${v}".split(',').collect { it.trim() }.findAll { it }
}

// True when a path option has no usable value (PRM-08): unset, empty, or
// given without a value, which Nextflow 25.10 passes as true and 26.x as
// the string "true".
def no_value(v) {
    v == null || v == true || "${v}".trim() in ['', 'true']
}

// True when v reads as an identity cut-off: a number in (0, 1].
def valid_identity(v) {
    def text = "${v}".toString()
    if (!(text ==~ /(0(\.\d+)?|1(\.0+)?|\.\d+)/))
        return false
    def x = text.toBigDecimal()
    x > 0 && x <= 1
}

// The `preprocess` map of a platform entry (D13, D14): read filter and
// recruitment. Startup errors when it is missing or malformed.
def preprocess_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    def pre = entry instanceof Map ? entry.preprocess : null
    if (!(pre instanceof Map))
        return ["  - ${where}: preprocess lacks filter, recruit."]
    def errors = []
    if (!(pre.filter in ['chopper', 'length', 'none']))
        errors << "  - ${where}: preprocess.filter must be chopper, length or none (got: '${pre.filter}')."
    if (!(pre.recruit instanceof Boolean))
        errors << "  - ${where}: preprocess.recruit must be true or false (got: '${pre.recruit}')."
    // RCR-06, optional
    def density = pre.min_bait_density
    if (density != null && !(density instanceof Number && density >= 0 && density <= 1))
        errors << "  - ${where}: preprocess.min_bait_density must be a number from 0 to 1 (got: '${density}')."
    errors
}

// The optional `reads_from` map of a platform entry (RCR-07): each key and
// value names an implemented assembler, and an assembler cannot read from
// itself.
def reads_from_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    def from = entry instanceof Map ? entry.reads_from : null
    if (from == null)
        return []
    if (!(from instanceof Map))
        return ["  - ${where}: reads_from must map an assembler to the assembler whose recruited reads it takes (got: '${from}')."]
    def errors = []
    from.each { k, v ->
        def bad = ["${k}".toString(), "${v}".toString()].findAll { !(it in implemented_assemblers()) }
        if (bad)
            errors << "  - ${where}: reads_from names ${bad.join(', ')} (valid: ${implemented_assemblers().join(', ')})."
        else if ("${k}" == "${v}")
            errors << "  - ${where}: reads_from maps ${k} to itself."
        else if ("${v}" != 'getorganelle')
            errors << "  - ${where}: reads_from: only getorganelle provides recruited reads (got: ${k}: ${v})."
    }
    errors
}

// The curation switches of a sample (RPR-09): read from its platform entry,
// not from the meta map (which leaves `curation` out); [:] when absent.
// Command-line overrides never touch `curation`, so params.platforms is
// the resolved value.
def curation_of(meta) {
    def entry = params.platforms instanceof Map ? params.platforms[meta.platform] : null
    def cur = entry instanceof Map ? entry.curation : null
    return cur instanceof Map ? cur : [:]
}

// The optional `curation` map of a platform entry (M3): which curation
// modules run for its samples. Known keys, each true or false.
def curation_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    def cur = entry instanceof Map ? entry.curation : null
    if (cur == null)
        return []
    if (!(cur instanceof Map))
        return ["  - ${where}: curation must map module names to true or false (got: '${cur}')."]
    def errors = []
    def known = ['homopolymers', 'trna_rescue', 'rrna_ends', 'frame', 'resolve', 'trna_realign', 'gene_ends']
    def unknown = cur.keySet().collect { "${it}".toString() }.findAll { !(it in known) }
    if (unknown)
        errors << "  - ${where}: curation names ${unknown.join(', ')} (valid: ${known.join(', ')})."
    cur.each { k, v ->
        if (!(v instanceof Boolean))
            errors << "  - ${where}: curation.${k} must be true or false (got: '${v}')."
    }
    // CUR-06 reads the frame check's table
    if (cur.resolve == true && cur.frame != true)
        errors << "  - ${where}: curation.resolve needs curation.frame (the frame check proposes the lengths it scores)."
    errors
}

// The optional `numt` map of the sample's platform entry (M4): which NUMT
// and COI modules run. Kept out of meta like `curation` (RPR-09).
def numt_of(meta) {
    def entry = params.platforms instanceof Map ? params.platforms[meta.platform] : null
    def numt = entry instanceof Map ? entry.numt : null
    return numt instanceof Map ? numt : [:]
}

// The optional `numt` map of a platform entry (NUM-01, D37): known keys,
// each true or false, and only modules its optional suitable.numt lists.
def numt_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    def numt = entry instanceof Map ? entry.numt : null
    if (numt == null)
        return []
    if (!(numt instanceof Map))
        return ["  - ${where}: numt must map module names to true or false (got: '${numt}')."]
    def errors = []
    def known = ['landscape', 'sites', 'coi']
    def unknown = numt.keySet().collect { "${it}".toString() }.findAll { !(it in known) }
    if (unknown)
        errors << "  - ${where}: numt names ${unknown.join(', ')} (valid: ${known.join(', ')})."
    numt.each { k, v ->
        if (!(v instanceof Boolean))
            errors << "  - ${where}: numt.${k} must be true or false (got: '${v}')."
    }
    def suitable = entry.suitable instanceof Map && entry.suitable.numt instanceof List
        ? entry.suitable.numt.collect { "${it}".toString() } : []
    numt.findAll { k, v -> v == true && "${k}".toString() in known && !("${k}".toString() in suitable) }.each { k, v ->
        errors << "  - ${where}: numt.${k} does not suit it (suitable.numt: ${suitable ? suitable.join(', ') : 'none'})."
    }
    errors
}

// The optional `clip_check` switch of a platform entry (ASM-10): true or
// false.
def clip_check_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    if (!(entry instanceof Map) || !entry.containsKey('clip_check') || entry.clip_check instanceof Boolean)
        return []
    ["  - ${where}: clip_check must be true or false (got: '${entry.clip_check}')."]
}

// The `suitable` lists of a platform entry (D12): the values an override
// may take when a sample of that platform is in the samplesheet. Each key
// maps to the list of valid names it is checked against.
def suitable_lists() {
    [assemblers     : implemented_assemblers(),
     polishers      : implemented_polishers(),
     mapping_presets: mapping_presets()]
}

// Startup errors for the `suitable` map of one platform entry: missing
// lists, or names that are not a module / polisher / preset.
def suitable_errors(String name, entry) {
    def where = "platform '${name}' in conf/platforms.config"
    def suitable = entry instanceof Map ? entry.suitable : null
    if (!(suitable instanceof Map))
        return ["  - ${where}: suitable lacks ${suitable_lists().keySet().join(', ')}."]
    def errors = []
    def missing = suitable_lists().keySet().findAll { !(suitable[it] instanceof List) }
    if (missing)
        errors << "  - ${where}: suitable lacks ${missing.join(', ')}."
    suitable_lists().each { key, valid ->
        def unknown = (suitable[key] instanceof List ? suitable[key] : []).findAll { !(it in valid) }
        if (unknown)
            errors << "  - ${where}: suitable.${key} names ${unknown.join(', ')} (valid: ${valid.join(', ')})."
    }
    errors
}

// D12: an override must suit every platform present in the samplesheet.
// overrides: [assemblers: List or null, polisher: String or null,
// mapping_preset: String or null], already validated. rows: the parsed
// samplesheet. Returns one error line per (override, platform).
def unsuitable_overrides(Map platforms, Map overrides, List rows) {
    def checks = [
        [option: '--assemblers',     list: 'assemblers',      values: overrides.assemblers],
        [option: '--polisher',       list: 'polishers',       values: overrides.polisher != null ? [overrides.polisher] : null],
        [option: '--mapping_preset', list: 'mapping_presets', values: overrides.mapping_preset != null ? [overrides.mapping_preset] : null],
    ]
    def errors = []
    rows.collect { it.platform }.unique().each { platform ->
        def suitable = platforms[platform] instanceof Map ? platforms[platform].suitable : null
        if (!(suitable instanceof Map))
            return
        def samples = rows.findAll { it.platform == platform }.collect { it.sample }.unique()
        def who = "${samples.size() == 1 ? 'sample' : 'samples'} ${samples.join(', ')}"
        checks.each { check ->
            def allowed = suitable[check.list]
            if (check.values == null || !(allowed instanceof List))
                return
            def bad = check.values.findAll { !(it in allowed) }
            if (bad)
                errors << "  - ${check.option}: ${bad.join(', ')} ${bad.size() == 1 ? 'does' : 'do'} not suit platform ${platform} (${who}); suitable there: ${allowed.join(', ')}."
        }
    }
    errors
}

// The per-platform table after the command-line overrides (PLT-02): an
// override replaces the value in every entry, so it applies to every sample
// of the run. Returns a new map; params.platforms is left untouched.
def resolve_platforms(Map platforms, Map overrides) {
    def resolved = [:]
    platforms.each { name, entry ->
        def copy = [:] + entry
        if (overrides.mapping_preset != null)
            copy.mapping_preset = "${overrides.mapping_preset}".toString()
        if (overrides.polish_min_identity != null)
            copy.polish_min_identity = "${overrides.polish_min_identity}".toBigDecimal()
        if (overrides.assemblers != null)
            copy.assemblers = split_list(overrides.assemblers)
        if (overrides.polisher != null)
            copy.polisher = "${overrides.polisher}".toString()
        resolved[name] = copy
    }
    resolved
}


// ---- samplesheet (SS-*, WF-03) ---------------------------------------------------

// Run bin/parse_samplesheet.py on the launch host, before any process
// (decision D09: its errors join the aggregated startup report, WF-03).
// Returns [rows: List<Map>, errors: List<String>, warnings: List<String>].
def parse_samplesheet(String script, String samplesheet, genetic_code, boolean force_combine) {
    def command = ['python3', script, '--genetic-code', "${genetic_code}".toString()]
    if (force_combine)
        command << '--force-combine'
    command << samplesheet
    def stdout = new StringBuilder()
    def stderr = new StringBuilder()
    def status = -1
    try {
        def proc = new ProcessBuilder(command).start()
        proc.waitForProcessOutput(stdout, stderr)
        status = proc.exitValue()
    }
    catch (IOException e) {
        return [rows: [], warnings: [],
                errors: ["cannot run python3 on this host to read the samplesheet (${e.message}); python3 >= 3.10 is required where Nextflow runs"]]
    }
    def lines = stderr.toString().readLines()
    def errors = lines.findAll { it.startsWith('ERROR: ') }.collect { it.substring(7) }
    def warnings = lines.findAll { it.startsWith('WARNING: ') }.collect { it.substring(9) }
    if (status != 0 && !errors)
        errors = ["the samplesheet parser failed (exit ${status}): ${stderr.toString().trim()}"]
    def rows = []
    if (status == 0) {
        def table = stdout.toString().readLines()
        def header = table[0].split('\t', -1) as List
        rows = table.drop(1).collect { line ->
            [header, line.split('\t', -1) as List].transpose().collectEntries { it }
        }
    }
    [rows: rows, errors: errors, warnings: warnings]
}
