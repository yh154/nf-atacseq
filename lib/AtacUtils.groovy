import nextflow.exception.AbortOperationException

/**
 * Helpers for samplesheet validation, replicate eligibility and contrast generation.
 * Plain Groovy (no channels) so the logic is easy to reason about and test.
 */
class AtacUtils {

    // Condition names treated as "control" when contrasts are auto-generated (case-insensitive)
    static final List<String> CONTROL_NAMES = [
        'control', 'ctrl', 'wt', 'wildtype', 'wild_type', 'untreated', 'vehicle', 'dmso', 'mock', 'normal'
    ]

    static final String ID_REGEX = /^[A-Za-z0-9_-]+$/

    /** Validate samplesheet rows and return normalised maps. */
    static List<Map> validateSamplesheet(List<Map> rows) {
        if (!rows) {
            throw new AbortOperationException("Samplesheet is empty")
        }
        def required = ['sample', 'fastq_1', 'fastq_2', 'condition', 'replicate']
        def cols = rows[0].keySet()
        def missing = required.findAll { !(it in cols) }
        if (missing) {
            throw new AbortOperationException("Samplesheet is missing required column(s): ${missing.join(', ')}")
        }

        def out = []
        rows.eachWithIndex { row, i ->
            def line = i + 2
            required.each { c ->
                if (!row[c]?.toString()?.trim()) {
                    throw new AbortOperationException("Samplesheet line ${line}: column '${c}' is empty (paired-end FASTQ input is required)")
                }
            }
            def sample = row.sample.toString().trim()
            def cond = row.condition.toString().trim()
            if (!(sample ==~ ID_REGEX)) {
                throw new AbortOperationException("Samplesheet line ${line}: sample '${sample}' may only contain letters, digits, '_' and '-'")
            }
            if (!(cond ==~ ID_REGEX)) {
                throw new AbortOperationException("Samplesheet line ${line}: condition '${cond}' may only contain letters, digits, '_' and '-'")
            }
            out << [
                sample   : sample,
                fastq_1  : row.fastq_1.toString().trim(),
                fastq_2  : row.fastq_2.toString().trim(),
                condition: cond,
                replicate: row.replicate.toString().trim(),
                batch    : (row.batch ?: '').toString().trim()
            ]
        }

        // Rows with the same sample name are lanes of one sample: metadata must agree
        out.groupBy { it.sample }.each { sample, lanes ->
            ['condition', 'replicate', 'batch'].each { f ->
                if (lanes*."$f".unique().size() > 1) {
                    throw new AbortOperationException("Sample '${sample}' has inconsistent '${f}' across its rows")
                }
            }
        }

        // (condition, replicate) must identify one sample
        def seen = [:]
        out.each { r ->
            def key = "${r.condition}|${r.replicate}"
            if (seen.containsKey(key) && seen[key] != r.sample) {
                throw new AbortOperationException(
                    "Samples '${seen[key]}' and '${r.sample}' share condition '${r.condition}' and replicate '${r.replicate}'")
            }
            seen[key] = r.sample
        }
        return out
    }

    /**
     * Work out which conditions can enter DiffBind (>= 2 samples) and which contrasts to run.
     * userContrasts: rows of the optional --contrast CSV (name,factor,numerator,denominator) or null.
     */
    static Map design(List<Map> samples, List<Map> userContrasts) {
        def counts = [:]            // insertion ordered: condition -> number of distinct samples
        def seenSamples = [] as Set
        samples.each { s ->
            if (seenSamples.add(s.sample)) {
                counts[s.condition] = (counts[s.condition] ?: 0) + 1
            }
        }
        def levels = counts.keySet() as List
        def eligible = levels.findAll { counts[it] >= 2 }
        def dropped = levels.findAll { counts[it] < 2 }

        def contrasts = []
        def skipped = []

        if (userContrasts) {
            def req = ['name', 'factor', 'numerator', 'denominator']
            def missing = req.findAll { !(it in userContrasts[0].keySet()) }
            if (missing) {
                throw new AbortOperationException("--contrast file is missing column(s): ${missing.join(', ')}")
            }
            def names = [] as Set
            userContrasts.eachWithIndex { c, i ->
                def line = i + 2
                def name = c.name.toString().trim()
                def factor = c.factor.toString().trim()
                def num = c.numerator.toString().trim()
                def den = c.denominator.toString().trim()
                if (!(name ==~ ID_REGEX)) {
                    throw new AbortOperationException("--contrast line ${line}: name '${name}' may only contain letters, digits, '_' and '-'")
                }
                if (!names.add(name)) {
                    throw new AbortOperationException("--contrast line ${line}: duplicate contrast name '${name}'")
                }
                if (factor.toLowerCase() != 'condition') {
                    throw new AbortOperationException("--contrast line ${line}: only factor 'condition' is supported (got '${factor}')")
                }
                [num, den].each { l ->
                    if (!(l in levels)) {
                        throw new AbortOperationException("--contrast line ${line}: '${l}' is not a condition in the samplesheet (${levels.join(', ')})")
                    }
                }
                if (num == den) {
                    throw new AbortOperationException("--contrast line ${line}: numerator and denominator are identical")
                }
                def bad = [num, den].findAll { !(it in eligible) }
                if (bad) {
                    skipped << "${name}: condition(s) ${bad.join(', ')} have < 2 replicates"
                } else {
                    contrasts << [name: name, factor: 'Condition', numerator: num, denominator: den]
                }
            }
        } else {
            def controls = eligible.findAll { it.toLowerCase() in CONTROL_NAMES }
            if (controls) {
                def den = controls[0]
                eligible.findAll { it != den }.each { num ->
                    contrasts << [name: "${num}_vs_${den}".toString(), factor: 'Condition', numerator: num, denominator: den]
                }
            } else {
                // no recognisable control: all pairwise, denominator = level that appears first in the samplesheet
                for (int i = 0; i < eligible.size(); i++) {
                    for (int j = i + 1; j < eligible.size(); j++) {
                        contrasts << [name: "${eligible[j]}_vs_${eligible[i]}".toString(), factor: 'Condition',
                                      numerator: eligible[j], denominator: eligible[i]]
                    }
                }
            }
        }

        return [counts: counts, levels: levels, eligible: eligible, dropped: dropped,
                contrasts: contrasts, skipped: skipped]
    }

    /** true if `key` occurs in `text` as a whole word (not inside a longer letter/digit run), ignoring case */
    static boolean tokenIn(String text, String key) {
        return java.util.regex.Pattern.compile('(?i)(?<![A-Za-z0-9])' + java.util.regex.Pattern.quote(key) + '(?![A-Za-z0-9])').matcher(text).find()
    }

    /** Names an RNA-seq file can carry for a contrast: the contrast name, and numerator_vs_denominator */
    static List<String> contrastKeys(String name, Map defs) {
        def d = defs?.get(name)
        def keys = [name]
        if (d?.numerator && d?.denominator) { keys << "${d.numerator}_vs_${d.denominator}".toString() }
        return keys
    }

    /**
     * Decide which RNA-seq table belongs to which contrast.
     *   names:  contrasts that have an annotated DiffBind table
     *   defs:   name -> [numerator:, denominator:] (may be empty)
     *   tables: [ [name: file name, stem: name without .csv, contrasts: values of its 'contrast' column or null] ]
     * A table with a contrast column serves the contrasts listed in it. A table without one is matched by file name: the contrast
     * name (or numerator_vs_denominator) must appear in it as a whole word, ignoring case; if several contrasts match, the longest
     * match wins. A single table with a single contrast needs no match (warning).
     * Returns [pairs: [[contrast, index into tables]], warnings: [...]]; throws if a contrast gets two tables or nothing matches.
     */
    static Map matchRnaTables(List<String> names, Map defs, List<Map> tables) {
        def pairs = []
        def warnings = []
        tables.eachWithIndex { t, i ->
            if (t.contrasts != null) {
                names.findAll { it in t.contrasts }.each { pairs << [it, i] }
                return
            }
            def score = { String c -> contrastKeys(c, defs).findAll { tokenIn(t.stem, it) }.collect { it.length() }.max() }
            def hit = names.findAll { score(it) != null }
            if (hit.size() > 1) {
                def best = hit.collect { score(it) }.max()
                hit = hit.findAll { score(it) == best }
            }
            if (hit) {
                hit.each { pairs << [it, i] }
            } else if (tables.size() == 1 && names.size() == 1) {
                warnings << "${t.name} has no 'contrast' column and its name matches no contrast; using it for the only contrast '${names[0]}'".toString()
                pairs << [names[0], i]
            } else {
                warnings << "${t.name} has no 'contrast' column and its name matches none of the contrasts (${names.join(', ')}); it is not used".toString()
            }
        }
        pairs.groupBy { it[0] }.each { c, ps ->
            if (ps.size() > 1) {
                throw new AbortOperationException("Contrast '${c}' matches more than one RNA-seq table: ${ps.collect { tables[it[1]].name }.join(', ')}")
            }
        }
        names.findAll { c -> !pairs.any { it[0] == c } }.each { warnings << "No RNA-seq table for contrast '${it}'; it is skipped".toString() }
        if (!pairs) {
            throw new AbortOperationException("None of the RNA-seq tables matches a contrast (${names.join(', ')}). Put the contrast name in the file name or add a 'contrast' column")
        }
        return [pairs: pairs, warnings: warnings]
    }

    /** 'human' / 'mouse' / null from a genome label such as GRCh38, hg19, mm10, GRCm39 */
    static String speciesFromLabel(String label) {
        if (!label) return null
        def x = label.toLowerCase()
        if (x =~ /(hg\d+|grch3[78]|human|hsapiens|homo)/) return 'human'
        if (x =~ /(mm\d+|grcm3[89]|mouse|mmusculus)/) return 'mouse'
        return null
    }

    /** MACS3 -g value: user value if given, else 'hs'/'mm' derived from the genome label */
    static String macsGenomeSize(String userValue, String genomeLabel) {
        if (userValue) return userValue.toString()
        def sp = speciesFromLabel(genomeLabel)
        if (sp == 'human') return 'hs'
        if (sp == 'mouse') return 'mm'
        throw new AbortOperationException(
            "Cannot derive the effective genome size: set --effective_genome_size (number, 'hs' or 'mm') or use a recognisable --genome label")
    }
}
