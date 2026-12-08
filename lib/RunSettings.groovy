import groovy.json.JsonGenerator
import groovy.json.JsonOutput
import java.nio.file.Path

/**
 * The run's settings as JSON, for qc/run_settings.json and the final files. A class in lib/
 * because typed Nextflow code cannot iterate the params or give JsonGenerator a converter, and
 * paths (which Groovy's JSON writer would walk as lists of names) must be written as strings.
 */
class RunSettings {
    static String json(Object value) {
        return JsonOutput.prettyPrint(generator().toJson(value))
    }

    /**
     * What a final file records about how it was made (bin/record_settings.py): the hich
     * version and the settings whose names start with one of `prefixes`, as one line of JSON.
     * Only the settings that shape the file, so a change to another does not rerun its task.
     */
    static String provenance(String version, Object params, List<String> prefixes) {
        def chosen = (params as Map).findAll { k, v -> prefixes.any { p -> "${k}".startsWith(p) } }
        return generator().toJson([hich: version, settings: chosen.sort()])
    }

    private static JsonGenerator generator() {
        return new JsonGenerator.Options()
            .addConverter(Path) { Path p -> p.toAbsolutePath().toString() }
            .build()
    }
}
