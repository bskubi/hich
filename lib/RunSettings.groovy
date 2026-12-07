import groovy.json.JsonGenerator
import groovy.json.JsonOutput
import java.nio.file.Path

/**
 * The run's settings as JSON, for qc/run_settings.json. A class in lib/ because typed
 * Nextflow code cannot iterate the params or give JsonGenerator a converter, and paths
 * (which Groovy's JSON writer would walk as lists of names) must be written as strings.
 */
class RunSettings {
    static String json(Object value) {
        def generator = new JsonGenerator.Options()
            .addConverter(Path) { Path p -> p.toAbsolutePath().toString() }
            .build()
        return JsonOutput.prettyPrint(generator.toJson(value))
    }
}
