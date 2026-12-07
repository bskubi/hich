// Writes the run's settings, as the workflow resolved them, to qc/run_settings.json.

nextflow.enable.types = true

process RUN_SETTINGS {
    input:
    text: String        // the JSON, from lib/RunSettings.groovy

    output:
    file('run_settings.json')

    script:
    def quoted = text.replace("'", "'\\''")
    """
    printf '%s\\n' '${quoted}' > run_settings.json
    """
}
