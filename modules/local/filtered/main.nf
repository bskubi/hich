// How many contacts and calls of one partition pass the filters, counted by the same SQL
// that builds the outputs (contacts_selected.sql, meth_common.sql).

nextflow.enable.types = true

include { aggRun ; cleanTemp } from '../common'

include { Partition } from '../types'

record FilteredSettings {
    hic: Boolean
    meth: Boolean
    contact_args: String        // the contact filters, as alnbase-agg -s arguments
    methylation_args: String    // the methylation filters, as alnbase-agg -s arguments
}

process FILTERED {
    tag "${part.id}"

    input:
    part: Partition
    fai: Path
    mask: Path
    fragments: Path
    sql: List<Path>
    contacts_filter: Path       // the run's own contact rule, or assets/contacts_filter.sql
    settings: FilteredSettings

    stage:
    stageAs sql, 'sql/*'
    stageAs contacts_filter, 'contacts_filter/contacts_filter.sql'

    output:
    files("${part.id}.filtered_*.parquet")

    script:
    def agg = aggRun(task.cpus, task.memory.toMega())
    def contacts = !settings.hic ? '' : """
    ${agg} -I contacts_filter sql/filtered_pairs.sql -s pairs=${part.pairs} -s fai=${fai} -s mask=${mask} \\
      -s fragments=${fragments} ${settings.contact_args} -s out=${part.id}.filtered_contacts.parquet"""
    def methylation = !settings.meth ? '' : """
    ${agg} sql/filtered_meth.sql -s hits=${part.hits} -s fai=${fai} -s mask=${mask} \\
      -s fragments=${fragments} ${settings.methylation_args} -s out=${part.id}.filtered_methylation.parquet"""
    """
    ${cleanTemp()}
    ${contacts}
    ${methylation}
    """
}
