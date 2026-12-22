nextflow.enable.dsl=2

include { FILTERING_REPORT; FRAGMENT_QC_REPORT } from '../main.nf'

workflow {
    def manifest = new groovy.json.JsonSlurper().parseText(file(params.manifest).text)
    def samples = manifest.samples.sort { first, second -> first.sample_id <=> second.sample_id }
    def metas = samples.collect { [sample_id: it.sample_id] }
    def metrics = samples.collect { file(it.metrics, checkIfExists: true) }
    def steps = samples.collect { file(it.steps, checkIfExists: true) }
    def bams = samples.collect { file(it.bam, checkIfExists: true) }
    def peak_metas = samples.collect {
        [sample_id: it.sample_id, mode: params.peak_mode, strength: params.peak_strength, type: 'pq']
    }
    def peak_dirs = samples.collect { file(it.peaks, checkIfExists: true).parent }
    FILTERING_REPORT(
        Channel.value(tuple(metas, metrics, steps)),
        Channel.value(file("${projectDir}/../bin/make_filtering_report.py", checkIfExists: true)),
    )
    FRAGMENT_QC_REPORT(
        Channel.value(tuple(metas, bams, metrics)),
        Channel.value(tuple(peak_metas, peak_dirs)),
        Channel.value(file("${projectDir}/../bin/make_fragment_qc.py", checkIfExists: true)),
    )
}
