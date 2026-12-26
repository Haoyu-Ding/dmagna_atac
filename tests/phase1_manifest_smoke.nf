nextflow.enable.dsl=2

include { MAKE_PHASE1_MANIFEST } from '../main.nf'

workflow {
    def root = file(params.fixture)
    def manifest = new groovy.json.JsonSlurper().parseText(file("${root}/phase1_manifest.json").text)
    def samples = manifest.artifacts.take(params.sample_count as int)
    def metas = samples.collect { [sample_id: it.sample_id] }
    def peak_metas = samples.collect { [sample_id: it.sample_id, mode: 'narrow'] }
    MAKE_PHASE1_MANIFEST(
        Channel.value(file("${root}/samples.csv")), Channel.value(file("${root}/reference_manifest.json")),
        Channel.value(file("${root}/multiqc")), Channel.value(file("${root}/versions.txt")),
        Channel.value('0.6.0'), Channel.value(file("${projectDir}/../bin/make_phase1_manifest.py")),
        Channel.value(tuple(metas, samples.collect { file(it.bam.path) }, samples.collect { file(it.bai.path) })),
        Channel.value(tuple(peak_metas, samples.collect { file(it.peaks.strong.path).parent })))
}
