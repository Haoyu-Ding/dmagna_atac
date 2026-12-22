nextflow.enable.dsl=2

include { PREPARE_TSS_REGIONS; TSS_QC; FRAGMENT_QC_REPORT; LIBRARY_QC_REPORT } from '../main.nf'

workflow {
    def manifest = new groovy.json.JsonSlurper().parseText(file(params.manifest).text)
    def samples = manifest.samples.sort { first, second -> first.sample_id <=> second.sample_id }
    def metas = samples.collect { [sample_id: it.sample_id, clone: it.clone ?: '', treatment: it.treatment ?: '',
                                  replicate: it.replicate ?: '', batch: it.batch ?: ''] }
    def bams = samples.collect { file(it.bam, checkIfExists: true) }
    def metrics = samples.collect { file(it.metrics, checkIfExists: true) }
    def peak_metas = samples.collect {
        [sample_id: it.sample_id, mode: params.peak_mode, strength: params.peak_strength, type: 'pq']
    }
    def peak_dirs = samples.collect { file(it.peaks, checkIfExists: true).parent }
    def tss_script = Channel.value(file("${projectDir}/../bin/make_tss_qc.py", checkIfExists: true))
    def regions_script = Channel.value(file("${projectDir}/../bin/make_deeptools_regions.py", checkIfExists: true))
    PREPARE_TSS_REGIONS(
        Channel.value(tuple(metas[0], bams[0], file("${bams[0]}.bai", checkIfExists: true))),
        Channel.value(file(params.gene_annotation, checkIfExists: true)), tss_script, regions_script,
    )
    def sample_inputs = Channel.fromList(samples.withIndex().collect { sample, index ->
        tuple(metas[index], bams[index], file("${bams[index]}.bai", checkIfExists: true), metrics[index])
    })
    TSS_QC(sample_inputs, PREPARE_TSS_REGIONS.out.regions.first(), tss_script, regions_script)
    FRAGMENT_QC_REPORT(
        Channel.value(tuple(metas, bams, metrics)), Channel.value(tuple(peak_metas, peak_dirs)),
        Channel.value(file("${projectDir}/../bin/make_fragment_qc.py", checkIfExists: true)),
    )
    def library_inputs = TSS_QC.out.reports.collect(flat: false).map { rows ->
        def ordered = rows.sort { first, second -> first[0].sample_id <=> second[0].sample_id }
        tuple(ordered.collect { it[0] }, ordered.collect { it[1] })
    }
    LIBRARY_QC_REPORT(library_inputs, FRAGMENT_QC_REPORT.out.reports,
        Channel.value(file("${projectDir}/../bin/make_library_qc.py", checkIfExists: true)))
}
