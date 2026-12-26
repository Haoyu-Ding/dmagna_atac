def quote(value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

def recordsFor(manifest, phase) {
    if (phase == 'signals') {
        if (!manifest.artifacts) {
            error 'Phase 1 has no artifact inventory. Rerun Phase 1 with this pipeline and review the new approval template.'
        }
        return manifest.artifacts.collectMany { sample -> [sample.bam, sample.bai] + sample.peaks.values().toList() }
    }
    return [manifest.consensus, manifest.reference_file, manifest.software_versions] +
        manifest.groups.collectMany { group -> [group.reproducible, group.bam, group.bai, group.corrected, group.footprints] } +
        manifest.samples.collectMany { sample -> [sample.bam, sample.bai, sample.selected_peaks] }
}

process RUN_PHASE2 {
    tag 'treatment-signals'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path manifest
    path approval
    path reference
    val source_paths
    path source_files, stageAs: 'input????/*'
    path analysis_script
    path approval_script
    val settings
    path motifs

    output:
    path 'phase2', emit: results

    script:
    def staged = source_files instanceof List ? source_files : [source_files]
    def mapping = [:]
    source_paths.eachWithIndex { source, index -> mapping[source] = staged[index].toString() }
    def motif_args = settings.motif_source ? "--motifs ${quote(motifs)} --motif-source ${quote(settings.motif_source)}" : ''
    """
    cat > staged_paths.json <<'STAGED_PATHS'
    ${groovy.json.JsonOutput.toJson(mapping)}
    STAGED_PATHS
    python ${quote(analysis_script)} signals \
        --manifest ${quote(manifest)} --approval ${quote(approval)} \
        --reference ${quote(reference)} --reference-source ${quote(settings.reference_source)} \
        --input-map staged_paths.json --output phase2 --published ${quote(settings.published)} \
        --minimum-support ${quote(settings.minimum_support)} --peak-set ${quote(settings.peak_set)} \
        --motif-species ${quote(settings.motif_species)} --motif-version ${quote(settings.motif_version)} \
        ${motif_args} --cores ${task.cpus}
    """
}

process RUN_PHASE3 {
    tag 'differential-peaks-and-binding'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path manifest
    val source_paths
    path source_files, stageAs: 'input????/*'
    path analysis_script
    path deseq_script
    path motifs
    val settings

    output:
    path 'phase3', emit: results

    script:
    def staged = source_files instanceof List ? source_files : [source_files]
    def mapping = [:]
    source_paths.eachWithIndex { source, index -> mapping[source] = staged[index].toString() }
    """
    cat > staged_paths.json <<'STAGED_PATHS'
    ${groovy.json.JsonOutput.toJson(mapping)}
    STAGED_PATHS
    python ${quote(analysis_script)} differential \
        --manifest ${quote(manifest)} --input-map staged_paths.json \
        --output phase3 --published ${quote(settings.published)} \
        --motifs ${quote(motifs)} --motif-source ${quote(settings.motif_source)} \
        --motif-species ${quote(settings.motif_species)} --motif-version ${quote(settings.motif_version)} \
        --deseq-script ${quote(deseq_script)} --design ${quote(settings.design)} \
        --control ${quote(settings.control)} --treated ${quote(settings.treated)} \
        --fdr ${quote(settings.fdr)} --minimum-count ${quote(settings.minimum_count)} --cores ${task.cpus}
    """
}

workflow PHASE2 {
    main:
    def manifest_path = file(params.phase1_manifest ?: "${params.outdir}/pipeline_info/phase1_manifest.json", checkIfExists: true)
    def manifest = new groovy.json.JsonSlurper().parseText(manifest_path.text)
    if (!params.qc_approval) { error 'Phase 2 requires --qc_approval after reviewing the Phase 1 QC reports' }
    if (!params.reference_fasta) { error 'Phase 2 requires --reference_fasta matching the approved assembly' }
    def sources = recordsFor(manifest, 'signals').collect { it.path }.unique()
    def motif_path = params.motif_database ?: params.footprint_motifs
    def settings = [reference_source: file(params.reference_fasta).toAbsolutePath().toString(),
                    published: file("${params.outdir}/phase2").toAbsolutePath().toString(),
                    minimum_support: params.minimum_replicate_support, peak_set: params.consensus_peak_set,
                    motif_source: motif_path ? file(motif_path).toAbsolutePath().toString() : '',
                    motif_species: params.motif_species ?: manifest.species_name,
                    motif_version: params.motif_database_version ?: '']
    RUN_PHASE2(Channel.value(manifest_path), Channel.value(file(params.qc_approval, checkIfExists: true)),
        Channel.value(file(params.reference_fasta, checkIfExists: true)), Channel.value(sources),
        Channel.value(sources.collect { file(it, checkIfExists: true) }),
        Channel.value(file("${projectDir}/bin/atac_analysis.py")),
        Channel.value(file("${projectDir}/bin/validate_qc_approval.py")), Channel.value(settings),
        Channel.value(motif_path ? file(motif_path, checkIfExists: true) : []))
}

workflow PHASE3 {
    main:
    def manifest_path = file(params.phase2_manifest ?: "${params.outdir}/phase2/phase2_manifest.json", checkIfExists: true)
    def manifest = new groovy.json.JsonSlurper().parseText(manifest_path.text)
    def motif_path = params.motif_database ?: params.footprint_motifs ?: manifest.motif_database?.path
    if (!motif_path) { error 'Phase 3 requires --motif_database with the actual species-relevant JASPAR or MEME file path' }
    def sources = recordsFor(manifest, 'differential').collect { it.path }.unique()
    def settings = [published: file("${params.outdir}/phase3").toAbsolutePath().toString(),
                    motif_source: file(motif_path).toAbsolutePath().toString(),
                    motif_species: params.motif_species ?: manifest.motif_database?.species ?: manifest.species_name,
                    motif_version: params.motif_database_version ?: manifest.motif_database?.version ?: '',
                    design: params.differential_design, control: params.differential_control,
                    treated: params.differential_treated, fdr: params.differential_fdr,
                    minimum_count: params.differential_minimum_count]
    RUN_PHASE3(Channel.value(manifest_path), Channel.value(sources),
        Channel.value(sources.collect { file(it, checkIfExists: true) }),
        Channel.value(file("${projectDir}/bin/atac_analysis.py")),
        Channel.value(file("${projectDir}/bin/differential_peaks.R")),
        Channel.value(file(motif_path, checkIfExists: true)), Channel.value(settings))
}
