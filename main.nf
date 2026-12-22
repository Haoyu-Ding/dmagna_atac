nextflow.enable.dsl=2

/*
 * Configurable paired-end ATAC-seq pipeline.
 *
 * The sample sheet is the only source of sample selection. The validator
 * normalizes paths and permits repeated sample_id rows for lane merging.
 */

params.samplesheet = null
params.species_name = 'unspecified'
params.genome_name = 'unspecified'
params.phase = 'qc'
params.qc_approval = null
params.footprint_motifs = null
params.reference_fasta = null
params.bwa_index_dir = null
params.gene_annotation = null
params.mitochondrial_contig = null
params.macs_genome_size = null
params.outdir = 'results'
params.container = null
params.min_length = 20
params.adapter_r1 = 'CTGTCTCTTATACACATCT'
params.adapter_r2 = 'CTGTCTCTTATACACATCT'
params.extra_cutadapt = ''
params.extra_bwa = ''
params.extra_macs = ''
params.bigwig_bin_size = 1
params.min_aligned_length = 50
params.min_mapq = 1
params.max_nm = 6
params.max_insert_size = 2000
params.tn5_shift_plus = 4
params.tn5_shift_minus = 5
params.fingerprint_bins = 200000
params.peak_mode = 'narrow'
params.peak_strength = 'both'
params.peak_p_weak = 1e-4
params.peak_p_strong = 1e-5
params.peak_q_weak = 0.10
params.peak_q_strong = 0.05
params.tss_flank = 2000
params.tss_background_width = 100
params.tss_center_half_width = 50
params.tss_plot_smoothing = 11


process VALIDATE_INPUT {
    tag 'sample-sheet'

    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path samplesheet
    path validator_script

    output:
    path 'samplesheet.used.csv', emit: validated_samplesheet
    path 'input_files.tsv', emit: input_files
    path 'input_validation_report.txt', emit: validation_report

    script:
    """
    python ${validator_script} \
        --input ${samplesheet} \
        --validated-output samplesheet.used.csv \
        --input-files-output input_files.tsv \
        --report-output input_validation_report.txt
    """
}


process VALIDATE_REFERENCE {
    tag 'reference-assembly'

    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path reference
    path annotation
    path bwa_index_files
    path validator_script

    output:
    path 'reference_manifest.json', emit: manifest
    val 'reference_validation_complete', emit: complete

    script:
    def index_args = bwa_index_files.collect { "'${it.name}'" }.join(' ')
    """
    python ${validator_script} \
        --reference '${reference}' \
        --annotation '${annotation}' \
        --index-files ${index_args} \
        --mitochondrial-contig '${params.mitochondrial_contig}' \
        --species-name '${params.species_name}' \
        --genome-name '${params.genome_name}' \
        --output reference_manifest.json
    """
}


process RAW_FASTQC {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/qc/raw/${meta.sample_id}", mode: 'copy', pattern: '*'

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    tuple val(meta), path("${meta.sample_id}.raw_fastqc"), emit: raw_qc

    script:
    def read1_files = read1 instanceof List ? read1 : [read1]
    def read2_files = read2 instanceof List ? read2 : [read2]
    def read1_args = read1_files.collect { "'${it.name}'" }.join(' ')
    def read2_args = read2_files.collect { "'${it.name}'" }.join(' ')
    """
    mkdir -p ${meta.sample_id}.raw_fastqc
    fastqc --threads ${task.cpus} --outdir ${meta.sample_id}.raw_fastqc ${read1_args} ${read2_args}
    """
}


process TRIM_READS {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/qc/trimmed/${meta.sample_id}", mode: 'copy', pattern: '*.json'

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    tuple val(meta), path("${meta.sample_id}.trimmed.R1.fastq.gz"), path("${meta.sample_id}.trimmed.R2.fastq.gz"), emit: trimmed
    path "${meta.sample_id}.cutadapt.json", emit: cutadapt_report

    script:
    def read1_files = read1 instanceof List ? read1 : [read1]
    def read2_files = read2 instanceof List ? read2 : [read2]
    def read1_args = read1_files.collect { "'${it.name}'" }.join(' ')
    def read2_args = read2_files.collect { "'${it.name}'" }.join(' ')
    """
    set -euo pipefail
    cat ${read1_args} > ${meta.sample_id}.merged.R1.fastq.gz
    cat ${read2_args} > ${meta.sample_id}.merged.R2.fastq.gz

    cutadapt \
        --cores ${task.cpus} \
        --pair-filter=any \
        --minimum-length ${params.min_length} \
        -a ${params.adapter_r1} \
        -A ${params.adapter_r2} \
        --json=${meta.sample_id}.cutadapt.json \
        ${params.extra_cutadapt} \
        -o ${meta.sample_id}.trimmed.R1.fastq.gz \
        -p ${meta.sample_id}.trimmed.R2.fastq.gz \
        ${meta.sample_id}.merged.R1.fastq.gz \
        ${meta.sample_id}.merged.R2.fastq.gz
    """
}


process TRIMMED_FASTQC {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/qc/trimmed/${meta.sample_id}", mode: 'copy', pattern: '*'

    input:
    tuple val(meta), path(read1), path(read2)

    output:
    tuple val(meta), path("${meta.sample_id}.trimmed_fastqc"), emit: trimmed_qc

    script:
    """
    mkdir -p ${meta.sample_id}.trimmed_fastqc
    fastqc --threads ${task.cpus} --outdir ${meta.sample_id}.trimmed_fastqc ${read1} ${read2}
    """
}


process ALIGN_READS {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/alignment", mode: 'copy', pattern: '*'

    input:
    tuple val(meta), path(read1), path(read2)
    path reference
    path bwa_index_files
    val reference_validated

    output:
    tuple val(meta), path("${meta.sample_id}.sorted.bam"), path("${meta.sample_id}.sorted.bam.bai"), emit: aligned

    script:
    def reference_name = reference.name
    """
    set -euo pipefail
    bwa-mem2 mem \
        -t ${task.cpus} \
        ${params.extra_bwa} \
        ${reference_name} \
        ${read1} \
        ${read2} \
        | samtools sort -@ 2 -m 1G -o ${meta.sample_id}.sorted.bam -
    samtools index -@ ${task.cpus} ${meta.sample_id}.sorted.bam
    """
}


process FILTER_BAM {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/filtered_bam", mode: 'copy', pattern: '*'

    input:
    tuple val(meta), path(sorted_bam), path(sorted_bai)
    path filter_script

    output:
    tuple val(meta), path("${meta.sample_id}.filtered.bam"), path("${meta.sample_id}.filtered.bam.bai"), emit: filtered
    path "${meta.sample_id}.filtered.flagstat.txt", emit: flagstat
    path "${meta.sample_id}.filter_metrics.tsv", emit: filter_metrics
    path "${meta.sample_id}.filter_steps.tsv", emit: filter_steps
    path "${meta.sample_id}.filter_records.tsv", emit: filter_records
    path "${meta.sample_id}.prefilter.summary.tsv", emit: diagnostic_summary
    path "${meta.sample_id}.prefilter.counts.tsv", emit: diagnostic_counts
    path "${meta.sample_id}.prefilter.mapq_sensitivity.tsv", emit: mapq_sensitivity
    path "${meta.sample_id}.prefilter.png", emit: diagnostic_png
    path "${meta.sample_id}.prefilter.pdf", emit: diagnostic_pdf
    tuple val(meta), path("${meta.sample_id}.filter_metrics.tsv"), path("${meta.sample_id}.filter_steps.tsv"), emit: report_inputs
    tuple val(meta), path("${meta.sample_id}.filtered.bam"), path("${meta.sample_id}.filter_metrics.tsv"), emit: fragment_inputs
    tuple val(meta), path("${meta.sample_id}.filtered.bam"), path("${meta.sample_id}.filtered.bam.bai"), path("${meta.sample_id}.filter_metrics.tsv"), emit: tss_inputs

    script:
    """
    set -euo pipefail

    cleanup() {
        rm -f \
            ${meta.sample_id}.collated.bam \
            ${meta.sample_id}.fixmate.bam \
            ${meta.sample_id}.fixmate.sorted.bam \
            ${meta.sample_id}.deduplicated.bam \
            ${meta.sample_id}.deduplicated.collated.bam \
            ${meta.sample_id}.filtered.unsorted.bam
    }
    trap cleanup EXIT

    samtools collate -@ ${task.cpus} -o ${meta.sample_id}.collated.bam ${sorted_bam}
    samtools fixmate -@ ${task.cpus} -m ${meta.sample_id}.collated.bam ${meta.sample_id}.fixmate.bam
    rm -f ${meta.sample_id}.collated.bam

    samtools sort -@ ${task.cpus} -o ${meta.sample_id}.fixmate.sorted.bam ${meta.sample_id}.fixmate.bam
    rm -f ${meta.sample_id}.fixmate.bam

    samtools markdup -@ ${task.cpus} ${meta.sample_id}.fixmate.sorted.bam ${meta.sample_id}.deduplicated.bam
    rm -f ${meta.sample_id}.fixmate.sorted.bam

    samtools collate -@ ${task.cpus} -o ${meta.sample_id}.deduplicated.collated.bam ${meta.sample_id}.deduplicated.bam
    python ${filter_script} \
        --input ${meta.sample_id}.deduplicated.collated.bam \
        --output ${meta.sample_id}.filtered.unsorted.bam \
        --metrics ${meta.sample_id}.filter_metrics.tsv \
        --steps ${meta.sample_id}.filter_steps.tsv \
        --record-metrics ${meta.sample_id}.filter_records.tsv \
        --diagnostics-prefix ${meta.sample_id}.prefilter \
        --mitochondrial-contig '${params.mitochondrial_contig}' \
        --max-nm ${params.max_nm} \
        --min-aligned-length ${params.min_aligned_length} \
        --min-mapq ${params.min_mapq} \
        --max-insert-size ${params.max_insert_size}
    samtools sort -@ ${task.cpus} -o ${meta.sample_id}.filtered.bam ${meta.sample_id}.filtered.unsorted.bam
    rm -f ${meta.sample_id}.deduplicated.bam
    rm -f ${meta.sample_id}.deduplicated.collated.bam ${meta.sample_id}.filtered.unsorted.bam

    samtools index -@ ${task.cpus} ${meta.sample_id}.filtered.bam
    samtools flagstat -@ ${task.cpus} ${meta.sample_id}.filtered.bam > ${meta.sample_id}.filtered.flagstat.txt
    """
}


process EXPORT_TN5_FRAGMENTS {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/fragments", mode: 'copy'

    input:
    tuple val(meta), path(filtered_bam), path(filtered_bai)
    path export_script

    output:
    tuple val(meta), path("${meta.sample_id}.fragments.tsv.gz"), emit: fragments
    path "${meta.sample_id}.fragments.tsv.gz.tbi", optional: true, emit: fragment_index

    script:
    """
    python ${export_script} \
        --input '${filtered_bam}' \
        --output '${meta.sample_id}.fragments.tsv.gz' \
        --sample '${meta.sample_id}' \
        --tn5-shift-plus ${params.tn5_shift_plus} \
        --tn5-shift-minus ${params.tn5_shift_minus}
    """
}


process BAM_COVERAGE {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/bigwig", mode: 'copy', pattern: '*.bw'

    input:
    tuple val(meta), path(filtered_bam), path(filtered_bai)

    output:
    tuple val(meta), path(filtered_bam), path(filtered_bai), path("${meta.sample_id}.CPM.bw"), emit: signal

    script:
    """
    bamCoverage \
        --bam ${filtered_bam} \
        --outFileName ${meta.sample_id}.CPM.bw \
        --outFileFormat bigwig \
        --normalizeUsing CPM \
        --binSize ${params.bigwig_bin_size} \
        --numberOfProcessors ${task.cpus}
    """
}


process DEEPTOOLS_QC {
    tag 'deeptools-qc'

    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(metas), path(filtered_bams), path(filtered_bais), path(bigwigs)
    path gene_annotation

    output:
    path 'deeptools', emit: reports
    val 'deeptools_complete', emit: complete

    script:
    def sample_labels = metas.collect { it.sample_id }.join(' ')
    def bam_args = filtered_bams.collect { "'${it.name}'" }.join(' ')
    def bigwig_args = bigwigs.collect { "'${it.name}'" }.join(' ')
    """
    set -euo pipefail
    mkdir -p deeptools/regions
    python /opt/dmagna-atac/bin/make_deeptools_regions.py \
        --annotation '${gene_annotation}' \
        --bam ${filtered_bams[0]} \
        --output deeptools/regions/gene_body.bed

    computeMatrix reference-point \
        --referencePoint TSS \
        --scoreFileName ${bigwig_args} \
        --regionsFileName deeptools/regions/gene_body.bed \
        --beforeRegionStartLength 2000 \
        --afterRegionStartLength 2000 \
        --binSize ${params.bigwig_bin_size} \
        --samplesLabel ${sample_labels} \
        --missingDataAsZero \
        --numberOfProcessors ${task.cpus} \
        --outFileName deeptools/tss_matrix.gz
    plotProfile \
        --matrixFile deeptools/tss_matrix.gz \
        --plotTitle 'ATAC-seq signal around gene TSS' \
        --outFileName deeptools/tss_profile.pdf
    plotHeatmap \
        --matrixFile deeptools/tss_matrix.gz \
        --plotTitle 'ATAC-seq signal around gene TSS' \
        --outFileName deeptools/tss_heatmap.pdf

    computeMatrix scale-regions \
        --scoreFileName ${bigwig_args} \
        --regionsFileName deeptools/regions/gene_body.bed \
        --beforeRegionStartLength 2000 \
        --afterRegionStartLength 2000 \
        --regionBodyLength 5000 \
        --binSize ${params.bigwig_bin_size} \
        --samplesLabel ${sample_labels} \
        --missingDataAsZero \
        --numberOfProcessors ${task.cpus} \
        --outFileName deeptools/gene_body_matrix.gz
    plotProfile \
        --matrixFile deeptools/gene_body_matrix.gz \
        --plotTitle 'ATAC-seq signal across gene bodies' \
        --outFileName deeptools/gene_body_profile.pdf
    plotHeatmap \
        --matrixFile deeptools/gene_body_matrix.gz \
        --plotTitle 'ATAC-seq signal across gene bodies' \
        --outFileName deeptools/gene_body_heatmap.pdf

    plotFingerprint \
        --bamfiles ${bam_args} \
        --labels ${sample_labels} \
        --skipZeros \
        --numberOfSamples ${params.fingerprint_bins} \
        --plotFile deeptools/fingerprint.pdf \
        --outRawCounts deeptools/fingerprint_counts.tsv
    """
}


process CALL_PEAKS {
    tag "${meta.sample_id}:${peak_mode}:${peak_strength}:${cutoff_type}"

    publishDir "${params.outdir}/peaks", mode: 'copy'

    input:
    tuple val(meta), path(filtered_bam), path(filtered_bai), val(deeptools_complete), val(peak_mode), val(peak_strength), val(cutoff_type), val(weak_cutoff), val(strong_cutoff)
    path peak_filter_script

    output:
    tuple val(meta), val(peak_mode), val(peak_strength), val(cutoff_type), path("${meta.sample_id}.${peak_mode}.${peak_strength}.${cutoff_type}.peak_results"), emit: peak_results

    script:
    def result_dir = "${meta.sample_id}.${peak_mode}.${peak_strength}.${cutoff_type}.peak_results"
    def run_name = "${meta.sample_id}_${peak_mode}_${peak_strength}_${cutoff_type}"
    if (peak_mode == 'narrow') {
        return """
        set -euo pipefail
        mkdir -p ${result_dir} macs3
        macs3 callpeak \
            -t ${filtered_bam} \
            -f BAMPE \
            -n ${run_name} \
            --outdir macs3 \
            --gsize ${params.macs_genome_size} \
            -q ${weak_cutoff} \
            ${params.extra_macs}

        if [[ -e macs3/${run_name}_peaks.narrowPeak ]]; then
            cp macs3/${run_name}_peaks.narrowPeak ${result_dir}/candidate.narrowPeak
        else
            : > ${result_dir}/candidate.narrowPeak
        fi
        if [[ -e macs3/${run_name}_summits.bed ]]; then
            cp macs3/${run_name}_summits.bed ${result_dir}/candidate.summits.bed
        else
            : > ${result_dir}/candidate.summits.bed
        fi
        python ${peak_filter_script} \
            --peaks ${result_dir}/candidate.narrowPeak \
            --summits ${result_dir}/candidate.summits.bed \
            --output ${result_dir} \
            --strength ${peak_strength} \
            --p-weak ${params.peak_p_weak} \
            --p-strong ${params.peak_p_strong} \
            --q-weak ${weak_cutoff} \
            --q-strong ${strong_cutoff}
        if [[ -s macs3/${run_name}_peaks.xls ]]; then
            cp macs3/${run_name}_peaks.xls ${result_dir}/${run_name}_peaks.xls
        fi
        """
    }
    def cutoff_flag = cutoff_type == 'p' ? '-p' : '-q'
    def macs_mode_args = "--broad ${cutoff_flag} ${strong_cutoff} --broad-cutoff ${weak_cutoff}"
    def candidate_extension = 'broadPeak'
    def candidate_file = "${result_dir}/candidate.${candidate_extension}"
    """
    set -euo pipefail
    mkdir -p ${result_dir} macs3
    macs3 callpeak \
        -t ${filtered_bam} \
        -f BAMPE \
        -n ${run_name} \
        --outdir macs3 \
        --gsize ${params.macs_genome_size} \
        ${macs_mode_args} \
        ${params.extra_macs}

    if [[ -s macs3/${run_name}_peaks.${candidate_extension} ]]; then
        cp macs3/${run_name}_peaks.${candidate_extension} ${candidate_file}
    else
        : > ${candidate_file}
    fi
    if [[ '${peak_strength}' == 'weak' || '${peak_strength}' == 'both' ]]; then
        if [[ -s macs3/${run_name}_peaks.broadPeak ]]; then
            cp macs3/${run_name}_peaks.broadPeak ${result_dir}/weak.broadPeak
        else
            : > ${result_dir}/weak.broadPeak
        fi
    fi
    if [[ '${peak_strength}' == 'strong' || '${peak_strength}' == 'both' ]]; then
        if [[ -s macs3/${run_name}_peaks.gappedPeak ]]; then
            cp macs3/${run_name}_peaks.gappedPeak ${result_dir}/strong.gappedPeak
        else
            : > ${result_dir}/strong.gappedPeak
        fi
    fi

    if [[ -s macs3/${run_name}_peaks.xls ]]; then
        cp macs3/${run_name}_peaks.xls ${result_dir}/${run_name}_peaks.xls
    fi
    """
}


process FILTERING_REPORT {
    tag 'run-level-filtering'

    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(metas), path(metrics), path(steps)
    path report_script

    output:
    path 'filtering', emit: reports

    script:
    def metric_files = metrics instanceof List ? metrics : [metrics]
    def step_files = steps instanceof List ? steps : [steps]
    def manifest = groovy.json.JsonOutput.toJson([
        samples: metas.withIndex().collect { meta, index ->
            [sample_id: meta.sample_id, metrics: metric_files[index].name, steps: step_files[index].name]
        },
        settings: [adapter_r1: params.adapter_r1, adapter_r2: params.adapter_r2,
                   min_length: params.min_length, max_nm: params.max_nm,
                   min_aligned_length: params.min_aligned_length, min_mapq: params.min_mapq,
                   max_insert_size: params.max_insert_size,
                   mitochondrial_contig: params.mitochondrial_contig],
    ])
    """
    cat > filtering_manifest.json <<'REPORT_MANIFEST'
    ${manifest}
    REPORT_MANIFEST
    python ${report_script} --manifest filtering_manifest.json --output filtering
    """
}


process FRAGMENT_QC_REPORT {
    tag 'run-level-fragment-qc'

    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(metas), path(bams), path(metrics)
    tuple val(peak_metas), path(peak_dirs)
    path report_script

    output:
    path 'fragment_qc', emit: reports

    script:
    def bam_files = bams instanceof List ? bams : [bams]
    def metric_files = metrics instanceof List ? metrics : [metrics]
    def peak_files = peak_dirs instanceof List ? peak_dirs : [peak_dirs]
    def peak_paths = [:]
    peak_metas.eachWithIndex { peak, index ->
        if (peak.mode == 'narrow' && peak.strength in ['strong', 'both']) {
            peak_paths[peak.sample_id] = "${peak_files[index].name}/strong.narrowPeak"
        }
    }
    def manifest = groovy.json.JsonOutput.toJson([
        samples: metas.withIndex().collect { meta, index ->
            [sample_id: meta.sample_id, bam: bam_files[index].name,
             metrics: metric_files[index].name, peaks: peak_paths[meta.sample_id]]
        },
        max_insert_size: 2000,
        settings: [peak_mode: params.peak_mode, peak_strength: params.peak_strength,
                   peak_p_strong: params.peak_p_strong, peak_q_strong: params.peak_q_strong],
    ])
    """
    cat > fragment_manifest.json <<'REPORT_MANIFEST'
    ${manifest}
    REPORT_MANIFEST
    python ${report_script} --manifest fragment_manifest.json --output fragment_qc
    """
}


process PREPARE_TSS_REGIONS {
    tag 'common-tss-regions'

    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(meta), path(filtered_bam), path(filtered_bai)
    path annotation
    path tss_script
    path regions_script

    output:
    path 'tss_regions', emit: regions

    script:
    """
    python ${tss_script} prepare \
        --annotation '${annotation}' --bam '${filtered_bam}' \
        --mitochondrial-contig '${params.mitochondrial_contig}' \
        --flank ${params.tss_flank} --background-width ${params.tss_background_width} \
        --center-half-width ${params.tss_center_half_width} --output tss_regions
    """
}


process TSS_QC {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/qc/tss", mode: 'copy'

    input:
    tuple val(meta), path(filtered_bam), path(filtered_bai), path(filter_metrics)
    path regions
    path tss_script
    path regions_script

    output:
    tuple val(meta), path("${meta.sample_id}.tss_qc"), emit: reports

    script:
    """
    python ${tss_script} sample --sample '${meta.sample_id}' \
        --bam '${filtered_bam}' --filter-metrics '${filter_metrics}' \
        --regions '${regions}' --output '${meta.sample_id}.tss_qc' \
        --tn5-shift-plus ${params.tn5_shift_plus} --tn5-shift-minus ${params.tn5_shift_minus}
    """
}


process LIBRARY_QC_REPORT {
    tag 'library-qc-overview'

    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    tuple val(metas), path(tss_dirs)
    path fragment_qc
    path report_script

    output:
    path 'library_qc', emit: reports

    script:
    def directories = tss_dirs instanceof List ? tss_dirs : [tss_dirs]
    def manifest = groovy.json.JsonOutput.toJson([
        samples: metas.withIndex().collect { meta, index ->
            [sample_id: meta.sample_id, clone: meta.clone ?: '', treatment: meta.treatment ?: '',
             replicate: meta.replicate ?: '', batch: meta.batch ?: '', tss_qc: directories[index].name]
        },
        fragment_qc: fragment_qc.name,
        tss_plot_smoothing: params.tss_plot_smoothing,
    ])
    """
    cat > library_manifest.json <<'REPORT_MANIFEST'
    ${manifest}
    REPORT_MANIFEST
    python ${report_script} --manifest library_manifest.json --output library_qc
    """
}


process MULTIQC_SUMMARY {
    tag 'run-level-qc'

    publishDir "${params.outdir}/qc", mode: 'copy'

    input:
    path raw_qc
    path trimmed_qc
    path cutadapt_reports
    path alignment_reports
    path peak_reports
    path deeptools_reports
    path filtering_report
    path library_qc_report
    path multiqc_config_script

    output:
    path 'multiqc', emit: multiqc

    script:
    """
    set -euo pipefail
    mkdir -p multiqc
    python ${multiqc_config_script} \
        --root . \
        --output multiqc/multiqc_config.json \
        --manifest multiqc/fastqc_labels.tsv
    multiqc . \
        --config multiqc/multiqc_config.json \
        --force \
        --outdir multiqc \
        --filename multiqc_report.html
    """
}


process SOFTWARE_VERSIONS {
    tag 'software-versions'

    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    val trigger

    output:
    path 'software_versions.yml'

    script:
    """
    {
        echo 'fastqc: "'\$(fastqc --version 2>&1 | head -n 1)'"'
        echo 'cutadapt: "'\$(cutadapt --version 2>&1 | head -n 1)'"'
        echo 'bwa-mem2: "'\$(bwa-mem2 version 2>&1 | head -n 1)'"'
        echo 'samtools: "'\$(samtools --version 2>&1 | head -n 1)'"'
        echo 'macs3: "'\$(macs3 --version 2>&1 | head -n 1)'"'
        echo 'multiqc: "'\$(multiqc --version 2>&1 | head -n 1)'"'
        echo 'deepTools: "'\$(bamCoverage --version 2>&1 | head -n 1)'"'
        echo 'pysam: "'\$(python -c 'import pysam; print(pysam.__version__)')'"'
    } > software_versions.yml
    """
}


process MAKE_PHASE1_MANIFEST {
    tag 'phase1-manifest'

    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path validated_samplesheet
    path reference_manifest
    path multiqc_report
    path software_versions
    val pipeline_version
    path manifest_script

    output:
    path 'phase1_manifest.json', emit: manifest
    path 'phase1_approval.template.json', emit: approval_template

    script:
    def run_settings = groovy.json.JsonOutput.toJson([
        min_length: params.min_length,
        adapter_r1: params.adapter_r1,
        adapter_r2: params.adapter_r2,
        extra_cutadapt: params.extra_cutadapt,
        extra_bwa: params.extra_bwa,
        extra_macs: params.extra_macs,
        min_aligned_length: params.min_aligned_length,
        min_mapq: params.min_mapq,
        max_nm: params.max_nm,
        max_insert_size: params.max_insert_size,
        tn5_shift_plus: params.tn5_shift_plus,
        tn5_shift_minus: params.tn5_shift_minus,
        mitochondrial_contig: params.mitochondrial_contig,
        macs_genome_size: params.macs_genome_size,
        bigwig_bin_size: params.bigwig_bin_size,
        fingerprint_bins: params.fingerprint_bins,
        peak_mode: params.peak_mode,
        peak_strength: params.peak_strength,
        peak_p_weak: params.peak_p_weak,
        peak_p_strong: params.peak_p_strong,
        peak_q_weak: params.peak_q_weak,
        peak_q_strong: params.peak_q_strong,
        tss_flank: params.tss_flank,
        tss_background_width: params.tss_background_width,
        tss_center_half_width: params.tss_center_half_width,
        tss_plot_smoothing: params.tss_plot_smoothing,
    ])
    """
    cat > phase1_settings.json <<'PHASE1_SETTINGS'
    ${run_settings}
    PHASE1_SETTINGS
    python ${manifest_script} \
        --sample-sheet '${validated_samplesheet}' \
        --reference-manifest '${reference_manifest}' \
        --multiqc-report '${multiqc_report}/multiqc_report.html' \
        --software-versions '${software_versions}' \
        --settings phase1_settings.json \
        --output-manifest phase1_manifest.json \
        --approval-template phase1_approval.template.json \
        --pipeline-version '${pipeline_version}'
    """
}


process VALIDATE_MOTIFS {
    tag 'footprint-motifs'

    publishDir "${params.outdir}/pipeline_info", mode: 'copy'

    input:
    path motifs
    path approved

    output:
    path 'footprint_motifs.jaspar', emit: validated_motifs
    val 'motifs_validated', emit: complete

    script:
    """
    TOBIAS FormatMotifs \
        --input '${motifs}' \
        --output footprint_motifs.jaspar \
        --format jaspar
    test -s footprint_motifs.jaspar
    """
}


process CHECK_QC_APPROVAL {
    tag 'phase1-approval-gate'

    input:
    path approval
    path phase1_manifest
    path validator_script

    output:
    path 'phase2_approved.json', emit: approved

    script:
    """
    python ${validator_script} \
        --approval '${approval}' \
        --manifest '${phase1_manifest}' \
        --output phase2_approved.json
    """
}


process TOBIAS_TFBSCAN {
    tag 'motif-scan'

    publishDir "${params.outdir}/phase2/tobias", mode: 'copy'

    input:
    path reference
    path fragment_qc
    path motifs
    path approved

    output:
    path 'tfbs', emit: sites

    script:
    """
    set -euo pipefail
    peak_file='${fragment_qc}/union_strong_peaks.bed'
    [[ -s "\$peak_file" ]] || { echo 'No shared strong narrow peaks are available for TOBIAS.' >&2; exit 2; }
    TOBIAS TFBScan \
        --fasta '${reference}' \
        --regions "\$peak_file" \
        --motifs '${motifs}' \
        --outdir tfbs \
        --cores ${task.cpus}
    """
}


process TOBIAS_PER_LIBRARY {
    tag "${meta.sample_id}"

    publishDir "${params.outdir}/phase2/tobias/${meta.sample_id}", mode: 'copy'

    input:
    tuple val(meta), path(filtered_bam), path(filtered_bai)
    path reference
    path fragment_qc
    path tfbs
    path approved

    output:
    tuple val(meta), path('tobias_results'), emit: reports

    script:
    """
    set -euo pipefail
    peak_file='${fragment_qc}/union_strong_peaks.bed'
    mkdir -p tobias_results/atacorrect tobias_results/plots
    TOBIAS ATACorrect \
        --bam '${filtered_bam}' \
        --genome '${reference}' \
        --peaks "\$peak_file" \
        --read_shift ${params.tn5_shift_plus} -${params.tn5_shift_minus} \
        --drop-chroms '${params.mitochondrial_contig}' \
        --outdir tobias_results/atacorrect \
        --prefix '${meta.sample_id}' \
        --cores ${task.cpus}
    corrected_bw=\$(find tobias_results/atacorrect -type f -name '*_corrected.bw' -print -quit)
    [[ -n "\$corrected_bw" ]] || { echo 'TOBIAS ATACorrect did not create a corrected bigWig.' >&2; exit 2; }
    expected_corrected_bw='tobias_results/atacorrect/${meta.sample_id}_corrected.bw'
    if [[ "\$corrected_bw" != "\$expected_corrected_bw" ]]; then
        mv "\$corrected_bw" "\$expected_corrected_bw"
    fi
    corrected_bw="\$expected_corrected_bw"
    TOBIAS ScoreBigwig \
        --signal "\$corrected_bw" \
        --regions "\$peak_file" \
        --output 'tobias_results/${meta.sample_id}_footprints.bw' \
        --cores ${task.cpus}
    fragment_count=\$(samtools view -c -f 65 '${filtered_bam}')
    mapfile -t motif_beds < <(find '${tfbs}' -type f -name '*.bed' | sort)
    ((\${#motif_beds[@]} > 0)) || { echo 'TOBIAS TFBScan produced no motif-site BED files.' >&2; exit 2; }
    for motif_bed in "\${motif_beds[@]}"; do
        motif_name=\$(basename "\$motif_bed" .bed)
        TOBIAS PlotAggregate \
            --TFBS "\$motif_bed" \
            --signals "\$corrected_bw" \
            --output "tobias_results/plots/${meta.sample_id}.\$motif_name.footprints.pdf" \
            --flank 100 \
            --share-y both \
            --title '${meta.sample_id}: '"\$motif_name"' ('"\$fragment_count"' retained fragments)'
    done
    printf 'sample_id\tretained_fragments\n%s\t%s\n' '${meta.sample_id}' "\$fragment_count" \
        > 'tobias_results/${meta.sample_id}.fragment_count.tsv'
    """
}


process TOBIAS_AGGREGATE {
    tag 'cross-sample-footprints'

    publishDir "${params.outdir}/phase2/tobias/comparison", mode: 'copy'

    input:
    tuple val(metas), path(corrected_bws)
    path tfbs
    path approved

    output:
    path 'tobias_comparison', emit: reports

    script:
    def signals = corrected_bws instanceof List ? corrected_bws : [corrected_bws]
    def signal_args = signals.collect { "'${it.name}'" }.join(' ')
    def sample_labels = metas.collect { it.sample_id }.join(', ')
    """
    set -euo pipefail
    mkdir -p tobias_comparison
    mapfile -t motif_beds < <(find '${tfbs}' -type f -name '*.bed' | sort)
    ((\${#motif_beds[@]} > 0)) || { echo 'TOBIAS TFBScan produced no motif-site BED files.' >&2; exit 2; }
    for motif_bed in "\${motif_beds[@]}"; do
        motif_name=\$(basename "\$motif_bed" .bed)
        TOBIAS PlotAggregate \
            --TFBS "\$motif_bed" \
            --signals ${signal_args} \
            --output "tobias_comparison/\$motif_name.footprints_across_samples.pdf" \
            --flank 100 \
            --share-y both \
            --title 'ATAC footprints across samples: ${sample_labels} / '"\$motif_name"
    done
    cp '${approved}' tobias_comparison/phase2_approval.json
    printf 'samples\t%s\n' '${sample_labels}' \
        > tobias_comparison/samples.tsv
    """
}


workflow {
    if (!(params.phase in ['qc', 'analysis'])) {
        error "Invalid --phase '${params.phase}': choose qc or analysis"
    }
    if (!params.samplesheet) {
        error "Missing --samplesheet"
    }
    if (!params.species_name || params.species_name.toString().trim() in ['', 'unspecified']) {
        error "Set --species_name in the selected species configuration"
    }
    if (!params.genome_name || params.genome_name.toString().trim() in ['', 'unspecified']) {
        error "Set --genome_name to the selected assembly name or accession"
    }
    if (!params.reference_fasta) {
        error "Missing --reference_fasta: provide the genome assembly FASTA for the selected species"
    }
    if (!params.bwa_index_dir) {
        error "Missing --bwa_index_dir: provide the directory containing the BWA-MEM2 index files"
    }
    if (!params.gene_annotation) {
        error "Missing --gene_annotation: provide a GFF3 or GTF matching the reference FASTA"
    }
    if (!params.mitochondrial_contig) {
        error "Missing --mitochondrial_contig: provide the mitochondrial contig name for this reference"
    }
    if (!params.macs_genome_size) {
        error "Missing --macs_genome_size: provide the effective genome size selected for this reference"
    }
    if (!params.container) {
        error "Missing --container: provide the versioned Apptainer SIF image"
    }
    def filter_settings = [:]
    [min_length: params.min_length, min_aligned_length: params.min_aligned_length,
     min_mapq: params.min_mapq, max_nm: params.max_nm,
     max_insert_size: params.max_insert_size, tn5_shift_plus: params.tn5_shift_plus,
     tn5_shift_minus: params.tn5_shift_minus, bigwig_bin_size: params.bigwig_bin_size,
     fingerprint_bins: params.fingerprint_bins].each { key, value ->
        try {
            filter_settings[key] = Integer.parseInt(value.toString())
        } catch (NumberFormatException e) {
            error "${key} must be an integer"
        }
    }
    if (filter_settings.min_length < 1 || filter_settings.min_aligned_length < 1 ||
        filter_settings.min_mapq < 0 || filter_settings.min_mapq > 254 || filter_settings.max_nm < 0 ||
        filter_settings.max_insert_size < 1 || filter_settings.tn5_shift_plus < 0 ||
        filter_settings.tn5_shift_minus < 0 || filter_settings.bigwig_bin_size < 1 ||
        filter_settings.fingerprint_bins < 1) {
        error "Read lengths, insert size, bin counts, and MAPQ must be within their valid positive ranges; Tn5 shifts and NM limit must be nonnegative"
    }
    if (params.phase == 'analysis' && !params.qc_approval) {
        error "Phase 2 requires --qc_approval copied from the Phase 1 approval template after QC review"
    }
    if (params.phase == 'analysis' && !params.footprint_motifs) {
        error "Phase 2 requires --footprint_motifs in JASPAR or MEME format; select a species-relevant motif set"
    }
    if (!(params.peak_mode in ['narrow', 'broad', 'both'])) {
        error "Invalid --peak_mode '${params.peak_mode}': choose narrow, broad, or both"
    }
    if (!(params.peak_strength in ['weak', 'strong', 'both'])) {
        error "Invalid --peak_strength '${params.peak_strength}': choose weak, strong, or both"
    }
    if (params.phase == 'analysis' &&
        (!(params.peak_mode in ['narrow', 'both']) || !(params.peak_strength in ['strong', 'both']))) {
        error "Phase 2 TOBIAS requires strong narrow peaks; choose --peak_mode narrow or both and --peak_strength strong or both"
    }
    def peak_p_weak
    def peak_p_strong
    def peak_q_weak
    def peak_q_strong
    try {
        peak_p_weak = new BigDecimal(params.peak_p_weak.toString())
        peak_p_strong = new BigDecimal(params.peak_p_strong.toString())
        peak_q_weak = new BigDecimal(params.peak_q_weak.toString())
        peak_q_strong = new BigDecimal(params.peak_q_strong.toString())
    } catch (NumberFormatException e) {
        error "Peak p/q cutoffs must be numeric values"
    }
    if (!(peak_p_weak > 0 && peak_p_weak < 1 && peak_p_strong > 0 && peak_p_strong < 1)) {
        error "Peak p-value cutoffs must be between 0 and 1"
    }
    if (!(peak_q_weak > 0 && peak_q_weak < 1 && peak_q_strong > 0 && peak_q_strong < 1)) {
        error "Peak q-value cutoffs must be between 0 and 1"
    }
    if (!(peak_p_strong < peak_p_weak && peak_q_strong < peak_q_weak)) {
        error "Strong p/q cutoffs must be more stringent (lower) than weak cutoffs"
    }

    def tss_settings = [:]
    [flank: params.tss_flank, background: params.tss_background_width,
     center: params.tss_center_half_width, smoothing: params.tss_plot_smoothing].each { key, value ->
        try {
            tss_settings[key] = Integer.parseInt(value.toString())
        } catch (NumberFormatException e) {
            error "TSS window settings must be integers"
        }
    }
    if (tss_settings.flank < 1 || tss_settings.background < 1 || tss_settings.background > tss_settings.flank ||
        tss_settings.center < 0 || tss_settings.center >= tss_settings.flank - tss_settings.background ||
        tss_settings.smoothing < 1 || tss_settings.smoothing % 2 != 1 || tss_settings.smoothing > 2 * tss_settings.flank + 1) {
        error "Invalid TSS settings: use nonoverlapping center/background windows and a positive odd smoothing width within the TSS window"
    }

    samplesheet_ch = Channel.fromPath(params.samplesheet, checkIfExists: true)
    reference_ch = Channel.fromPath(params.reference_fasta, checkIfExists: true).first()
    bwa_index_ch = Channel.fromPath(
        "${params.bwa_index_dir}/*",
        type: 'file',
        checkIfExists: true,
    ).collect()
    gene_annotation_ch = Channel.fromPath(params.gene_annotation, checkIfExists: true).first()

    if (params.phase == 'analysis') {
        motifs_ch = Channel.fromPath(params.footprint_motifs, checkIfExists: true).first()
    }

    VALIDATE_INPUT(
        samplesheet_ch,
        Channel.value(file("${projectDir}/bin/validate_samplesheet.py", checkIfExists: true)),
    )
    VALIDATE_REFERENCE(
        reference_ch,
        gene_annotation_ch,
        bwa_index_ch,
        Channel.value(file("${projectDir}/bin/validate_reference.py", checkIfExists: true)),
    )

    sample_rows = VALIDATE_INPUT.out.validated_samplesheet
        .splitCsv(header: true)
        .map { row ->
            def meta = [
                sample_id: row.sample_id,
                clone: row.clone ?: '',
                treatment: row.treatment ?: '',
                replicate: row.replicate ?: '',
                batch: row.batch ?: '',
            ]
            tuple(meta, file(row.fastq_1), file(row.fastq_2))
        }
        .groupTuple(by: 0)

    RAW_FASTQC(sample_rows)
    TRIM_READS(sample_rows)
    TRIMMED_FASTQC(TRIM_READS.out.trimmed)
    ALIGN_READS(TRIM_READS.out.trimmed, reference_ch, bwa_index_ch,
                VALIDATE_REFERENCE.out.complete)
    FILTER_BAM(ALIGN_READS.out.aligned, Channel.value(file("${projectDir}/bin/filter_paired_alignments.py", checkIfExists: true)))
    EXPORT_TN5_FRAGMENTS(
        FILTER_BAM.out.filtered,
        Channel.value(file("${projectDir}/bin/export_tn5_fragments.py", checkIfExists: true)),
    )
    filtering_report_inputs = FILTER_BAM.out.report_inputs
        .collect(flat: false)
        .map { rows ->
            def ordered = rows.sort { first, second -> first[0].sample_id <=> second[0].sample_id }
            tuple(ordered.collect { it[0] }, ordered.collect { it[1] }, ordered.collect { it[2] })
        }
    FILTERING_REPORT(filtering_report_inputs, Channel.value(file("${projectDir}/bin/make_filtering_report.py", checkIfExists: true)))
    PREPARE_TSS_REGIONS(
        FILTER_BAM.out.filtered.first(),
        gene_annotation_ch,
        Channel.value(file("${projectDir}/bin/make_tss_qc.py", checkIfExists: true)),
        Channel.value(file("${projectDir}/bin/make_deeptools_regions.py", checkIfExists: true)),
    )
    TSS_QC(
        FILTER_BAM.out.tss_inputs,
        PREPARE_TSS_REGIONS.out.regions.first(),
        Channel.value(file("${projectDir}/bin/make_tss_qc.py", checkIfExists: true)),
        Channel.value(file("${projectDir}/bin/make_deeptools_regions.py", checkIfExists: true)),
    )
    BAM_COVERAGE(FILTER_BAM.out.filtered)

    deeptools_inputs = BAM_COVERAGE.out.signal
        .collect(flat: false)
        .map { rows ->
            tuple(
                rows.collect { it[0] },
                rows.collect { it[1] },
                rows.collect { it[2] },
                rows.collect { it[3] },
            )
        }
    DEEPTOOLS_QC(deeptools_inputs, gene_annotation_ch)
    peak_modes = params.peak_mode == 'both' ? ['narrow', 'broad'] : [params.peak_mode]
    peak_configs = []
    peak_modes.each { mode ->
        if (mode == 'narrow') {
            peak_configs << [mode: mode, strength: params.peak_strength, type: 'pq', weak: peak_q_weak, strong: peak_q_strong]
        } else {
            ['p', 'q'].each { type ->
                def weak = type == 'p' ? peak_p_weak : peak_q_weak
                def strong = type == 'p' ? peak_p_strong : peak_q_strong
                peak_configs << [mode: mode, strength: params.peak_strength, type: type, weak: weak, strong: strong]
            }
        }
    }

    peak_inputs = FILTER_BAM.out.filtered.combine(DEEPTOOLS_QC.out.complete)
        .flatMap { row ->
            peak_configs.collect { config ->
                tuple(row[0], row[1], row[2], row[3], config.mode, config.strength, config.type, config.weak, config.strong)
            }
        }
    CALL_PEAKS(peak_inputs, Channel.value(file("${projectDir}/bin/filter_narrow_peaks.py", checkIfExists: true)))

    fragment_report_inputs = FILTER_BAM.out.fragment_inputs
        .collect(flat: false)
        .map { rows ->
            def ordered = rows.sort { first, second -> first[0].sample_id <=> second[0].sample_id }
            tuple(ordered.collect { it[0] }, ordered.collect { it[1] }, ordered.collect { it[2] })
        }
    fragment_peak_inputs = CALL_PEAKS.out.peak_results
        .collect(flat: false)
        .map { rows ->
            tuple(
                rows.collect { [sample_id: it[0].sample_id, mode: it[1], strength: it[2], type: it[3]] },
                rows.collect { it[4] },
            )
        }
    FRAGMENT_QC_REPORT(
        fragment_report_inputs,
        fragment_peak_inputs,
        Channel.value(file("${projectDir}/bin/make_fragment_qc.py", checkIfExists: true)),
    )
    library_tss_inputs = TSS_QC.out.reports
        .collect(flat: false)
        .map { rows ->
            def ordered = rows.sort { first, second -> first[0].sample_id <=> second[0].sample_id }
            tuple(ordered.collect { it[0] }, ordered.collect { it[1] })
        }
    LIBRARY_QC_REPORT(
        library_tss_inputs,
        FRAGMENT_QC_REPORT.out.reports,
        Channel.value(file("${projectDir}/bin/make_library_qc.py", checkIfExists: true)),
    )

    MULTIQC_SUMMARY(
        RAW_FASTQC.out.raw_qc.map { meta, report_dir -> report_dir }.collect(),
        TRIMMED_FASTQC.out.trimmed_qc.map { meta, report_dir -> report_dir }.collect(),
        TRIM_READS.out.cutadapt_report.collect(),
        FILTER_BAM.out.flagstat.collect(),
        CALL_PEAKS.out.peak_results.map { meta, mode, strength, type, result_dir -> result_dir }.collect(),
        DEEPTOOLS_QC.out.reports,
        FILTERING_REPORT.out.reports,
        LIBRARY_QC_REPORT.out.reports,
        Channel.value(file("${projectDir}/bin/make_multiqc_config.py", checkIfExists: true)),
    )
    SOFTWARE_VERSIONS(Channel.value(true))
    MAKE_PHASE1_MANIFEST(
        VALIDATE_INPUT.out.validated_samplesheet,
        VALIDATE_REFERENCE.out.manifest,
        MULTIQC_SUMMARY.out.multiqc,
        SOFTWARE_VERSIONS.out,
        Channel.value(workflow.manifest.version),
        Channel.value(file("${projectDir}/bin/make_phase1_manifest.py", checkIfExists: true)),
    )

    if (params.phase == 'analysis') {
        approval_ch = Channel.fromPath(params.qc_approval, checkIfExists: true).first()
        CHECK_QC_APPROVAL(
            approval_ch,
            MAKE_PHASE1_MANIFEST.out.manifest,
            Channel.value(file("${projectDir}/bin/validate_qc_approval.py", checkIfExists: true)),
        )
        VALIDATE_MOTIFS(motifs_ch, CHECK_QC_APPROVAL.out.approved.first())
        TOBIAS_TFBSCAN(
            reference_ch,
            FRAGMENT_QC_REPORT.out.reports,
            VALIDATE_MOTIFS.out.validated_motifs,
            CHECK_QC_APPROVAL.out.approved,
        )
        TOBIAS_PER_LIBRARY(
            FILTER_BAM.out.filtered,
            reference_ch,
            FRAGMENT_QC_REPORT.out.reports.first(),
            TOBIAS_TFBSCAN.out.sites.first(),
            CHECK_QC_APPROVAL.out.approved.first(),
        )
        corrected_signal_inputs = TOBIAS_PER_LIBRARY.out.reports
            .map { meta, result_dir ->
                tuple(meta, file("${result_dir}/atacorrect/${meta.sample_id}_corrected.bw"))
            }
            .collect(flat: false)
            .map { rows ->
                def ordered = rows.sort { first, second -> first[0].sample_id <=> second[0].sample_id }
                tuple(ordered.collect { it[0] }, ordered.collect { it[1] })
            }
        TOBIAS_AGGREGATE(
            corrected_signal_inputs,
            TOBIAS_TFBSCAN.out.sites.first(),
            CHECK_QC_APPROVAL.out.approved.first(),
        )
    }
}
