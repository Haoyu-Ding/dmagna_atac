#!/bin/bash -l
#SBATCH --clusters=wice
#SBATCH --account=lp_svbelleghem
#SBATCH --partition=batch
#SBATCH --job-name=dmagna-atac
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=haoyu.ding@student.kuleuven.be

set -euo pipefail

module load Nextflow/25.04.8
module load RAPIDS/23.06-cuda11.8-runtime-ubuntu22.04-py3.10-apptainer-jupyter-1.24.0

die() {
    echo "ERROR: $*" >&2
    exit 1
}

PROJECT_ROOT="${PROJECT_ROOT:-$HOME/dmagna_atac}"
DATA_ROOT="${VSC_DATA:?VSC_DATA is not set}"
SCRATCH_ROOT="${VSC_SCRATCH:?VSC_SCRATCH is not set}"
READS_ROOT="$SCRATCH_ROOT/dmagna_atac/reads"
ACCOUNT="${SLURM_JOB_ACCOUNT:-}"
PIPELINE_PARTITION="${SLURM_JOB_PARTITION:-batch}"

[[ -n "$ACCOUNT" ]] || die "No Slurm account found; submit with --account=<account>"
[[ "$ACCOUNT" != "YOUR_ACCOUNT" ]] || die "Replace YOUR_ACCOUNT in the #SBATCH --account line before submission"

SIF="${SIF:-$DATA_ROOT/dmagna_atac/containers/dmagna-atac-0.4.0.sif}"
SAMPLESHEET="${SAMPLESHEET:-$DATA_ROOT/dmagna_atac/metadata/samplesheet.csv}"
REFERENCE_FASTA="${REFERENCE_FASTA:-$DATA_ROOT/dmagna_atac/reference/GCA_030254905.1/dmagna_GCA_030254905.1.fa}"
BWA_INDEX_DIR="${BWA_INDEX_DIR:-$DATA_ROOT/dmagna_atac/reference/GCA_030254905.1/index}"
GENE_ANNOTATION="${GENE_ANNOTATION:-$DATA_ROOT/dmagna_atac/reference/GCA_030254905.1/annotation.gff3.gz}"
ADAPTER_R1="${ADAPTER_R1:-CTGTCTCTTATACACATCT}"
ADAPTER_R2="${ADAPTER_R2:-CTGTCTCTTATACACATCT}"
PEAK_MODE="${PEAK_MODE:-narrow}"
PEAK_STRENGTH="${PEAK_STRENGTH:-both}"
PEAK_P_WEAK="${PEAK_P_WEAK:-1e-4}"
PEAK_P_STRONG="${PEAK_P_STRONG:-1e-5}"
PEAK_Q_WEAK="${PEAK_Q_WEAK:-0.10}"
PEAK_Q_STRONG="${PEAK_Q_STRONG:-0.05}"
OUTDIR="${OUTDIR:-$DATA_ROOT/dmagna_atac/results/run-002-nextera}"
WORK_DIR="${WORK_DIR:-$SCRATCH_ROOT/dmagna_atac/work}"

[[ -d "$PROJECT_ROOT" ]] || die "Project directory not found: $PROJECT_ROOT"
[[ -d "$READS_ROOT" ]] || die "Reads directory not found: $READS_ROOT"
[[ -r "$SIF" ]] || die "Container not readable: $SIF"
[[ -r "$SAMPLESHEET" ]] || die "Samplesheet not readable: $SAMPLESHEET"
[[ -r "$REFERENCE_FASTA" ]] || die "Reference FASTA not readable: $REFERENCE_FASTA"
[[ -r "$GENE_ANNOTATION" ]] || die "Matching GFF3/GTF annotation not readable: $GENE_ANNOTATION"
[[ -d "$BWA_INDEX_DIR" ]] || die "BWA index directory not found: $BWA_INDEX_DIR"

INDEX_PREFIX="$BWA_INDEX_DIR/$(basename "$REFERENCE_FASTA")"
compgen -G "${INDEX_PREFIX}.*" >/dev/null || die "No BWA index files found for $INDEX_PREFIX"

mkdir -p "$OUTDIR" "$WORK_DIR"

export NXF_HOME="${NXF_HOME:-$DATA_ROOT/dmagna_atac/nextflow}"
export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-$SCRATCH_ROOT/dmagna_atac/apptainer-cache}"
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-$SCRATCH_ROOT/dmagna_atac/apptainer-tmp}"
mkdir -p "$NXF_HOME" "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

echo "Starting dmagna_atac"
echo "Project: $PROJECT_ROOT"
echo "Container: $SIF"
echo "Account: $ACCOUNT"
echo "Pipeline partition: $PIPELINE_PARTITION"
echo "Output: $OUTDIR"

exec nextflow run "$PROJECT_ROOT" \
    -profile vsc \
    -resume \
    -work-dir "$WORK_DIR" \
    --samplesheet "$SAMPLESHEET" \
    --reference_fasta "$REFERENCE_FASTA" \
    --bwa_index_dir "$BWA_INDEX_DIR" \
    --gene_annotation "$GENE_ANNOTATION" \
    --adapter_r1 "$ADAPTER_R1" \
    --adapter_r2 "$ADAPTER_R2" \
    --peak_mode "$PEAK_MODE" \
    --peak_strength "$PEAK_STRENGTH" \
    --peak_p_weak "$PEAK_P_WEAK" \
    --peak_p_strong "$PEAK_P_STRONG" \
    --peak_q_weak "$PEAK_Q_WEAK" \
    --peak_q_strong "$PEAK_Q_STRONG" \
    --mitochondrial_contig 'CM058182.1' \
    --macs_genome_size '129954900' \
    --container "$SIF" \
    --outdir "$OUTDIR" \
    --slurm_account "$ACCOUNT" \
    --slurm_partition "$PIPELINE_PARTITION" \
    -process.containerOptions "--bind $READS_ROOT:$READS_ROOT"
