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
READS_ROOT="${READS_ROOT:-$SCRATCH_ROOT/dmagna_atac/reads}"
ACCOUNT="${SLURM_JOB_ACCOUNT:-}"
PIPELINE_PARTITION="${SLURM_JOB_PARTITION:-batch}"

[[ -n "$ACCOUNT" ]] || die "No Slurm account found; submit with --account=<account>"
[[ "$ACCOUNT" != "YOUR_ACCOUNT" ]] || die "Replace YOUR_ACCOUNT in the #SBATCH --account line before submission"

SIF="${SIF:-$DATA_ROOT/dmagna_atac/containers/dmagna-atac-0.5.0.sif}"
SAMPLESHEET="${SAMPLESHEET:-$DATA_ROOT/dmagna_atac/metadata/samplesheet.csv}"
REFERENCE_FASTA="${REFERENCE_FASTA:-$DATA_ROOT/dmagna_atac/reference/GCA_030254905.1/dmagna_GCA_030254905.1.fa}"
BWA_INDEX_DIR="${BWA_INDEX_DIR:-$DATA_ROOT/dmagna_atac/reference/GCA_030254905.1/index}"
GENE_ANNOTATION="${GENE_ANNOTATION:-$DATA_ROOT/dmagna_atac/reference/GCA_030254905.1/annotation.gff3.gz}"
SPECIES_CONFIG="${SPECIES_CONFIG:-$PROJECT_ROOT/conf/species/dmagna.config}"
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
PHASE="${PHASE:-qc}"
QC_APPROVAL="${QC_APPROVAL:-}"
FOOTPRINT_MOTIFS="${FOOTPRINT_MOTIFS:-}"

[[ -d "$PROJECT_ROOT" ]] || die "Project directory not found: $PROJECT_ROOT"
[[ -d "$READS_ROOT" ]] || die "Reads directory not found: $READS_ROOT"
[[ -r "$SIF" ]] || die "Container not readable: $SIF"
[[ -r "$SAMPLESHEET" ]] || die "Samplesheet not readable: $SAMPLESHEET"
[[ -r "$REFERENCE_FASTA" ]] || die "Reference FASTA not readable: $REFERENCE_FASTA"
[[ -r "$GENE_ANNOTATION" ]] || die "Matching GFF3/GTF annotation not readable: $GENE_ANNOTATION"
[[ -r "$SPECIES_CONFIG" ]] || die "Species config not readable: $SPECIES_CONFIG"
[[ -d "$BWA_INDEX_DIR" ]] || die "BWA index directory not found: $BWA_INDEX_DIR"
[[ "$PHASE" == "qc" || "$PHASE" == "analysis" ]] || die "PHASE must be qc or analysis"
if [[ "$PHASE" == "analysis" ]]; then
    [[ -r "$QC_APPROVAL" ]] || die "Set QC_APPROVAL to the reviewed Phase 1 approval JSON"
    [[ -r "$FOOTPRINT_MOTIFS" ]] || die "Set FOOTPRINT_MOTIFS to a species-relevant JASPAR or MEME motif file"
    [[ "$PEAK_MODE" == "narrow" || "$PEAK_MODE" == "both" ]] || die "Phase 2 requires strong narrow peaks; set PEAK_MODE=narrow or both"
    [[ "$PEAK_STRENGTH" == "strong" || "$PEAK_STRENGTH" == "both" ]] || die "Phase 2 requires PEAK_STRENGTH=strong or both"
fi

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

NEXTFLOW_ARGS=(nextflow run "$PROJECT_ROOT"
    -profile vsc \
    -c "$SPECIES_CONFIG" \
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
    --phase "$PHASE" \
    --container "$SIF" \
    --outdir "$OUTDIR" \
    --slurm_account "$ACCOUNT" \
    --slurm_partition "$PIPELINE_PARTITION" \
    -process.containerOptions "--bind $READS_ROOT:$READS_ROOT")

if [[ "$PHASE" == "analysis" ]]; then
    NEXTFLOW_ARGS+=(--qc_approval "$QC_APPROVAL" --footprint_motifs "$FOOTPRINT_MOTIFS")
fi

exec "${NEXTFLOW_ARGS[@]}"
