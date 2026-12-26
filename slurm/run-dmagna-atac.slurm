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

module load "${NEXTFLOW_MODULE:-Nextflow/25.04.8}"
module load "${APPTAINER_MODULE:-RAPIDS/23.06-cuda11.8-runtime-ubuntu22.04-py3.10-apptainer-jupyter-1.24.0}"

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

SIF="${SIF:-$DATA_ROOT/dmagna_atac/containers/dmagna-atac-0.6.0.sif}"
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
PHASE1_MANIFEST="${PHASE1_MANIFEST:-$OUTDIR/pipeline_info/phase1_manifest.json}"
PHASE2_MANIFEST="${PHASE2_MANIFEST:-$OUTDIR/phase2/phase2_manifest.json}"
MINIMUM_REPLICATE_SUPPORT="${MINIMUM_REPLICATE_SUPPORT:-2}"
CONSENSUS_PEAK_SET="${CONSENSUS_PEAK_SET:-strong}"
DIFFERENTIAL_DESIGN="${DIFFERENTIAL_DESIGN:-treatment}"
DIFFERENTIAL_CONTROL="${DIFFERENTIAL_CONTROL:-Control}"
DIFFERENTIAL_TREATED="${DIFFERENTIAL_TREATED:-Treated}"
DIFFERENTIAL_FDR="${DIFFERENTIAL_FDR:-0.05}"
DIFFERENTIAL_MINIMUM_COUNT="${DIFFERENTIAL_MINIMUM_COUNT:-10}"
MOTIF_SPECIES="${MOTIF_SPECIES:-}"
MOTIF_DATABASE_VERSION="${MOTIF_DATABASE_VERSION:-}"
MOTIF_DATABASE="${MOTIF_DATABASE:-${FOOTPRINT_MOTIFS:-}}"

case "$PHASE" in
    qc|phase1) PHASE=qc ;;
    signals|phase2|analysis) PHASE=signals ;;
    differential|phase3) PHASE=differential ;;
    *) die "PHASE must be qc, signals, or differential" ;;
esac
[[ -d "$PROJECT_ROOT" ]] || die "Project directory not found: $PROJECT_ROOT"
[[ -r "$SIF" ]] || die "Container not readable: $SIF"
[[ -r "$SPECIES_CONFIG" ]] || die "Species config not readable: $SPECIES_CONFIG"
if [[ "$PHASE" == "qc" ]]; then
    [[ -d "$READS_ROOT" ]] || die "Reads directory not found: $READS_ROOT"
    [[ -r "$SAMPLESHEET" ]] || die "Samplesheet not readable: $SAMPLESHEET"
    [[ -r "$REFERENCE_FASTA" ]] || die "Reference FASTA not readable: $REFERENCE_FASTA"
    [[ -r "$GENE_ANNOTATION" ]] || die "Matching annotation not readable: $GENE_ANNOTATION"
    [[ -d "$BWA_INDEX_DIR" ]] || die "BWA index directory not found: $BWA_INDEX_DIR"
    INDEX_PREFIX="$BWA_INDEX_DIR/$(basename "$REFERENCE_FASTA")"
    compgen -G "${INDEX_PREFIX}.*" >/dev/null || die "No BWA index files found for $INDEX_PREFIX"
elif [[ "$PHASE" == "signals" ]]; then
    [[ -r "$QC_APPROVAL" ]] || die "Set QC_APPROVAL to the reviewed Phase 1 approval JSON"
    [[ -r "$PHASE1_MANIFEST" ]] || die "Phase 1 manifest not readable: $PHASE1_MANIFEST"
    [[ -r "$REFERENCE_FASTA" ]] || die "Reference FASTA not readable: $REFERENCE_FASTA"
else
    [[ -r "$PHASE2_MANIFEST" ]] || die "Phase 2 manifest not readable: $PHASE2_MANIFEST"
fi
if [[ "$PHASE" != "qc" && -n "$MOTIF_DATABASE" ]]; then
    [[ -f "$MOTIF_DATABASE" && -r "$MOTIF_DATABASE" ]] || die "MOTIF_DATABASE must name a readable motif file"
fi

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
    --minimum_replicate_support "$MINIMUM_REPLICATE_SUPPORT" \
    --consensus_peak_set "$CONSENSUS_PEAK_SET" \
    --differential_design "$DIFFERENTIAL_DESIGN" \
    --differential_control "$DIFFERENTIAL_CONTROL" \
    --differential_treated "$DIFFERENTIAL_TREATED" \
    --differential_fdr "$DIFFERENTIAL_FDR" \
    --differential_minimum_count "$DIFFERENTIAL_MINIMUM_COUNT" \
    -process.containerOptions "--bind $DATA_ROOT:$DATA_ROOT,$SCRATCH_ROOT:$SCRATCH_ROOT")

if [[ "$PHASE" == "signals" ]]; then
    NEXTFLOW_ARGS+=(--qc_approval "$QC_APPROVAL" --phase1_manifest "$PHASE1_MANIFEST")
elif [[ "$PHASE" == "differential" ]]; then
    NEXTFLOW_ARGS+=(--phase2_manifest "$PHASE2_MANIFEST")
fi
if [[ "$PHASE" == "qc" && "$READS_ROOT" != "$SCRATCH_ROOT"/* ]]; then
    NEXTFLOW_ARGS+=(-process.containerOptions "--bind $DATA_ROOT:$DATA_ROOT,$SCRATCH_ROOT:$SCRATCH_ROOT,$READS_ROOT:$READS_ROOT")
fi
[[ -z "$MOTIF_DATABASE" ]] || NEXTFLOW_ARGS+=(--motif_database "$MOTIF_DATABASE")
[[ -z "$MOTIF_SPECIES" ]] || NEXTFLOW_ARGS+=(--motif_species "$MOTIF_SPECIES")
[[ -z "$MOTIF_DATABASE_VERSION" ]] || NEXTFLOW_ARGS+=(--motif_database_version "$MOTIF_DATABASE_VERSION")

exec "${NEXTFLOW_ARGS[@]}"
