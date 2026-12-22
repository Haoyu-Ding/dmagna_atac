# Running `dmagna_atac` on KU Leuven VSC

This document describes the first formal execution on VSC. The local computer is used for editing and Git synchronization only. FASTQ processing is submitted to the VSC Slurm scheduler.

## 1. Repository and storage layout

Keep the repository in the home directory and keep large data outside Git:

```text
$HOME/dmagna_atac/
    workflow code and configuration

$VSC_DATA/dmagna_atac/
    reference/
    metadata/
    containers/
    results/

$VSC_SCRATCH/dmagna_atac/
    reads/
    work/
    logs/
```

Create the directories once:

```bash
mkdir -p "$VSC_DATA/dmagna_atac"/{reference,metadata,containers,results}
mkdir -p "$VSC_SCRATCH/dmagna_atac"/{reads,work,logs,apptainer-tmp}
```

The `reference`, `metadata`, and `results` directories are long-term data. The `reads` and `work` directories are scratch data and must not be treated as backups.

## 2. Clone or update the repository

The repository is cloned into `$HOME`, not into the data or scratch directory:

```bash
cd "$HOME"
git clone https://github.com/Haoyu-Ding/dmagna_atac.git
cd dmagna_atac
```

For later updates:

```bash
cd "$HOME/dmagna_atac"
git pull --ff-only
```

## 3. Load the VSC software modules

This project targets the KU Leuven/UHasselt `wICE` cluster. Check the available module names first, then load explicit versions:

```bash
module spider Nextflow
module spider Apptainer
module load Nextflow/<available-version>
module load Apptainer/<available-version>
nextflow -version
apptainer --version
```

Do not put a guessed module version in the repository. Record the actual modules used in the run notes. VSC job scripts should use a login shell (`#!/bin/bash -l`) and load the required modules inside the job environment.

## 4. Prepare the Apptainer environment

For a one-off container build, use node-local temporary directories as recommended by VSC. The immutable SIF image itself is stored in `VSC_DATA`:

```bash
export APPTAINER_CACHEDIR="/tmp/$USER/apptainer_cachedir"
export APPTAINER_TMPDIR="/tmp/$USER/apptainer_tmpdir"
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"
```

The container source is the Apptainer definition committed in the repository:

```text
$HOME/dmagna_atac/containers/dmagna-atac.def
```

Check which Slurm credit account is available to you:

```bash
sam-balance
```

Choose the account shown by that command. Every KU Leuven Tier-2 job must specify a valid account. The `interactive` partition is appropriate for this one-off container build and allows up to eight cores.

Start an interactive wICE compute allocation, replacing `YOUR_ACCOUNT` with the account returned by `sam-balance`:

```bash
ACCOUNT='YOUR_ACCOUNT'

srun --account="$ACCOUNT" \
  --clusters=wice \
  --partition=interactive \
  --ntasks=1 \
  --cpus-per-task=4 \
  --mem=16G \
  --time=01:00:00 \
  --pty bash -l
```

Run the build inside the allocated shell:

```bash
cd "$HOME/dmagna_atac"
module load Apptainer/<available-version>

export APPTAINER_CACHEDIR="/tmp/$USER/apptainer_cachedir"
export APPTAINER_TMPDIR="/tmp/$USER/apptainer_tmpdir"
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"

apptainer build --fakeroot \
  "$VSC_DATA/dmagna_atac/containers/dmagna-atac-0.5.0.sif" \
  "$HOME/dmagna_atac/containers/dmagna-atac.def"
```

The `%test` section of the definition checks Python, FastQC, Cutadapt, BWA-MEM2, Samtools, MACS3, deepTools, MultiQC, TOBIAS, and the workflow helper scripts during the build. This version adds a separately pinned TOBIAS environment; the previous `0.4.0` SIF does not contain the Phase 2 tools. If the cluster does not allow `--fakeroot`, use the VSC-supported Apptainer build method for your account or contact VSC support; do not replace the definition with a separate unrecorded software installation.

## 5. Transfer FASTQ files with Globus

Transfer only the selected paired-end reads to:

```text
$VSC_SCRATCH/dmagna_atac/reads/
```

For the current run, include only the four selected samples and their `R1`/`R2` files. Do not include `I1`, `I2`, `Undetermined`, or the two excluded barcode libraries.

Keep the FASTQ files compressed as `.fastq.gz`. Do not add them to Git.

## 6. Create the actual sample sheet on VSC

Create `$VSC_DATA/dmagna_atac/metadata/samplesheet.csv` using the real VSC paths:

```csv
sample_id,fastq_1,fastq_2,clone,treatment,replicate,batch
fish_r4,/scratch/.../GC187803_CCTGTCAT-ATGACAGG_S17_L001_R1_001.fastq.gz,/scratch/.../GC187803_CCTGTCAT-ATGACAGG_S17_L001_R2_001.fastq.gz,,,,
fish_r5,/scratch/.../GC187803_TTAGGTCG-CGACCTAA_S22_L001_R1_001.fastq.gz,/scratch/.../GC187803_TTAGGTCG-CGACCTAA_S22_L001_R2_001.fastq.gz,,,,
control_r4,/scratch/.../GC187803_GTGCCATA-TATGGCAC_S20_L001_R1_001.fastq.gz,/scratch/.../GC187803_GTGCCATA-TATGGCAC_S20_L001_R2_001.fastq.gz,,,,
control_r1,/scratch/.../GC187803_GGCGTTAT-ATAACGCC_S19_L001_R1_001.fastq.gz,/scratch/.../GC187803_GGCGTTAT-ATAACGCC_S19_L001_R2_001.fastq.gz,,,,
```

Fill `clone`, `treatment`, `replicate`, and `batch` from the experimental record. The columns are required; blank cells are accepted with a validation warning while values are being confirmed. These fields are recorded as metadata and do not currently enable group-level statistical analysis.

## 7. Prepare the reference

Place the selected reference FASTA and its BWA-MEM2 index in the same reference area:

```text
$VSC_DATA/dmagna_atac/reference/GCA_030254905.1/dmagna_GCA_030254905.1.fa
$VSC_DATA/dmagna_atac/reference/GCA_030254905.1/index/dmagna_GCA_030254905.1.fa.*
$VSC_DATA/dmagna_atac/reference/GCA_030254905.1/annotation.gff3.gz
```

The selected assembly is `GCA_030254905.1` (`UOB_LRV0_1`, genotype `LRV0_1`). The index files must be generated from this exact FASTA. For this assembly, use `CM058182.1` as the mitochondrial contig and `129954900` as the effective genome size. These values are required command-line parameters and are deliberately not guessed by the workflow.

Download the matching GFF3 or GTF annotation for this exact assembly and save it as `annotation.gff3.gz` (or set `GENE_ANNOTATION` to its actual filename when submitting). The workflow derives gene intervals from the annotation and rejects it if none of its sequence names match the filtered BAM. Do not use an annotation for a different *D. magna* assembly or strain.

To check whether NCBI's package includes an annotation file, use its Datasets CLI on VSC:

```bash
datasets download genome accession GCA_030254905.1 \
  --include genome,gff3 \
  --filename UOB_LRV0_1.zip
unzip -q UOB_LRV0_1.zip -d UOB_LRV0_1
find UOB_LRV0_1/ncbi_dataset/data -type f \
  \( -name '*.gff' -o -name '*.gff3' -o -name '*.gtf' \)
```

NCBI's Datasets package supports GFF3/GTF when the assembly has an annotation available. If this package contains no GFF3/GTF, use the gene models associated with the LRV0_1 study, then confirm their sequence names against the reference FASTA before setting `GENE_ANNOTATION`.

## 8. Submit the pipeline

Submit the project Slurm launcher from a VSC login node. The launcher itself runs Nextflow in a small `batch` job, while the `vsc` profile submits every workflow process to Slurm. This keeps the run independent of the SSH connection and uses the local Apptainer SIF image.

```bash
cd "$HOME/dmagna_atac"

module spider Nextflow
module spider Apptainer

export NEXTFLOW_MODULE='Nextflow/<available-version>'
export APPTAINER_MODULE='Apptainer/<available-version>'

# Edit the account line locally before submitting. Use the value returned by
# sam-balance, and do not commit your real account to the public repository.
${EDITOR:-vi} "$HOME/dmagna_atac/slurm/run-dmagna-atac.slurm"

mkdir -p "$VSC_DATA/dmagna_atac/logs"

sbatch \
  --clusters=wice \
  --output="$VSC_DATA/dmagna_atac/logs/dmagna-atac-%j.out" \
  --error="$VSC_DATA/dmagna_atac/logs/dmagna-atac-%j.err" \
  --export=ALL,NEXTFLOW_MODULE,APPTAINER_MODULE \
  "$HOME/dmagna_atac/slurm/run-dmagna-atac.slurm"
```

Replace both module placeholders with names shown by `module spider`. In the Slurm file, replace `#SBATCH --account=YOUR_ACCOUNT` with a valid account from `sam-balance`. The Slurm file supplies the reference, samplesheet, SIF, work, and output paths defined for this project. Select peak morphology with `PEAK_MODE=narrow`, `PEAK_MODE=broad`, or `PEAK_MODE=both`, and select significance levels with `PEAK_STRENGTH=weak`, `PEAK_STRENGTH=strong`, or `PEAK_STRENGTH=both`. Defaults are `narrow` and `both`, respectively. p/q cutoffs default to the values documented in the README and can be overridden with `PEAK_P_WEAK`, `PEAK_P_STRONG`, `PEAK_Q_WEAK`, and `PEAK_Q_STRONG`. To run a new analysis, override `OUTDIR` and, when appropriate, `WORK_DIR` in the submission environment.

For example, to request both morphologies and both significance levels, export the settings before submitting:

```bash
export PEAK_MODE=both
export PEAK_STRENGTH=both
sbatch "$HOME/dmagna_atac/slurm/run-dmagna-atac.slurm"
```

The default `PHASE=qc` runs Phase 1 and writes the QC reports, `pipeline_info/phase1_manifest.json`, and an approval template. Review MultiQC and the library-QC overview, then copy `phase1_approval.template.json` to a separate JSON file and fill in `approved`, `reviewer`, and `approved_on`. Submit Phase 2 with the same sample sheet, reference, settings, output directory, and work directory:

```bash
export PHASE=analysis
export QC_APPROVAL="$VSC_DATA/dmagna_atac/results/run-002-nextera/pipeline_info/phase1_approval.json"
export FOOTPRINT_MOTIFS="$VSC_DATA/dmagna_atac/reference/motifs/species_motifs.jaspar"
sbatch "$HOME/dmagna_atac/slurm/run-dmagna-atac.slurm"
```

The launcher uses `-resume`; keep the Phase 1 work directory and parameters so the approval run ID matches. Phase 2 requires strong narrow peaks and a species-relevant motif file. The implemented Phase 2 runs TOBIAS; replicate-aware consensus peaks and treatment-level modeling remain deferred until the experimental values and statistical design are confirmed.

For another organism, prepare a config from `conf/species/template.config` and set `SPECIES_CONFIG`, `REFERENCE_FASTA`, `BWA_INDEX_DIR`, `GENE_ANNOTATION`, `SAMPLESHEET`, `READS_ROOT`, and `SIF` before submitting. The launcher's default paths target the current *D. magna* run.

Monitor the launcher and its child tasks with:

```bash
squeue --clusters=wice --user "$USER"
tail -f "$VSC_DATA/dmagna_atac/logs/dmagna-atac-<JOBID>.out"
```

### Recover from alignment memory failures

If `ALIGN_READS` fails with `samtools sort: truncated file`, inspect the failed
task's `.command.log` as well as `.command.err`. A Slurm message such as
`Detected 1 oom_kill event` confirms that at least one process in that job step
was killed for exceeding its memory limit; the truncated stream alone does not
establish the cause.

`ALIGN_READS` requests 32 GB for BWA-MEM2 and sorting together. Its piped
`samtools sort` uses two additional threads and `-m 1G` to limit its per-thread
sorting buffer. These buffers are not a hard limit on the combined job's memory.
Adjust the `ALIGN_READS` memory directive in `nextflow.config` if more memory is
needed, rather than the launcher's `#SBATCH --mem`, which applies to Nextflow
itself.

After updating the workflow on VSC, resubmit the launcher from the same launch
directory with the same settings and work directory. It already uses `-resume`.
Keep the launch directory's `.nextflow/` cache and the work directory. Successful
tasks with unchanged inputs and commands can be reused; changing the alignment
command reruns alignment tasks and may rerun their downstream tasks. Use the
version `0.5.0` SIF built from the updated definition for this release; it adds
TOBIAS in an isolated environment for Phase 2.

## 9. Verify a completed run

The run is complete only when Nextflow reports success and the result directory contains:

```text
results/qc/multiqc/multiqc_report.html
results/qc/library_qc/library_qc_overview.png
results/filtered_bam/<sample_id>.filtered.bam
results/fragments/<sample_id>.fragments.tsv.gz
results/bigwig/<sample_id>.CPM.bw
results/deeptools/tss_profile.pdf
results/deeptools/gene_body_heatmap.pdf
results/deeptools/fingerprint.pdf
results/peaks/<sample_id>.narrow.both.pq.peak_results/weak.narrowPeak
results/peaks/<sample_id>.narrow.both.pq.peak_results/strong.narrowPeak
results/peaks/<sample_id>.narrow.both.pq.peak_results/pq_filter_metrics.tsv
results/pipeline_info/samplesheet.used.csv
results/pipeline_info/input_validation_report.txt
results/pipeline_info/reference_manifest.json
results/pipeline_info/phase1_manifest.json
results/pipeline_info/phase1_approval.template.json
results/pipeline_info/software_versions.yml
```

Inspect the validation report, MultiQC report, BAM flagstat files, and peak files for all samples before treating the run as biologically interpretable.

The narrow paths above correspond to the default `PEAK_MODE=narrow`, `PEAK_STRENGTH=both`: one weak-q MACS3 candidate call followed by joint p/q filtering into nested weak/strong sets. If a single strength is selected, the directory uses that strength and publishes only that filtered set. Broad mode retains separate `.broad.<strength>.p.peak_results` and `.broad.<strength>.q.peak_results` directories with the existing broadPeak/gappedPeak behavior.
