# D. magna ATAC-seq Pipeline Design

## 1. Purpose

This document defines the design of the first version of an independent ATAC-seq analysis pipeline for *Daphnia magna*.

The pipeline will be developed with Nextflow, executed on the KU Leuven VSC, and run with version-controlled containerised software. The workflow is inspired by the general structure of `nf-core/atacseq`, but it is an independent implementation with a smaller and explicitly defined scope.

The first version will process an arbitrary number of paired-end ATAC-seq samples and produce quality-controlled alignment files and per-sample peak calls.

## 2. Scope of version 1

### Included

- Paired-end Illumina FASTQ input.
- A user-provided CSV sample sheet as the only supported input mode.
- An arbitrary number of samples.
- Input validation before computational analysis.
- Raw-read quality control.
- Adapter and quality trimming.
- Alignment to a fixed *D. magna* reference genome.
- BAM sorting and indexing.
- Filtering of unsuitable alignments.
- PCR duplicate and mitochondrial-read handling.
- nf-core/atacseq-style paired-end filtering except blacklist removal.
- CPM-normalized bigWig coverage.
- deepTools TSS and gene-body profiles/heatmaps and BAM-based fingerprint QC.
- Per-sample peak calling in paired-end mode.
- Selectable narrow, broad, or combined peak modes; narrow uses joint p/q filtering, broad retains separate p-value and q-value calls.
- Selectable weak/strong peak outputs; minimum fold-enrichment filtering is disabled by default.
- Per-sample and run-level QC summaries.
- Nextflow execution reports and a record of the validated input.

### Not included

- Automatic discovery of FASTQ files from a directory.
- Automatic interpretation of sample names or sequencing indexes.
- Automatic assignment of Fish, Control, treatment, or replicate status.
- Analysis of `Undetermined` reads.
- Use of I1/I2 index-read FASTQ files for peak calling.
- Differential accessibility analysis.
- Consensus peak construction.
- Peak annotation, motif analysis, and functional enrichment.
- Biological conclusions about Fish versus Control samples.

## 3. Input design principle

The workflow must not contain a fixed list of sample names or assume that an experiment contains four samples. The number of samples is determined by the number of valid rows in the sample sheet.

The sample sheet is the authoritative allow-list for a run:

- A file is analysed only if it appears in the sample sheet.
- Files not listed in the sample sheet are ignored.
- Sample identity and biological metadata come from the sample sheet, not from guesses based on filenames.
- R1/R2 pairing is checked during validation.

This design prevents unrelated samples, `Undetermined` reads, or additional demultiplexed libraries in the same directory from being analysed accidentally.

## 4. Sample sheet specification

The first version will accept a comma-separated file with the following columns:

```text
sample_id,fastq_1,fastq_2,condition,replicate
```

### Required columns

| Column | Meaning | Requirement |
|---|---|---|
| `sample_id` | Stable identifier for one biological sample or analysed library | Required; unique after lane/run grouping |
| `fastq_1` | Path to the R1 FASTQ file | Required; must exist and be gzipped |
| `fastq_2` | Path to the R2 FASTQ file | Required; must exist and be gzipped |

### Optional metadata columns

| Column | Meaning | Version 1 use |
|---|---|---|
| `condition` | Experimental condition, for example `fish` or `control` | Recorded and propagated as metadata; not used for peak calling decisions |
| `replicate` | Biological replicate identifier | Recorded and propagated as metadata; not used for statistical testing |

Additional columns may be added later, but unknown columns should generate a warning rather than silently changing workflow behaviour.

## 5. Sample, library, and lane semantics

In version 1, one `sample_id` represents one unit for which a final BAM file and a final peak file will be produced.

If the same biological sample was sequenced over multiple lanes or split into multiple FASTQ files, the rows must use the same `sample_id`:

```text
sample_A,/data/sample_A_L001_R1.fastq.gz,/data/sample_A_L001_R2.fastq.gz,fish,1
sample_A,/data/sample_A_L002_R1.fastq.gz,/data/sample_A_L002_R2.fastq.gz,fish,1
```

The pipeline will validate that the metadata for repeated `sample_id` values is consistent, then combine the corresponding read pairs before downstream sample-level analysis.

Different biological replicates must have different `sample_id` values, even when they belong to the same condition:

```text
fish_rep1,...,fish,1
fish_rep2,...,fish,2
```

The current project-specific assignment of `condition` and `replicate` must be confirmed from the experimental record before the final sample sheet is committed.

## 6. Example sample sheet for the current dataset

The following is an example only. The exact file paths will be filled in on the VSC after the data transfer.

```csv
sample_id,fastq_1,fastq_2,condition,replicate
fish_r4,/path/to/GC187803_CCTGTCAT-ATGACAGG_S17_L001_R1_001.fastq.gz,/path/to/GC187803_CCTGTCAT-ATGACAGG_S17_L001_R2_001.fastq.gz,fish,1
fish_r5,/path/to/GC187803_TTAGGTCG-CGACCTAA_S22_L001_R1_001.fastq.gz,/path/to/GC187803_TTAGGTCG-CGACCTAA_S22_L001_R2_001.fastq.gz,fish,2
control_r4,/path/to/GC187803_GTGCCATA-TATGGCAC_S20_L001_R1_001.fastq.gz,/path/to/GC187803_GTGCCATA-TATGGCAC_S20_L001_R2_001.fastq.gz,control,1
control_r1,/path/to/GC187803_GGCGTTAT-ATAACGCC_S19_L001_R1_001.fastq.gz,/path/to/GC187803_GGCGTTAT-ATAACGCC_S19_L001_R2_001.fastq.gz,control,2
```

The workflow itself will not contain these four names. They are only one possible sample sheet supplied by the user for one run.

The following files are intentionally not included:

- `CGTACGAA-TTCGTACG` sample files;
- `TGGATCAC-GTGATCCA` sample files;
- all `Undetermined` files;
- all `I1` and `I2` index-read files.

## 7. Input validation

Input validation is a separate first stage and must complete before FastQC or alignment starts.

The validation stage must check:

1. The sample sheet exists and has the required header columns.
2. Every non-empty `sample_id` is valid for use in output filenames.
3. Every `fastq_1` and `fastq_2` path exists.
4. FASTQ files use `.fastq.gz` or `.fq.gz` extensions.
5. Every sample has both R1 and R2.
6. R1 and R2 filenames belong to the same sequencing unit.
7. Repeated `sample_id` rows have consistent condition and replicate metadata.
8. No sample has conflicting or duplicated read-pair entries.
9. At least one valid sample remains after validation.

The pipeline should stop with a clear error for invalid input. It must not silently remove files or repair ambiguous pairings.

The validation implementation should use a sample-sheet schema, preferably through the Nextflow schema ecosystem, so required fields, file paths, and field formats are checked before the workflow channel is created.

## 8. Nextflow data model

After validation, the sample sheet is converted into a dynamic channel. Each emitted item contains metadata and a paired set of reads:

```text
meta, read1, read2
```

Conceptually, `meta` contains:

```text
sample_id
condition
replicate
```

All processes receive this dynamic tuple. No process should refer directly to a fixed sample name or a fixed number of samples.

The workflow therefore scales from one sample to many samples without changing the Nextflow code:

```text
validated samplesheet
        ↓
sample-level metadata channel
        ↓
FastQC → trimming → alignment → paired-end filtering → bigWig/deepTools QC → peak calling
```

### 8.1 Gene annotation input

The `--gene_annotation` input must be a GFF3 or GTF file matching the selected reference FASTA. It supplies gene-level intervals for deepTools TSS and gene-body analyses. The workflow converts gene features (or transcript features if gene rows are absent) to BED6 and verifies that sequence names and gene coordinates fit the filtered BAM reference.

Independent samples should run in parallel whenever VSC resources permit. The downstream aggregation steps collect results from the channel rather than assuming a fixed sample count.

## 9. Computational workflow

```mermaid
flowchart LR
    A["CSV sample sheet"] --> B["Validate files and metadata"]
    B --> C["Group repeated rows by sample_id"]
    C --> D["Raw-read QC"]
    D --> E["Adapter and quality trimming"]
    E --> F["Paired-end alignment"]
    F --> G["Sort and index BAM"]
    G --> H["Filter alignments"]
    H --> I["Remove duplicates, mitochondrial and unsuitable read pairs"]
    I --> J["CPM-normalized bigWig coverage"]
    J --> K["deepTools TSS/gene-body matrices, profiles and heatmaps"]
    I --> L["deepTools plotFingerprint"]
    K --> M["MACS3 paired-end peak calling"]
    L --> M
    M --> N["Per-sample peaks and QC"]
    N --> O["Run-level summary"]
```

The deepTools stage uses all samples' bigWigs for the same annotation-derived gene intervals. `plotFingerprint` uses all filtered, indexed BAMs. Peak calling starts after this QC stage completes. A merged set of called peaks is not an input to these plots; that set can only be constructed after peak calling and is outside this stage. Peak calls remain independent per `sample_id`.

### 9.3 Peak-calling modes and score thresholds

The `--peak_mode` parameter accepts `narrow`, `broad`, or `both` (default: `narrow`). The `--peak_strength` parameter accepts `weak`, `strong`, or `both` (default: `both`). The defaults are p-value weak/strong `1e-4`/`1e-5` and q-value weak/strong `0.10`/`0.05`; strong cutoffs must be more stringent (numerically lower) than weak cutoffs.

In narrow mode, one MACS3 call at the weak q cutoff supplies shared candidates. The staged repository script `bin/filter_narrow_peaks.py` selects weak and strong subsets by requiring both corresponding p and q cutoffs on each record's summit scores (narrowPeak columns 8/9). Coordinates and matching summit records are preserved, guaranteeing strong is a subset of weak; this does not enforce the thresholds at every base of the interval. Output uses the `pq` directory suffix and includes candidate files and `pq_filter_metrics.tsv`. In broad mode, p/q calls remain separate: each uses the strong cutoff (`-p` or `-q`) together with the weak `--broad-cutoff`; MACS3 produces `broadPeak` for broad regions and `gappedPeak` for the broad regions with nested strong blocks. The strength selector controls which outputs are retained. No minimum fold-enrichment cutoff is applied; reported fold-enrichment values remain in the MACS3 files.

### 9.1 Alignment filtering contract

After duplicate marking/removal and before indexing the final filtered BAM, retain only complete pairs that pass all of these rules:

- both mates are mapped primary alignments, not duplicates, and not QC-failed;
- each read has MAPQ at least 1 and no more than four `NM` edit-distance mismatches;
- neither read is soft-clipped;
- the fragment is no longer than 2,000 bp;
- both mates map to the same reference sequence and have FR orientation;
- neither mate maps to the named mitochondrial contig.

If either mate fails, discard the pair. No blacklist BED is used. A per-sample TSV records the number of retained and removed pairs and pair-level filter reasons.

### 9.2 Coverage and deepTools

`bamCoverage` creates one CPM-normalized bigWig per sample using a default 10 bp bin size. deepTools runs `computeMatrix` twice against gene-level intervals: once relative to the TSS (2 kb on either side), and once across a scaled gene body (with 2 kb flanks). Each matrix feeds `plotProfile` and `plotHeatmap`. `plotFingerprint` evaluates the indexed filtered BAMs. These QC outputs complete before MACS3 starts.

## 10. Expected outputs

The result directory should contain a sample-level structure similar to:

```text
results/
├── qc/
│   ├── raw/
│   ├── trimmed/
│   └── multiqc/
├── alignment/
│   ├── <sample_id>.sorted.bam
│   └── <sample_id>.sorted.bam.bai
├── filtered_bam/
│   ├── <sample_id>.filtered.bam
│   ├── <sample_id>.filtered.bam.bai
│   ├── <sample_id>.filtered.flagstat.txt
│   └── <sample_id>.filter_metrics.tsv
├── bigwig/
│   └── <sample_id>.CPM.bw
├── deeptools/
│   ├── tss_profile.pdf
│   ├── tss_heatmap.pdf
│   ├── gene_body_profile.pdf
│   ├── gene_body_heatmap.pdf
│   └── fingerprint.pdf
├── peaks/
│   ├── <sample_id>.narrow.both.pq.peak_results/
│   │   ├── candidate.narrowPeak
│   │   ├── candidate.summits.bed
│   │   ├── weak.narrowPeak
│   │   ├── strong.narrowPeak
│   │   ├── weak.summits.bed
│   │   ├── strong.summits.bed
│   │   └── pq_filter_metrics.tsv
│   ├── <sample_id>.broad.both.p.peak_results/
│   │   ├── weak.broadPeak
│   │   └── strong.gappedPeak
│   └── <sample_id>.broad.both.q.peak_results/
└── pipeline_info/
    ├── samplesheet.used.csv
    ├── input_files.tsv
    ├── input_validation_report.txt
    ├── software_versions.yml
    ├── execution_report.html
    ├── execution_timeline.html
    └── execution_trace.txt
```

The copied `samplesheet.used.csv` is important: it records the exact input selection for that run, including the files that were intentionally excluded from the directory.

## 11. Container and execution design

The workflow code and Apptainer definition will be stored in GitHub. The pipeline will not run on the local computer.

The local workspace is used to:

- edit workflow code;
- edit the Apptainer definition and configuration;
- record metadata and documentation;
- commit and push changes to GitHub.

The VSC is used to:

- clone or pull the repository;
- access the FASTQ and reference files;
- run Nextflow through the VSC scheduler;
- run the containerised tools;
- inspect and archive results.

The Apptainer definition at `containers/dmagna-atac.def` is the software-environment definition. It installs the pinned packages from `environment.yml` and is built on VSC into a versioned SIF image. The `vsc` Nextflow profile uses Slurm and executes every process with that local SIF image. See the [VSC container documentation](https://docs.vscentrum.be/compute/software/installing_software/containers.html) and the project-specific [VSC run guide](vsc-run.md).

## 12. First-version acceptance criteria

Version 1 is considered functional when it can:

- accept a sample sheet with an arbitrary number of valid paired-end samples;
- require a gene annotation matching the selected reference;
- reject missing, unmatched, or ambiguous input files before analysis;
- process each valid sample without hard-coded sample names;
- produce one final filtered BAM and peak outputs for each selected morphology and p/q setting;
- retain or discard read pairs together under the filtering rules;
- produce CPM bigWigs and annotation-based deepTools plots before peak calling;
- produce a run-level QC summary;
- record the exact validated input sample sheet;
- run reproducibly on the VSC with the pinned container environment;
- process the current four-sample dataset using a user-provided sample sheet.

## 13. Design decision

The project will use a samplesheet-first input model. Automatic FASTQ directory scanning will not be part of the first version. This keeps sample selection explicit, prevents accidental inclusion of unrelated demultiplexed data, and follows the input model used by established Nextflow pipelines such as `nf-core/atacseq`.
