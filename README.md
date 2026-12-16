# dmagna-atac

For a completed run, see [peak-setting comparison](docs/peak-setting-comparison.md)
to generate p-AND-q peak sets, summary tables and four comparable signal-track figures.

`dmagna-atac` is a Nextflow pipeline for processing paired-end ATAC-seq data from *Daphnia magna*. It takes raw FASTQ files, an explicit sample sheet, and a matching gene annotation as input. It produces filtered alignment files, CPM-normalized bigWig tracks, deepTools signal profiles and quality-control plots, per-sample peak calls, and run-level reports.

Developed as a KU Leuven research-course project, the pipeline runs on Nextflow and Apptainer. It takes inspiration from [nf-core/atacseq](https://github.com/nf-core/atacseq) and is an independent implementation with a focused initial scope.

## Current pipeline

The current implementation covers read processing through per-sample peak calling. Sample selection and metadata come from a CSV sample sheet, and the workflow supports a variable number of samples without changes to the code.

```mermaid
flowchart TD
    A["Sample sheet + paired-end FASTQ"] --> B["Validate input and group lanes by sample"]
    B --> C["Raw-read QC · FastQC"]
    B --> D["Merge lanes and trim adapters · Cutadapt"]
    D --> E["Trimmed-read QC · FastQC"]
    D --> F["Align reads · BWA-MEM2"]
    F --> G["Sort, deduplicate and filter BAM · Samtools"]
    G --> H["CPM bigWig coverage"]
    H --> I["deepTools · TSS and gene-body matrices, profiles and heatmaps"]
    G --> J["deepTools · plotFingerprint"]
    I --> K["Per-sample peak calling · MACS3 BAMPE"]
    C --> L["Aggregate QC reports · MultiQC"]
    D --> L
    E --> L
    G --> L
    I --> L
    J --> K
    K --> L
```

| Stage | Current implementation |
| --- | --- |
| Input validation | Checks required columns, sample IDs, file availability, gzip signatures, R1/R2 filename pairing, duplicate file entries, and metadata consistency. Saves the normalized sample sheet and validation report. |
| Lane handling | Combines read pairs sharing a `sample_id` before trimming, producing one analysis unit per sample. |
| Read QC and trimming | Runs FastQC before and after Cutadapt. Removes adapters and discards pairs if either read is shorter than the minimum length, which defaults to 20 bp. Additional Cutadapt options can be supplied with `--extra_cutadapt`. |
| Alignment | Aligns paired reads with BWA-MEM2 and produces sorted, indexed BAM files. |
| BAM processing | Allows soft clipping; requires at least 50 aligned query bases per mate and NM edit distance at most 6 per mate by default. Removes duplicates, QC-failed reads, mitochondrial reads, unmapped or multi-mapped reads, fragments longer than 2 kb, interchromosomal pairs, and pairs outside FR orientation. Pair-level filters retain or discard both mates together. Blacklist filtering is not enabled. Produces indexed filtered BAMs, `flagstat`, overlapping and sequential filter tables, and prefilter diagnostic tables/plots. |
| Coverage and deepTools | Creates CPM-normalized bigWigs from filtered BAMs. `computeMatrix`, `plotProfile`, and `plotHeatmap` summarize signal around gene TSSs and across gene bodies. `plotFingerprint` uses the indexed filtered BAMs. The deepTools stage completes before peak calling. |
| Peak calling | Supports narrow, broad, or both MACS3 modes, plus weak, strong, or both significance levels. Narrow peaks use joint p/q filtering of shared candidates; broad retains separate p-value and q-value calls. |
| Reporting | Aggregates QC reports with MultiQC and records software versions, validated inputs, filter metrics, and Nextflow execution reports. |

MultiQC labels FastQC reports as `sample | raw/trimmed | R1/R2`, keeping both
mates and both processing stages separate. Raw reports from multiple lanes
include the input filename to keep each lane distinct.
`qc/multiqc/fastqc_labels.tsv` records each label's source, and
`qc/multiqc/multiqc_config.json` preserves the naming configuration.

These are the stages implemented in the repository. Run completion and data quality are assessed from the corresponding VSC execution and QC reports.

Adapter trimming defaults to the Nextera sequence `CTGTCTCTTATACACATCT` for
both mates; override with `--adapter_r1` and `--adapter_r2` for other libraries.
The existing `slurm/run-dmagna-atac.slurm` launcher passes these adapters
explicitly and defaults to a separate `run-002-nextera` output directory.
Set `ADAPTER_R1`, `ADAPTER_R2`, or `OUTDIR` in the submission environment to
override them. It resumes the existing work cache; changed trimming commands
invalidate downstream cached tasks.

## Inputs

The required inputs are:

| Parameter | Input |
| --- | --- |
| `--samplesheet` | CSV listing sample IDs and paired FASTQ paths. |
| `--reference_fasta` | Reference genome FASTA. |
| `--bwa_index_dir` | BWA-MEM2 index files generated from that FASTA, with the FASTA filename as their prefix. |
| `--gene_annotation` | GFF3 or GTF gene annotation whose sequence IDs and coordinates match the reference FASTA. |
| `--mitochondrial_contig` | Mitochondrial sequence name in the reference. |
| `--macs_genome_size` | Effective genome size used for peak calling. |
| `--container` | Path to the Apptainer SIF image. |

The sample sheet requires `sample_id`, `fastq_1`, and `fastq_2`. The optional `condition` and `replicate` columns carry experimental metadata; they do not currently trigger group comparisons or statistical testing.

```csv
sample_id,fastq_1,fastq_2,condition,replicate
sample_A,/path/to/sample_A_L001_R1.fastq.gz,/path/to/sample_A_L001_R2.fastq.gz,fish,1
sample_A,/path/to/sample_A_L002_R1.fastq.gz,/path/to/sample_A_L002_R2.fastq.gz,fish,1
sample_B,/path/to/sample_B_L001_R1.fastq.gz,/path/to/sample_B_L001_R2.fastq.gz,control,1
```

Use the same `sample_id` for multiple lanes of one sample and a different ID for each biological replicate. Repeated rows must have consistent metadata. Only files explicitly listed in the sample sheet are processed. Use absolute FASTQ paths accessible on the compute nodes.

The current project input selection contains `fish_r4`, `fish_r5`, `control_r4`, and `control_r1`; these names are not hard-coded into the workflow. A [sample sheet example](examples/samplesheet.example.csv) is included in the repository, while the actual sheet with VSC storage paths is maintained alongside the data.

## Outputs

Results are written under `--outdir` (default: `results/`):

| Directory | Main contents |
| --- | --- |
| `alignment/` | Sorted BAM files and indexes before filtering. |
| `filtered_bam/` | Final filtered BAM files, indexes, `flagstat`, overlapping pair-filter metrics, sequential loss tables, record counts, and prefilter diagnostic TSV/PNG/PDF files. |
| `bigwig/` | CPM-normalized bigWig coverage tracks, with a default 1 bp bin size. |
| `deeptools/` | TSS and gene-body matrices, profiles, heatmaps, fingerprint plots, count tables, and the derived gene BED file. |
| `peaks/` | Per-sample MACS3 outputs organized by morphology (`narrow`/`broad`), strength (`weak`/`strong`/`both`), and significance metric (`p`/`q`). |
| `qc/` | Published raw and trimmed FastQC output, Cutadapt JSON reports, and the combined MultiQC report incorporating raw and trimmed-read QC. Trimmed FastQC HTML/ZIP reports are independently available under `qc/trimmed/<sample>/<sample>.trimmed_fastqc/`. |
| `pipeline_info/` | Validated sample sheet, input-file manifest, validation report, software versions, and Nextflow execution report, timeline, trace, and DAG. |

The filtered BAMs, signal tracks, deepTools plots, and per-sample peak files provide the starting point for downstream analyses.

### Pair filtering and prefilter diagnostics

Use `--min_aligned_length 50` and `--max_nm 6` to configure filtering. `--max_nm 4` restores the earlier NM threshold. Each mate must independently meet both limits. Aligned query length is `M + I + = + X`; read length additionally includes `S`, while neither length includes `H`, `D`, or `N`. Soft clipping is allowed without rewriting the read or CIGAR. NM counts substitutions and inserted/deleted bases; missing NM fails separately from NM above the limit. These defaults are experimental settings, not thresholds validated against new biological results.

The filtering process explicitly stages the repository's `bin/filter_paired_alignments.py` as a Nextflow file input and executes that staged version using the container's Python, pysam and matplotlib. Script edits are tracked as task inputs and do not require rebuilding the SIF. Existing SIF contents are unchanged.

For each sample, `filtered_bam/` includes:

- `<sample>.filter_metrics.tsv`: overlapping failure counts for complete primary pairs; a pair may appear under several causes, so causes cannot be summed. `pairs_failed_soft_clipped` is replaced by aligned-length and CIGAR failures; missing NM and excessive NM have separate counts.
- `<sample>.filter_steps.tsv`: first-failure attribution, in this order: incomplete/ambiguous primary mates, unmapped, duplicate, QC fail, multi-mapped, missing NM, NM above limit, missing/invalid CIGAR, short aligned length, insert size, different chromosomes, non-FR orientation, mitochondrial. Applied steps include zero counts; blacklist has status `not_applied` and `NA` removal values. Each applied row satisfies input = removed + remaining, and initial = all sequential removals + final retained.
- `<sample>.filter_records.tsv`: alignment-record counts for all input records and discarded non-primary records, plus a separately labelled count of query-name groups without primary records. Secondary/supplementary records are discarded without rejecting otherwise valid primary mates.
- `<sample>.prefilter.summary.tsv` and `.counts.tsv`: mapped primary reads before pair filtering, including duplicates and primary reads from incomplete groups; R1/R2 count separately. Summary rows include clipping presence, missing/invalid CIGAR, NM available/missing, and strict NM `>2`, `>3`, `>4`, `>5`, `>6` counts. Exact frequency tables include zero clipping and lengths. All percentages explicitly use total mapped primary reads as denominator; missing NM is absent from the NM histogram. Empty denominators yield 0%.
- `<sample>.prefilter.png` and `.pdf`: grayscale read length, aligned query length, clipped-base and NM distributions, using the same denominator as the tables. Empty distributions are labelled.

`pairs_seen` and the initial sequential count mean query-name groups containing at least one primary record. Malformed/incomplete groups are counted once at the first step; subsequent rows operate on complete primary pairs. Groups containing only non-primary records do not enter the pair totals. Input must be query-name grouped, as provided by `samtools collate` in the workflow. Diagnostics are collected in the same pass after duplicate marking, before any pair filter. Missing CIGAR, unsupported CIGAR operations, nonpositive operation lengths, or a mismatch with a present query sequence's length are counted as unavailable/invalid for length histograms and fail pair filtering. Clipping presence is counted from any available `S` operation even if the CIGAR is otherwise invalid.

`--bigwig_bin_size 1` sets coverage resolution and also the shared deepTools matrix bin size. CPM normalization is retained, without smoothing. This does not change MACS3 peak parameters or guarantee higher signal at every position.

### Peak-calling settings

Use `--peak_mode narrow`, `--peak_mode broad`, or `--peak_mode both` to choose the MACS3 peak morphology. Use `--peak_strength weak`, `--peak_strength strong`, or `--peak_strength both` to choose significance levels. Defaults are `narrow` and `both`. Results are published under `peaks/<sample>.<mode>.<strength>.<metric>.peak_results/`.

The default weak/strong cutoffs are p-value `1e-4`/`1e-5` and q-value `0.10`/`0.05`. Strong cutoffs must be lower than weak cutoffs. Minimum fold-enrichment filtering is disabled; MACS3's reported fold-enrichment values remain in its output.

For narrow mode, each sample has one MACS3 `BAMPE` call at the weak q-value cutoff (`-q 0.10` by default), including when only strong output is requested. This supplies a shared candidate set with both p/q scores. The staged repository script `bin/filter_narrow_peaks.py` selects weak peaks with `p <= 1e-4 AND q <= 0.10`, and strong peaks with `p <= 1e-5 AND q <= 0.05`, using columns 8/9 (`-log10(p/q)`) of each candidate narrowPeak record. These are summit-score conditions, not conditions on every base in the interval. Missing scores (`-1`) fail. Coordinates, names, scores and matched summit records are preserved, so strong is a subset of weak with identical intervals. p/q scores are taken from MACS3's serialized output precision.

Narrow results are published under `peaks/<sample>.narrow.<strength>.pq.peak_results/`. With the default `--peak_strength both`, one directory contains `candidate.narrowPeak`, `candidate.summits.bed`, `weak.narrowPeak`, `strong.narrowPeak`, matching `weak.summits.bed`/`strong.summits.bed`, and `pq_filter_metrics.tsv` recording thresholds, candidate counts and retained/removed counts. `weak` or `strong` publishes only the requested filtered set, using the same candidate rule. Candidate files and the MACS peaks XLS remain unfiltered and are labelled separately from the final sets. Empty peak sets produce empty peak/summit files and a metrics table. MACS runs once per sample in narrow mode, rather than four times for the default two strengths and two metrics. The existing standalone `bin/compare_peak_settings.py` expects the historical separate p-call directories and is not an input reader for these new `pq` results.

For broad mode, p-value and q-value still use separate calls with MACS3's strong cutoff and weak `--broad-cutoff`; MACS3 directly produces broad regions and the nested strong signal structure. Broad output retains its existing behavior and is not filtered by the new narrow p-AND-q script. `--peak_mode both` therefore runs one narrow call and two broad calls per sample. Do not override candidate significance or morphology options (`-p`, `-q`, `--broad`, `--broad-cutoff`, `--call-summits`) through `--extra_macs`; use the pipeline peak parameters.

For broad mode, the weak output is `broadPeak` and the strong output is `gappedPeak`, which contains the broad region and its nested strong blocks. Selecting `both` publishes both forms from the same MACS3 call.

### Gene annotation for deepTools

The current project reference is `GCA_030254905.1` (`UOB_LRV0_1`). The matching assembly is [listed by NCBI](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_030254905.1/), and a gene set for this isolate is described in [Chaturvedi et al. (2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10570034/). Use a GFF3 or GTF from that exact assembly, and confirm its sequence IDs match the FASTA used to build the BWA-MEM2 index. The workflow accepts compressed `.gff.gz`, `.gff3.gz`, `.gtf.gz`, and uncompressed GFF3/GTF files. It creates gene-level intervals from `gene` features, or from transcript features if gene rows are absent. It does not substitute an annotation from another *D. magna* strain or assembly. Provide the selected file with `--gene_annotation`.

## Execution and reproducibility

- **Nextflow DSL2** manages dependencies, sample processing, and resumption with `-resume`.
- **Apptainer** supplies the software environment defined by `environment.yml` and `containers/dmagna-atac.def`.

See the [VSC execution guide](docs/vsc-run.md) for setup and submission details. The repository includes a [Slurm launcher](slurm/run-dmagna-atac.slurm); review its account, notification settings, module names, and storage paths for your environment before submission.

## Project reference configuration

The project uses the following *D. magna* reference settings, recorded in the existing project documentation:

| Field | Value |
| --- | --- |
| Assembly accession | `GCA_030254905.1` |
| Assembly name | `UOB_LRV0_1` |
| Genotype | `LRV0_1` |
| FASTA sequences | 72 |
| Total FASTA length | `129994773` bp |
| Mitochondrial contig | `CM058182.1` |
| MACS3 effective genome size | `129954900` |

The project defines the effective genome size as the number of non-`N` nuclear bases after excluding the mitochondrial sequence. Reference files, metadata, and generated indexes are maintained in the VSC data area.

## Planned additions

Future development may extend the current per-sample workflow toward comparisons between experimental conditions. The following features are planned and are not implemented in the current pipeline:

| Planned feature | Purpose |
| --- | --- |
| Additional ATAC-seq-specific QC | Add fragment-length distributions, TSS enrichment scores, and fraction of reads in peaks (FRiP). |
| Replicate assessment and consensus peaks | Evaluate agreement between replicates and construct a shared set of regions for comparisons across samples. |
| Peak quantification and differential accessibility | Build a fragment-count matrix over consensus regions and compare conditions using a confirmed replicate structure and statistical design. |
| Peak annotation | Associate accessible regions with genes and genomic features using annotations matched to the reference assembly. |

Development priorities will be refined after reviewing the VSC run results and sample quality. Group-level analyses will require confirmed experimental metadata and an appropriate replicate design.

## Repository structure

```text
main.nf                         Nextflow workflow
nextflow.config                 process resources and VSC execution profile
nextflow_schema.json            parameter schema
environment.yml                 pinned software environment
containers/dmagna-atac.def      Apptainer image definition
bin/validate_samplesheet.py     input validation and normalization
bin/filter_paired_alignments.py  pair-aware ATAC-seq alignment filtering
bin/make_deeptools_regions.py    gene-level BED generation for deepTools
examples/                       sample-sheet examples
docs/pipeline-design.md         workflow design and scope
docs/vsc-run.md                 VSC storage and execution guide
slurm/run-dmagna-atac.slurm      Slurm launcher for VSC runs
tests/                          validation tests
```

## Documentation

- [Pipeline design](docs/pipeline-design.md) — workflow contract, process boundaries, and Version 1 scope.
- [VSC execution guide](docs/vsc-run.md) — repository, storage, Apptainer, reference, and Slurm conventions.
- [Sample sheet example](examples/samplesheet.example.csv) — input format with placeholder paths.
