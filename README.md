# dmagna-atac

For a completed run, see [peak-setting comparison](docs/peak-setting-comparison.md)
to generate p-AND-q peak sets, summary tables and four comparable signal-track figures.

`dmagna-atac` is a configurable Nextflow pipeline for paired-end ATAC-seq. Species and assembly are selected through reference settings and matching FASTA, BWA-MEM2 index, annotation, mitochondrial contig, and effective genome size. The included VSC configuration describes the current *Daphnia magna* run; other species can use their own configuration without changing workflow code.

Developed as a KU Leuven research-course project, the pipeline runs on Nextflow and Apptainer. It takes inspiration from [nf-core/atacseq](https://github.com/nf-core/atacseq) and is an independent implementation with a focused initial scope.

## Current pipeline

Phase 1 processes reads through per-sample peaks and library QC. After approval, Phase 2 builds treatment-level reproducible peaks, a consensus, merged BAMs and TOBIAS signals. Phase 3 validates those outputs and runs replicate-aware differential peaks and TOBIAS BINDetect. See [the three-phase guide](docs/three-phase.md) for commands, definitions and outputs.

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
    G --> M["Prefilter MAPQ diagnostics"]
    G --> N["Tn5-shifted fragments"]
    G --> T["TSS enrichment and profiles"]
    I --> K["Per-sample peak calling · MACS3 BAMPE"]
    K --> U["Fragment ladder and FRiP"]
    T --> V["Library-QC overview"]
    U --> V
    V --> L
    C --> L["Aggregate QC reports · MultiQC"]
    D --> L
    E --> L
    G --> L
    I --> L
    J --> K
    K --> L
    L --> P["Phase 1 manifest + human approval"]
    P --> Q["Phase 2 · treatment consensus and TOBIAS signals"]
    Q --> R["Phase 3 · DESeq2 and TOBIAS BINDetect"]
```

| Stage | Current implementation |
| --- | --- |
| Input validation | Checks required columns, sample IDs, file availability, gzip signatures, R1/R2 filename pairing, duplicate file entries, and metadata consistency. Saves the normalized sample sheet and validation report. |
| Lane handling | Combines read pairs sharing a `sample_id` before trimming, producing one analysis unit per sample. |
| Read QC and trimming | Runs FastQC before and after Cutadapt. Removes adapters and discards pairs if either read is shorter than the minimum length, which defaults to 20 bp. Additional Cutadapt options can be supplied with `--extra_cutadapt`. |
| Alignment | Aligns paired reads with BWA-MEM2 and produces sorted, indexed BAM files. |
| BAM processing | Allows soft clipping; requires at least 50 aligned query bases and NM edit distance at most 6 per mate by default. Removes duplicates, QC-failed reads, mitochondrial reads, unmapped or multi-mapped reads, pairs below the configured MAPQ threshold, fragments longer than 2 kb, interchromosomal pairs, and pairs outside FR orientation. Pair-level filters retain or discard both mates together. Blacklist filtering is not enabled. Produces indexed filtered BAMs, `flagstat`, overlapping and sequential filter tables, and prefilter diagnostic tables/plots. |
| Coverage and deepTools | Creates CPM-normalized bigWigs from filtered BAMs. `computeMatrix`, `plotProfile`, and `plotHeatmap` summarize signal around gene TSSs and across gene bodies. `plotFingerprint` uses the indexed filtered BAMs. The deepTools stage completes before peak calling. |
| Peak calling | Supports narrow, broad, or both MACS3 modes, plus weak, strong, or both significance levels. Narrow peaks use joint p/q filtering of shared candidates; broad retains separate p-value and q-value calls. |
| Reporting | Aggregates read and library QC with MultiQC and records software versions, validated inputs, reference checksums, filter metrics, and Nextflow execution reports. |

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

The sample sheet requires `sample_id`, `fastq_1`, `fastq_2`, `clone`, `treatment`, `replicate`, and `batch`. Experimental metadata are recorded in the validated sample sheet, Phase 1 manifest, library-QC summary, and MultiQC table. Phase 1 allows blank metadata with validation warnings; later phases require treatment and biological replicate labels. Phase 2 groups by treatment, and Phase 3 uses the configured treatment contrast and optional clone/batch covariates.

```csv
sample_id,fastq_1,fastq_2,clone,treatment,replicate,batch
sample_A,/path/to/sample_A_L001_R1.fastq.gz,/path/to/sample_A_L001_R2.fastq.gz,clone_1,fish,1,batch_1
sample_A,/path/to/sample_A_L002_R1.fastq.gz,/path/to/sample_A_L002_R2.fastq.gz,clone_1,fish,1,batch_1
sample_B,/path/to/sample_B_L001_R1.fastq.gz,/path/to/sample_B_L001_R2.fastq.gz,clone_2,control,1,batch_1
```

The clone and batch labels in this generic example are illustrative; use the values from the experiment record.

Use the same `sample_id` for multiple lanes of one sample and a different ID for each biological replicate. Repeated rows must have consistent metadata. Only files explicitly listed in the sample sheet are processed. Use absolute FASTQ paths accessible on the compute nodes.

The current project input selection contains `fish_r4`, `fish_r5`, `control_r4`, and `control_r1`; these names are not hard-coded into the workflow. A [sample sheet example](examples/samplesheet.example.csv) is included in the repository, while the actual sheet with VSC storage paths is maintained alongside the data.

## Outputs

Results are written under `--outdir` (default: `results/`):

| Directory | Main contents |
| --- | --- |
| `alignment/` | Sorted BAM files and indexes before filtering. |
| `filtered_bam/` | Final filtered BAM files, indexes, `flagstat`, overlapping pair-filter metrics, sequential loss tables, record counts, and prefilter diagnostic TSV/PNG/PDF files. |
| `fragments/` | Tn5-shifted, tabix-indexed fragment files exported from filtered BAMs. |
| `bigwig/` | CPM-normalized bigWig coverage tracks, with a default 1 bp bin size. |
| `deeptools/` | TSS and gene-body matrices, profiles, heatmaps, fingerprint plots, count tables, and the derived gene BED file. |
| `peaks/` | Per-sample MACS3 outputs organized by morphology (`narrow`/`broad`), strength (`weak`/`strong`/`both`), and significance metric (`p`/`q`). |
| `qc/` | Raw/trimmed FastQC, filtering and fragment reports, a per-sample library-QC overview, and the combined MultiQC report. |
| `phase2/tobias/` | Per-sample corrected signal tracks and motif-centered footprint plots; produced only after Phase 1 approval. |
| `pipeline_info/` | Validated sample sheet, reference manifest, Phase 1 run manifest and approval template, software versions, and Nextflow execution reports. |

The filtered BAMs, signal tracks, deepTools plots, and per-sample peak files provide the starting point for downstream analyses.

### Pair filtering and prefilter diagnostics

Use `--min_aligned_length 50` and `--max_nm 6` to configure filtering. `--max_nm 4` restores the earlier NM threshold. Each mate must independently meet both limits. Aligned query length is `M + I + = + X`; read length additionally includes `S`, while neither length includes `H`, `D`, or `N`. Soft clipping is allowed without rewriting the read or CIGAR. NM counts substitutions and inserted/deleted bases; missing NM fails separately from NM above the limit. These defaults are experimental settings, not thresholds validated against new biological results.

The filtering process explicitly stages the repository's `bin/filter_paired_alignments.py` as a Nextflow file input and executes that staged version using the container's Python, pysam and matplotlib. Script edits are tracked as task inputs and do not require rebuilding the SIF. Existing SIF contents are unchanged.

The sample-sheet validator is also staged from the repository as a Nextflow input and run with the container's Python, so its metadata rules update without rebuilding the SIF.

For each sample, `filtered_bam/` includes:

- `<sample>.filter_metrics.tsv`: overlapping failure counts for complete primary pairs; a pair may appear under several causes, so causes cannot be summed. `pairs_failed_soft_clipped` is replaced by aligned-length and CIGAR failures; missing NM and excessive NM have separate counts.
- `<sample>.filter_steps.tsv`: first-failure attribution, in this order: incomplete/ambiguous primary mates, unmapped, duplicate, QC fail, multi-mapped, MAPQ unavailable, below selected MAPQ, missing NM, NM above limit, missing/invalid CIGAR, short aligned length, insert size, different chromosomes, non-FR orientation, mitochondrial. Applied steps include zero counts; blacklist has status `not_applied` and `NA` removal values. Each applied row satisfies input = removed + remaining, and initial = all sequential removals + final retained.
- `<sample>.filter_records.tsv`: alignment-record counts for all input records and discarded non-primary records, plus a separately labelled count of query-name groups without primary records. Secondary/supplementary records are discarded without rejecting otherwise valid primary mates.
- `<sample>.prefilter.summary.tsv` and `.counts.tsv`: mapped primary reads before pair filtering, including duplicates and primary reads from incomplete groups; R1/R2 count separately. Summary rows include clipping presence, missing/invalid CIGAR, NM available/missing, and strict NM `>2`, `>3`, `>4`, `>5`, `>6` counts. Exact frequency tables include zero clipping and lengths. All percentages explicitly use total mapped primary reads as denominator; missing NM is absent from the NM histogram. Empty denominators yield 0%.
- `<sample>.prefilter.png` and `.pdf`: read length, aligned query length, clipped-base, NM and MAPQ distributions, plus expected retention over MAPQ thresholds among otherwise-retainable pairs with available MAPQ. MAPQ 255 is labelled unavailable and shown separately. Exact counts and the threshold sweep are also written to TSV; MAPQ 30 is diagnostic and is not the default.

The default remains `--min_mapq 1`. Review the per-sample MAPQ distributions and sensitivity table before choosing another threshold; the workflow does not assume a human/mouse cutoff transfers to other organisms.

`pairs_seen` and the initial sequential count mean query-name groups containing at least one primary record. Malformed/incomplete groups are counted once at the first step; subsequent rows operate on complete primary pairs. Groups containing only non-primary records do not enter the pair totals. Input must be query-name grouped, as provided by `samtools collate` in the workflow. Diagnostics are collected in the same pass after duplicate marking, before any pair filter. Missing CIGAR, unsupported CIGAR operations, nonpositive operation lengths, or a mismatch with a present query sequence's length are counted as unavailable/invalid for length histograms and fail pair filtering. Clipping presence is counted from any available `S` operation even if the CIGAR is otherwise invalid.

`--bigwig_bin_size 1` sets coverage resolution and also the shared deepTools matrix bin size. CPM normalization is retained, without smoothing. This does not change MACS3 peak parameters or guarantee higher signal at every position.

### Automatic filtering and fragment QC reports

Every run publishes filtering, fragment, and library QC reports under `results/qc/` (or the selected `--outdir`). Report scripts are staged from the repository, and samples are discovered from the validated sample sheet rather than a fixed list. Existing standalone review scripts and historical reports are preserved.

- `filtering/filtering_summary.pdf`: two English tables, showing pairs remaining and pairs removed at each sequential filtering step. The corresponding images are `sequential_filtering.png` and `pairs_removed.png`. More than six samples are split into groups of six across additional pages/images.
- `filtering/remaining_pairs.tsv`, `removed_pairs.tsv`, and `filter_steps.tsv`: the displayed counts and original per-sample step records. `report_metadata.json` records source paths and run settings. Counts are checked against each sample's filtering metrics before plotting. Unapplied filters show `N/A`; an empty input has an undefined retention percentage, also shown as `N/A`. Input pairs mean query-name groups with at least one primary record entering BAM filtering, not raw FASTQ pairs.
- `fragment_qc/filtered_bam_qc.png` and `.pdf`: a four-panel report with fragment lengths, FRiP, sample correlations, and PCA. `fragment_length_counts.tsv`, `bam_quality_summary.tsv`, `union_strong_peaks.bed`, `union_strong_fragment_counts.tsv`, `peak_count_correlations.tsv`, and `pca_coordinates.tsv` preserve the underlying data. `analysis_metadata.json` records definitions, unavailable panels, peak thresholds, and Python library versions.

The fragment report scans filtered BAMs sequentially, counting one primary read1 per same-reference pair using the outer fragment span defined by TLEN, without a Tn5 shift. Counts must agree with `pairs_retained` and BAM records must equal twice that number. Length curves display 1-1000 bp; their denominator includes all retained fragments through the pipeline's 2000-bp limit.

When strong narrow peaks are requested (`--peak_mode narrow` or `both`, and `--peak_strength strong` or `both`), their merged union across all samples defines common QC regions. FRiP counts each overlapping fragment once, divided by all retained fragments. The peak matrix counts each fragment once per region overlapped, so a fragment spanning separate regions can contribute to more than one matrix row. Correlation uses `log2(1 + fragment CPM)` with total retained fragments as the CPM denominator. PCA uses the same matrix, centered per region across samples, without variance scaling. This union supports descriptive QC; it is not a reproducibility-filtered consensus or differential accessibility analysis.

Broad-only or weak-only runs still produce the four-panel file with a length panel and explanatory placeholders for the peak-dependent panels. Empty unions, zero-fragment samples, constant profiles, and single-sample PCA are explicitly handled with `N/A` values or explanatory placeholders. Requested but missing peak files and inconsistent BAM/metric counts fail the report rather than silently changing the inputs. Filtering tables run after BAM filtering; the fragment report waits for peak calling. These are standalone pipeline outputs, not new MultiQC modules.

The scripts require NumPy, Matplotlib, and pysam. These dependencies are declared in `environment.yml`; rebuild the Apptainer image if an existing image does not contain them.

Run the regression suite with `python -m unittest discover -s tests -v` in the pipeline environment. To also execute the report processes in Nextflow with synthetic BAMs, set `ATAC_NEXTFLOW_JAR` to a local Nextflow JAR and optionally `ATAC_JAVA` to a compatible Java executable before running that command. This checks actual staging and publication for multiple samples, one sample, broad-only peaks, and weak-only peaks using `tests/report_smoke.nf`.

### Library QC overview and TSS scores

`qc/library_qc/library_qc_overview.png` and `.pdf` contain six panels: mitochondrial mapped-pair percentage before pair filtering, fragment length ladder, duplicate fraction, TSS enrichment scores, normalized TSS insertion profiles, and FRiP in the common strong narrow peak union. Sample order and colors are consistent throughout. A numeric table accompanies the panels, and `library_qc_summary.tsv` contains all samples, counts, denominators, scores, clone/treatment/replicate/batch metadata, fragment medians, fractions below 100 bp, and availability/status columns. The image table shows up to 12 samples; the TSV and plots contain all samples.

`sample_similarity.png` and `.pdf` separately show correlation and PCA, reusing the fragment report's matrices and coordinates without recounting BAMs. The existing four-panel fragment report remains available for compatibility. The Phase 1 overview has no TF-footprint panel; TOBIAS runs in Phase 2 after approval.

Mitochondrial percentage is `100 * prefilter_mitochondrial_pairs / prefilter_complete_mapped_pairs`. The filter counts complete primary read1/read2 groups with both records mapped, before any pair filters and after duplicate marking. A pair enters the numerator if either mapped record is mitochondrial. Duplicates, low-quality mappings, and interchromosomal pairs are included; nonprimary, incomplete/ambiguous and any-unmapped pairs are excluded. This is a mapped-pair metric, not a percentage of all sequenced fragments. It is distinct from the order-dependent loss at the final mitochondrial removal step. The counters are added to each sample's existing `filter_metrics.tsv`; retained BAM selection is unchanged. Older metrics lacking the counters show `N/A`, with an explicit request to rerun filtering, rather than a substitute denominator. Zero mapped pairs also yield `N/A`.

`PREPARE_TSS_REGIONS` uses the matching annotation and the existing gene/transcript fallback logic to prepare one shared nuclear TSS set in `qc/tss_regions/`. A plus-strand TSS is the zero-based gene start; a minus-strand TSS is gene end minus one. Identical chromosome/position/strand sites are counted once. Mitochondrial sites and sites lacking a complete flanking window are excluded and counted in `regions_metadata.json`. Mismatched annotation coordinates, missing mitochondrial contigs, no eligible sites, or inconsistent sample reference lengths fail explicitly.

`TSS_QC` reads indexed, unchanged filtered BAMs. Each primary alignment contributes a cut coordinate at `reference_start + 4` on the forward strand or `reference_end - 5` on the reverse strand, where `reference_end` is exclusive. Both mates contribute. Insertions are oriented by TSS strand and aggregated over the common sites. The configurable shift is applied for TSS profiles and to the separately exported `fragments/*.fragments.tsv.gz`; fragment QC length curves, FRiP, peak calling, coverage files and saved BAMs remain unshifted.

The **project-defined TSS enrichment score** is the mean insertion count across the center window divided by the mean count across both outer background windows of the aggregate profile. Defaults are:

| Parameter | Default | Definition |
| --- | --- | --- |
| `--tss_flank` | 2000 | Inclusive TSS window from -2000 through +2000 bp |
| `--tss_background_width` | 100 | Outermost 100 positions at each end: -2000..-1901 and +1901..+2000 bp |
| `--tss_center_half_width` | 50 | Inclusive center from -50 through +50 bp (101 positions) |
| `--tss_plot_smoothing` | 11 | Odd-width moving average for displayed curves only, with edge padding |

Scores use unsmoothed counts and no pseudocount. Zero background makes the enrichment undefined (`N/A`), even if center insertions exist. These scores are not labeled ENCODE-equivalent, and no human/mouse pass thresholds are imposed. `qc/tss/<sample>.tss_qc/` stores raw and normalized per-base profiles, background/center values, region counts, definitions and software versions. The overview also exports combined unsmoothed `tss_profiles.tsv` and an `analysis_metadata.json`. The TSS processes can run after filtering; the final overview waits for peak-derived FRiP. If strong narrow peaks are not requested or are empty, other panels remain available and FRiP is explicitly unavailable. `tests/library_qc_smoke.nf` verifies this workflow with synthetic indexed BAMs and a common annotation when Nextflow integration tests are enabled.

### Two-phase execution and TOBIAS

Phase 1 is the default (`--phase qc`). It produces the existing sample QC and MultiQC reports, then writes `pipeline_info/phase1_manifest.json` and an approval template. The manifest fingerprints the reference, settings, sample metadata, and published BAM/index/narrowPeak artifacts. Review QC and fill in `approved`, `reviewer`, and `approved_on` in a copy of the template, retaining its run ID and manifest checksum.

`--phase signals` imports that manifest with `--qc_approval`, checks the approved files, and constructs reproducible peaks by `treatment` with configurable `--minimum_replicate_support 2` and `--consensus_peak_set strong`. Support counts distinct biological `(clone, replicate)` units, merging overlapping rows within each replicate first. Only regions meeting basewise support are retained. Treatment peak sets are merged into `phase2/peaks/consensus_peaks.bed`. Each treatment's standard filtered BAMs are merged, sorted and indexed, then used once for TOBIAS ATACorrect and ScoreBigwig. `phase2/phase2_manifest.json` records provenance and output checksums. The previous `--phase analysis` aliases `signals`.

`--phase differential` validates the Phase 2 manifest, counts fragments from the original replicate BAMs on the consensus, and runs DESeq2 plus TOBIAS BINDetect. Set `--differential_control` and `--differential_treated` to the exact treatment labels (defaults Control/Treated). The default design is `treatment`; configure clone/batch covariates explicitly with `--differential_design 'clone + treatment'` or another supported full-rank design. BINDetect uses treatment footprint-score bigWigs with matching sorted condition names. Tables, figures, motif-specific bound/unbound sites and `phase3_manifest.json` are published under `phase3/`.

`params.motif_database` defaults to `null`. QC and Phase 2 signals can run before the motif database is transferred. For Phase 3, supply its actual path with `--motif_database`, or use the database recorded in Phase 2. Path, species, optional version and checksum are recorded at run level. No Globus or VSC destination is assumed. `--footprint_motifs` remains a fallback alias.

The descriptive strong-peak union remains available for QC FRiP/correlation/PCA; later phases use the separate reproducibility-filtered consensus. Later phases import manifests and do not rerun FASTQ processing. Old Phase 1 manifests without artifact inventories require a Phase 1 rerun and a new QC review. Full commands, biological-replicate definitions, statistical settings and migration details are in [docs/three-phase.md](docs/three-phase.md); [conf/analysis.example.config](conf/analysis.example.config) contains an example parameter configuration.

### Species and reference configuration

Use `conf/species/dmagna.config` for the current assembly or copy `conf/species/template.config` and configure the species, assembly, mitochondrial contig, effective genome size, FASTA, matching annotation, and BWA-MEM2 index directory. Reference validation records contig lengths and checksums in `pipeline_info/reference_manifest.json`. No human chromosome names are assumed. The VSC launcher accepts `SPECIES_CONFIG`, `PHASE=qc|signals|differential`, manifest paths, approvals, and the optional `MOTIF_DATABASE`; see the three-phase guide for all environment variables. Build the updated 0.6.0 container for TOBIAS and DESeq2 support.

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

The included *D. magna* configuration uses the following reference settings; other species and assemblies can provide their own values:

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

## Deferred group analysis

These features depend on confirmed experimental metadata and replicate design, so they are intentionally not part of the current implementation:

| Planned feature | Purpose |
| --- | --- |
| Replicate assessment and consensus peaks | Evaluate replicate agreement and construct a group-aware shared set of regions. |
| Peak quantification and differential accessibility | Build a fragment-count matrix and compare conditions using a confirmed replicate structure and statistical design. |
| Peak annotation | Associate accessible regions with genes and genomic features using annotations matched to the reference assembly. |

The Phase 1 strong-narrow-peak union supports descriptive QC. Phase 2 separately constructs the replicate-supported treatment consensus used for TOBIAS and differential analysis.

## Repository structure

```text
main.nf                         Nextflow workflow
nextflow.config                 process resources and VSC execution profile
nextflow_schema.json            parameter schema
environment.yml                 pinned software environment
environment-tobias.yml          isolated TOBIAS environment
containers/dmagna-atac.def      Apptainer image definition
bin/validate_samplesheet.py     input validation and normalization
bin/filter_paired_alignments.py  pair-aware ATAC-seq alignment filtering
bin/validate_reference.py        reference and index compatibility checks
bin/make_phase1_manifest.py      Phase 1 provenance and approval template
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
