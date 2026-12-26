# Three-phase ATAC-seq analysis

The entry points are `--phase qc`, `--phase signals`, and `--phase differential`.
Aliases `phase1`, `phase2`, and `phase3` are accepted. The previous `analysis`
entry point aliases `signals`; it never starts differential testing automatically.

## Phase 1: samples and QC

Run the existing sample-sheet workflow with the selected species configuration,
assembly, annotation, alignment index and container. All existing filtering
statistics, pre-filter diagnostics, MAPQ sensitivity tables, TSS enrichment,
fragment distributions, FRiP, duplicate/mitochondrial rates, correlations, PCA,
PDF/PNG summaries, and MultiQC remain available. There are no TF footprint plots
in this phase.

`pipeline_info/phase1_manifest.json` records the QC settings, species/reference
identity, sample metadata, and SHA-256 checksums of each published filtered BAM,
BAM index, and available strong/weak narrowPeak set. The approval template records
the exact manifest checksum. Copy it to a separate file and set `approved` to
`true`, `reviewer` to the reviewer's name, and `approved_on` to an ISO date.
Keep the checksum and run ID unchanged.

Manifests generated before version 0.6.0 have no artifact inventory. Rerun Phase 1
with `-resume`, then review the newly generated template; the old approval cannot
approve a new inventory. Do not copy an old run ID into a new approval.

## Phase 2: reproducible peaks and treatment signals

For an existing run with a completed, reviewed Phase 1:

```bash
nextflow run . -profile vsc -c "$SPECIES_CONFIG" \
    --phase signals --container "$SIF" --outdir "$OUTDIR" \
    --reference_fasta "$REFERENCE_FASTA" \
    --phase1_manifest "$OUTDIR/pipeline_info/phase1_manifest.json" \
    --qc_approval "$QC_APPROVAL" \
    --minimum_replicate_support 2 --consensus_peak_set strong
```

The phase imports the approved files and checks their checksums, reference
sequence names/lengths, coordinate sorting, and BAM indexes. It does not need
FASTQ files, an alignment index or the original work directory. Keep published
Phase 1 files at the absolute paths recorded in the manifest.

Samples are grouped only by `treatment`. Within a treatment, `(clone, replicate)`
identifies a biological replicate; `batch` is recorded and does not create an
additional replicate. Repeated technical lanes must share a `sample_id` in
Phase 1. Phase 2 rejects missing treatment/replicate metadata, duplicate
biological units, unsafe treatment filenames, fewer than two treatments, and
groups with too few replicates for the requested support. Labels are case
sensitive and are not restricted to Control/Treated.

For each biological replicate, overlapping peak rows are merged before counting
support. A sweep over interval endpoints retains only bases covered by at least
`minimum_replicate_support` distinct replicates (default 2). Adjacent retained
segments are merged. For `[0,100)`, `[90,200)`, `[190,300)` from three replicates,
support 2 retains `[90,100)` and `[190,200)`; unsupported tails and bridges are
discarded. This is a coverage-support rule, not IDR. Empty treatment peak sets
fail explicitly. Peaks are validated against the approved assembly with no
human-contig assumptions.

The configurable `consensus_peak_set` selects `strong` (default) or `weak`
narrowPeak files from the approved inventory. Broad-only Phase 1 runs cannot
provide these inputs. The reproducible treatment sets are merged into one
nonoverlapping consensus. Standard filtered BAMs are merged, sorted and indexed
within each treatment. TOBIAS ATACorrect runs once per treatment with that BAM,
the approved genome, and the consensus; it applies the recorded Tn5 shifts.
ScoreBigwig then computes footprint scores on the same consensus. Shifted BED
fragments and the descriptive QC union are not inputs to these commands.

```text
phase2/
  peaks/<treatment>_reproducible.bed
  peaks/<treatment>_replicate_support.bedgraph
  peaks/consensus_peaks.bed
  merged_bam/<treatment>.merged.bam[.bai]
  tobias/<treatment>/<treatment>_corrected.bw
  tobias/<treatment>/<treatment>_footprints.bw
  phase2_manifest.json
  software_versions.txt
  commands.log
```

The Phase 2 manifest fingerprints the exact Phase 1 manifest/approval, original
replicate files, selected peaks, reference, support settings, treatment order,
merged BAMs, consensus, signals, and tool versions. It is written only after all
commands and required output checks succeed. Phase 3 recomputes its identity and
validates all consumed artifacts before analysis.

`params.motif_database` remains `null` by default. Phase 2 signals can run before
the motif file is transferred. If provided, the path, checksum, species, and
optional `motif_database_version` are recorded at run level. No destination is
guessed. `footprint_motifs` remains a fallback alias. Unknown versions remain null.

## Phase 3: differential peaks and TF binding

After Phase 2 completes, set the actual external motif file path:

```bash
nextflow run . -profile vsc -c "$SPECIES_CONFIG" \
    --phase differential --container "$SIF" --outdir "$OUTDIR" \
    --phase2_manifest "$OUTDIR/phase2/phase2_manifest.json" \
    --motif_database "$MOTIF_DATABASE" \
    --differential_control Control --differential_treated Treated \
    --differential_design 'treatment'
```

The motif may instead be resolved from Phase 2 provenance. If Phase 2 recorded a
motif database, the checksum, species, and known version must match. TOBIAS
FormatMotifs validates/converts the input. Keep motifs external to Git.

Each original filtered BAM supplies integer fragment counts on the consensus.
Only read1 of a proper, mapped primary nonduplicate pair contributes. Fragment
coordinates use the unshifted insert, including its interior; a fragment counts
once per overlapping consensus interval. Read2, supplementary/secondary records,
duplicates and QC-failed records do not contribute. These are replicate-level
counts, never treatment-merged counts. The counts matrix and metadata are saved.

DESeq2 fits a negative-binomial model. The default design is `treatment` and the
contrast is Treated versus Control; positive log2 fold changes mean greater
accessibility in the configured treated group. `clone + treatment`,
`batch + treatment`, and `clone + batch + treatment` are supported when the design
has full rank and residual degrees of freedom. Select these terms based on the
experimental record; the pipeline does not silently choose or drop covariates.
Constant terms, missing metadata, confounded designs, fewer than two biological
replicates per treatment, and zero-depth samples fail. Replicate labels identify
biological units; a separate fixed effect per sample would saturate the model.

Peaks with total count below `differential_minimum_count` (default 10) are excluded
before modeling. At least two peaks must remain. Size factors use DESeq2's
`poscounts` estimator for sparse ATAC counts. FDR defaults to 0.05 and is
configurable with `differential_fdr`. Low-information peaks may have NA p-values
or adjusted p-values according to DESeq2's standard rules.

BINDetect receives treatment footprint scores in the same sorted order as
`--cond-names`, the validated consensus, genome, and motifs. It compares all
treatments; the requested DESeq2 contrast is recorded separately. The complete
BINDetect directory is published, including its result tables, PDF figures,
per-motif overview tables, and bound/unbound BED files. Empty site BEDs are valid.
BINDetect compares pooled treatment signals; its binding results do not replace
replicate-aware differential accessibility estimates.

```text
phase3/
  differential_peaks/peak_counts.tsv
  differential_peaks/samples.tsv
  differential_peaks/differential_peaks.tsv
  differential_peaks/significant_peaks.tsv
  differential_peaks/normalized_counts.tsv
  differential_peaks/MA.pdf
  differential_peaks/PCA.pdf
  differential_peaks/pca_coordinates.tsv
  differential_peaks/design_metadata.json
  differential_peaks/sessionInfo.txt
  motifs.jaspar
  bindetect/bindetect_results.txt
  bindetect/bindetect_figures.pdf
  bindetect/<motif>/beds/*_bound.bed
  bindetect/<motif>/beds/*_unbound.bed
  phase3_manifest.json
  commands.log
```

Peak IDs in the counts and DESeq2 tables match column 4 of `consensus_peaks.bed`.
The final manifest records the source Phase 2 run, motif provenance, statistical
design, contrast, thresholds, signal order and output checksums.

## Execution and validation

Build the 0.6.0 Apptainer image before running the later phases. It includes TOBIAS
0.17.5 and a separate analysis environment with DESeq2 1.46.0. Phase 2 and Phase 3
are independent Nextflow tasks (one task per phase); treatment commands within
Phase 2 execute sequentially. `-resume` caches each completed phase, while a
failed phase reruns that task. Phase 1 retains its existing per-sample task graph.
Override `withName: RUN_PHASE2` and `withName: RUN_PHASE3` resources for the data.

The VSC launcher accepts `PHASE=qc|signals|differential`, `PHASE1_MANIFEST`,
`QC_APPROVAL`, `PHASE2_MANIFEST`, `MINIMUM_REPLICATE_SUPPORT`, `CONSENSUS_PEAK_SET`,
`MOTIF_DATABASE`, `MOTIF_SPECIES`, `MOTIF_DATABASE_VERSION`, and the
`DIFFERENTIAL_DESIGN`, `DIFFERENTIAL_CONTROL`, `DIFFERENTIAL_TREATED`,
`DIFFERENTIAL_FDR`, `DIFFERENTIAL_MINIMUM_COUNT` variables. It binds data and scratch
roots; custom paths outside these roots require matching Apptainer mounts.

Run Python tests with `python -m unittest discover -s tests`. The tests include
real synthetic BAMs, approval/checksum rejection, replicate support, treatment
ordering and mocked external-tool orchestration. Set `ATAC_TOBIAS_PARSERS` to the
official 0.17.5 parser file for a CLI compatibility check. Full biological runs
still require the reference, real data, external motif database and cluster image.
