# ATAC-seq Peak Comparison: Handoff Notes

Updated: 2026-12-09

This document transfers the current project state and the next analysis task to a new conversation. It is grounded in the checked-out repository and the locally exported two-sample run.

## Immediate Goal

Finish the two-sample peak-setting comparison for a meeting. Produce:

1. One summary table for the four peak-calling combinations: narrow/weak, narrow/strong, broad/weak, broad/strong.
2. Four peak figures, one for each of those combinations. “Four figures” means four setting-specific peak plots, not four different plot types such as count, fold-enrichment, width, and overlap plots.
3. A short interpretation of how the peak counts and fold-enrichment distributions may inform a minimum FE cutoff. No minimum FE cutoff has been selected or applied yet.

For each setting, weak or strong must satisfy **both** its p-value and q-value thresholds. Treat a broad peak as its full outer genomic interval; do not split or assess the internal blocks in `gappedPeak` for this comparison.

The next project milestone, after discussing these results, is to choose settings and an FE policy, then run all samples.

## Current Run and Local Files

- Repository: `/Users/teihiroshisakai/Documents/ChatGPT/ATAC_pipline`
- Repository HEAD: `06b6e89` (`Fix deepTools tuple collection`); Git working tree was clean when checked.
- Exported run directory: `/Users/teihiroshisakai/Documents/Dmagna-ATAC/result`
- Samples in the run: `fish_r4` (condition `fish`) and `control_r4` (condition `control`). The exported sample sheet has no replicate values for these rows.
- Reference assembly: *Daphnia magna* `GCA_030254905.1` (`UOB_LRV0_1`); observed peak contig names include `CM058171.1`.
- MACS3 version recorded by the run: 3.0.3.
- The exported result directory is about 182 MB. It contains two CPM bigWigs and the existing deepTools, QC, peak, and pipeline-info outputs. Filtered BAMs are not in this local export.

Important paths:

- Peaks: `/Users/teihiroshisakai/Documents/Dmagna-ATAC/result/peaks/`
- BigWigs: `/Users/teihiroshisakai/Documents/Dmagna-ATAC/result/bigwig/control_r4.CPM.bw` and `fish_r4.CPM.bw`
- Existing deepTools QC: `/Users/teihiroshisakai/Documents/Dmagna-ATAC/result/deeptools/`
- Run manifest and software versions: `/Users/teihiroshisakai/Documents/Dmagna-ATAC/result/pipeline_info/`

The pipeline run has already completed. Do not re-run alignment or peak calling just to prepare the meeting comparison unless inspection finds missing or invalid source files.

## What the Pipeline Currently Produces

The current pipeline runs p-based and q-based MACS3 calls separately. These raw outputs are **not** the desired p-and-q intersection by themselves. The repository has not yet implemented the AND post-filter requested for the meeting, and there are no setting-specific peak comparison figures yet.

For each sample, the export has six result directories:

- `narrow.weak.p`, `narrow.weak.q`
- `narrow.strong.p`, `narrow.strong.q`
- `broad.both.p`, `broad.both.q`

Each directory name follows `<sample>.<mode>.<strength>.<metric>.peak_results`. The two broad `both` directories contain both weak and strong outputs. Thus there are 12 result directories across the two samples, but the target comparison is four logical settings per sample.

Current default thresholds in `nextflow.config`:

| Strength | p-value cutoff | q-value cutoff | Equivalent `-log10(p)` score | Equivalent `-log10(q)` score |
| --- | ---: | ---: | ---: | ---: |
| Weak | `1e-4` | `0.10` | at least `4` | at least `1` |
| Strong | `1e-5` | `0.05` | at least `5` | at least `1.30103` |

No minimum fold-enrichment (FE) filter is currently configured. FE values are reported in MACS3 peak files and should be summarized before choosing a cutoff.

## AND Filtering Details

The MACS3 narrowPeak/broadPeak score columns are `-log10(p)` and `-log10(q)`, so the p and q criteria can be applied to the score columns with the score thresholds in the table above. Preserve the original MACS3 files and write derived files into a new post-processing directory.

Relevant columns in the checked output examples:

- `narrowPeak`: column 7 is FE, column 8 is `-log10(p)`, and column 9 is `-log10(q)`.
- `broadPeak`: column 7 is FE, column 8 is `-log10(p)`, and column 9 is `-log10(q)`.
- `gappedPeak`: columns 1-3 describe the outer broad interval; columns 14-15 are the p/q score fields in the current output layout. Under the agreed interpretation, retain the outer interval and ignore block columns 10-12.

Use a deterministic source for each AND-filtered set, preferably the p-based candidate output for the corresponding strength (its p cutoff has already been applied), then require the q score to meet the matching q cutoff. For broad strong, use the outer region from the strong `gappedPeak` record and apply both score thresholds to that record. Confirm the gappedPeak field layout against the actual file before coding; do not mistake its internal blocks for separate peaks.

Do not report old p-only or q-only counts as AND-filtered counts. The earlier raw p/q summaries answer a different question and must be recalculated from the AND-filtered output.

## Figure Interpretation

The requested four figures are:

1. Narrow weak peaks
2. Narrow strong peaks
3. Broad weak peaks
4. Broad strong peaks

The working proposal is to make genome-track-style figures for representative genomic windows, showing both samples' CPM bigWig signal and overlaying the intervals called under the relevant setting. Use the same genomic windows and axis conventions across all four figures so settings can be compared visually. The window-selection rule has not yet been implemented; choose and document a deterministic rule, such as representative loci selected from the union of the four AND-filtered sets. Do not describe these as four metric-specific charts. The existing TSS/gene-body profile and heatmap plus fingerprint plot in `deeptools/` are separate pipeline QC results, not these four requested figures.

If a compact genome-browser-style view is not practical with the available local tools, inspect the bigWig/plotting dependencies first and report the constraint before substituting a different figure type.

## Suggested Summary Table

Report each sample and each of the four settings separately, with at least:

- AND-filtered peak count
- FE distribution (median and interquartile range; optionally mean and range)
- Peak width distribution (median and interquartile range)
- The p and q thresholds used

An optional combined overview can compare `fish_r4` and `control_r4`, but these are single samples in this test run, not replicated differential-peak evidence. Avoid presenting this tuning comparison as a condition-level statistical test.

## Relevant Repository Implementation

- `main.nf`: MACS3 peak calls, separate p/q call configuration, and published output layout.
- `nextflow.config`: default peak thresholds and modes.
- `nextflow_schema.json`: parameter definitions and validation metadata.
- `README.md`: documented pipeline outputs and current peak-calling behavior.
- `docs/vsc-run.md`: VSC execution parameters and output locations.

The workflow currently runs deepTools after bigWig creation and before peak calling. This handoff task is downstream result post-processing and visualization; it does not require a workflow change unless a concrete gap is found.

## Execution Context and Cautions

The workflow was run on VSC under `$HOME/dmagna_atac`; the current two-sample results were exported to the local result directory above. Previous full runs filled the VSC Lustre scratch quota due to large Nextflow work files. For a later all-sample run, use a deliberate output/work-directory plan and check scratch quota before submission. This historical scratch issue does not prevent local post-processing of the exported result.

Do not delete or overwrite the source `peaks/`, `bigwig/`, or `deeptools/` outputs. Put post-processed BED/peak files, the summary table, and the four new figures in a new clearly named directory under the result export.

## Suggested First Actions in the Next Conversation

1. Read this file and inspect the actual result tree and representative narrowPeak, broadPeak, and gappedPeak rows.
2. Implement a reproducible post-processing step that emits the eight sample-by-setting AND-filtered peak sets (four settings × two samples), the summary table, and four setting-specific figures.
3. Validate counts and plotted intervals against the source MACS3 files, and keep all derived outputs separate from the original results.
4. Summarize the comparison for the meeting, including FE distributions but no FE exclusion cutoff unless the user chooses one after reviewing the data.
