# Peak-setting comparison after a completed run

`bin/compare_peak_settings.py` reads historical separate MACS3 p-based calls and CPM
bigWigs. It does not read the current narrow `.pq.peak_results` directories or rerun the workflow. Install `numpy`, `matplotlib`, and
`pyBigWig` in a separate Python environment, then run:

```bash
python bin/compare_peak_settings.py \
  --results /path/to/result \
  --output /path/to/result/peak_setting_comparison \
  --samples control_r4 fish_r4
```

The output directory must be new. Defaults match the current pipeline:
weak p ≤ 1e-4 AND q ≤ 0.10; strong p ≤ 1e-5 AND q ≤ 0.05.
Both score columns must pass the corresponding `-log10` thresholds.
Narrow sets use `candidate.narrowPeak` from the respective p-based call.
Broad weak uses `candidate.broadPeak`; broad strong uses `strong.gappedPeak`.
The latter's FE/p/q fields are columns 13/14/15. Broad strong here means
the full outer regions whose record-level scores pass the strong thresholds;
the internal strong blocks are never counted separately.

Outputs include eight original-format filtered peak files and eight BED4
files, `summary.tsv` (FE and width quartiles), `fe_sensitivity.tsv`
(hypothetical FE cutoffs only), `windows.tsv`, and four setting-specific
track figures in PNG and PDF. No FE exclusion is applied. Empty sets have
count zero and `NA` distribution summaries.

For reproducible illustrations, the script merges the union of all retained
sets, then selects components nearest to its Q25, Q50 and Q75 widths,
breaking ties by chromosome/start/end. It centers 20 kb windows on those
components, clips at chromosome boundaries and skips overlapping windows.
Only contigs present with the same length in all bigWigs are eligible.
Fewer windows are possible when there are insufficient eligible loci.
The plots share windows and a single CPM y-axis limit. They use exact mean
bigWig values in up to 1,000 bins per window; missing bins display as zero.
These width-selected examples do not establish genome-wide signal differences.

`manifest.json` records the source paths, SHA-256 checksums, software versions,
thresholds, selection rule and script checksum. Linear interpolation defines
the quartiles. Re-run with a new output directory to preserve prior results.
These single-sample comparisons guide parameter discussion and cannot support
replicated differential accessibility tests or select an FE cutoff by themselves.
