#!/usr/bin/env python3
"""Plot raw and trimmed FastQC adapter measurements for control_r4."""

import os
from pathlib import Path
import zipfile

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/atac-qc-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


root = Path("/Users/teihiroshisakai/Documents/Dmagna-ATAC/run-001")
output = Path("output/run001_bam_qc/adapter_before_after.png")
figure, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True, constrained_layout=True)
for axis, mate in zip(axes, ("R1", "R2")):
    for stage, label, color, style in [("raw", "Raw", "#0072B2", "-"),
                                       ("trimmed", "After Cutadapt", "#D55E00", "--")]:
        path = next(path for path in (root / "qc" / stage / "control_r4").rglob("*.zip") if mate in path.name)
        with zipfile.ZipFile(path) as archive:
            member = next(name for name in archive.namelist() if name.endswith("/fastqc_data.txt"))
            text = archive.read(member).decode()
        section = text.split(">>Adapter Content")[1].split(">>END_MODULE")[0]
        lines = section.strip().splitlines()
        columns = lines[1].lstrip("#").split("\t")
        adapter_index = columns.index("Nextera Transposase Sequence")
        positions = []
        percentages = []
        for line in lines[2:]:
            fields = line.split("\t")
            limits = [int(value) for value in fields[0].split("-")]
            positions.append(sum(limits) / len(limits))
            percentages.append(float(fields[adapter_index]))
        axis.plot(positions, percentages, label=f"{label}: {percentages[-1]:.2f}%", color=color, linestyle=style, linewidth=2.4, alpha=0.85)
    axis.set(title=f"control_r4 {mate}: Nextera sequence", xlabel="Position in read (bp)", ylim=(0, 80))
    axis.legend(loc="upper left", frameon=False)
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=0.2)
axes[0].set_ylabel("Cumulative FastQC adapter detection (%)")
figure.suptitle("Nextera signal remains nearly unchanged after trimming", fontsize=13)
figure.savefig(output, dpi=180)
print(output.resolve())
