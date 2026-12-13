#!/usr/bin/env python3
"""Build assets/preview.png from a real fastq-qc JSON report.

Usage: python3 tools/make_preview.py examples/output/report.json assets/preview.png
Every number drawn comes from the JSON produced by the CLI itself.
"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

report_path, out_path = sys.argv[1], sys.argv[2]
r = json.load(open(report_path))
per_base = r["per_base"]
pos = [p["position"] for p in per_base]
mean_q = [p["mean_qual"] for p in per_base]
gc_hist = r["gc_histogram_5pct_bins"]
gc_bins = [i * 5 + 2.5 for i in range(len(gc_hist))]
qual_hist = r["mean_qual_histogram"]

fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
fig.suptitle(
    f"fastq-qc-reporter — {r['reads']} reads x {r['max_length']} bp | "
    f"GC {r['gc_percent']:.2f}% | %Q30 {r['pct_q30']:.2f}% | overall {r['overall']}",
    fontsize=12, fontweight="bold",
)

ax = axes[0]
ax.plot(pos, mean_q, color="#1D6F42", lw=2)
ax.axhline(30, color="#888", ls="--", lw=1)
ax.axhline(20, color="#c0392b", ls="--", lw=1)
ax.text(pos[-1], 30.4, "Q30", ha="right", fontsize=8, color="#555")
ax.text(pos[-1], 20.4, "Q20", ha="right", fontsize=8, color="#c0392b")
ax.set_xlabel("Base position")
ax.set_ylabel("Mean Phred quality")
ax.set_title("Per-base quality")
ax.set_ylim(0, 42)
ax.grid(alpha=0.3)

ax = axes[1]
ax.bar(gc_bins, gc_hist, width=4.6, color="#2E86AB")
ax.axvline(r["gc_percent"], color="#c0392b", lw=2,
           label=f"mean GC {r['gc_percent']:.1f}%")
ax.set_xlabel("Per-read GC % (5% bins)")
ax.set_ylabel("Reads")
ax.set_title("GC content distribution")
ax.legend(fontsize=8)
ax.grid(alpha=0.3, axis="y")

ax = axes[2]
qs = [i for i, c in enumerate(qual_hist) if c > 0]
ax.bar(qs, [qual_hist[i] for i in qs], width=0.9, color="#7D5BA6")
ax.set_xlabel("Per-read mean quality")
ax.set_ylabel("Reads")
ax.set_title("Per-sequence quality")
ax.grid(alpha=0.3, axis="y")

fig.tight_layout(rect=[0, 0, 1, 0.92])
fig.savefig(out_path, dpi=150)
print(f"wrote {out_path} from {report_path}: reads={r['reads']} "
      f"gc={r['gc_percent']:.2f}% pctQ30={r['pct_q30']:.2f}% overall={r['overall']}")
