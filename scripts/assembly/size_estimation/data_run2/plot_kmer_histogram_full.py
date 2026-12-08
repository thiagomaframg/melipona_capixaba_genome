#!/usr/bin/env python3
"""
Plots the full k-mer histogram (kmers_k21.hist) on a log-log scale,
marking:
  - the upper limit of the GenomeScope2 fit (kmer_max, default ~2000 for k=21)
  - the high-multiplicity tail threshold used in the text (8x kcov = 86.4x)

Usage:
    python3 plot_kmer_histogram_full.py kmers_k21.hist
"""

import sys
import numpy as np
import matplotlib.pyplot as plt

if len(sys.argv) != 2:
    sys.exit("Usage: python3 plot_kmer_histogram_full.py <kmers_k21.hist>")

hist_path = sys.argv[1]

# Known parameters of the run (genomescope_k21/summary.txt and run_size_estimation.sh)
KCOV = 10.8
TAIL_THRESHOLD = 8 * KCOV       # 86.4x -- used in the manuscript text
GS2_KMER_MAX = 2000             # GenomeScope2 default for k=21 (~n_body in model.txt)

mult, count = np.loadtxt(hist_path, unpack=True)

plt.style.use('seaborn-v0_8-whitegrid')
plt.rcParams.update({
    'figure.figsize': (9, 6),
    'figure.dpi': 150,
    'font.size': 11,
    'axes.labelsize': 12,
})

fig, ax = plt.subplots()

ax.plot(mult, count, color='#4C72B0', linewidth=0.8)

ax.axvline(TAIL_THRESHOLD, color='#C44E52', linestyle='--', linewidth=1.5,
           label=f'Tail threshold (8×kcov = {TAIL_THRESHOLD:.1f}×)')
ax.axvline(GS2_KMER_MAX, color='#55A868', linestyle=':', linewidth=1.5,
           label=f'GenomeScope2 fit limit (~{GS2_KMER_MAX}×)')

ax.set_xscale('log')
ax.set_yscale('log')
ax.set_xlabel('K-mer multiplicity (coverage)')
ax.set_ylabel('Number of distinct k-mers')
ax.legend(loc='upper right', frameon=True, fontsize=9)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)

plt.tight_layout()
out = 'kmer_histogram_full_loglog.png'
plt.savefig(out, dpi=300, bbox_inches='tight')
print(f'Figure saved to: {out}')
