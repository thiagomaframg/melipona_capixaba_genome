#!/usr/bin/env python3
"""
Plota o histograma completo de k-mers (kmers_k21.hist) em escala log-log,
marcando:
  - o limite superior do fit do GenomeScope2 (kmer_max, default ~2000 p/ k=21)
  - o limiar da cauda de alta multiplicidade usado no texto (8x kcov = 86.4x)

Uso:
    python3 plot_kmer_histogram_full.py kmers_k21.hist
"""

import sys
import numpy as np
import matplotlib.pyplot as plt

if len(sys.argv) != 2:
    sys.exit("Uso: python3 plot_kmer_histogram_full.py <kmers_k21.hist>")

hist_path = sys.argv[1]

# Parâmetros conhecidos do seu run (genomescope_k21/summary.txt e run_size_estimation.sh)
KCOV = 10.8
TAIL_THRESHOLD = 8 * KCOV       # 86.4x -- usado no texto do artigo
GS2_KMER_MAX = 2000             # default do GenomeScope2 para k=21 (~n_body no model.txt)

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
print(f'Figura salva em: {out}')
