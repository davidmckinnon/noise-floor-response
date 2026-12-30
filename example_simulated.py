"""
Simulated example: three replicate pairs, 3,000 genes; 20% of genes shifted by treatment.
Expected: response well above 1% for the shifted data, about 1% (or less) when nothing is shifted.

Usage:  python example_simulated.py
"""
import numpy as np
import pandas as pd

from noise_floor import deseq2_fit, noise_floor_response, well_measured_log_counts

rng = np.random.default_rng(0)
n_genes, pairs = 3000, ['p1', 'p2', 'p3']
samples = [f'{c}_{p}' for p in pairs for c in ('control', 'treated')]
metadata = pd.DataFrame({'condition': [s.split('_')[0] for s in samples], 'pair': [s.split('_')[1] for s in samples]}, index=samples)

base = rng.lognormal(mean=4, sigma=1.5, size=n_genes)                      # mean expression per gene
pair_effect = {p: rng.lognormal(0, 0.15, n_genes) for p in pairs}           # batch: shared by both samples of a pair
for label, fraction_shifted in [('20% of genes shifted', 0.2), ('no effect', 0.0)]:
    shift = np.ones(n_genes)
    shifted = rng.random(n_genes) < fraction_shifted
    shift[shifted] = 2.0 ** rng.choice([-2, 2], shifted.sum())              # 4-fold up or down
    counts = pd.DataFrame({s: rng.negative_binomial(100, 100 / (100 + base * pair_effect[p] * (shift if c == 'treated' else 1)))
                           for s, (c, p) in zip(samples, metadata[['condition', 'pair']].itertuples(index=False))},
                          index=[f'gene{i}' for i in range(n_genes)])
    normalized, intercept = deseq2_fit(counts, metadata)
    result = noise_floor_response(well_measured_log_counts(normalized, intercept), metadata, treated='treated')
    print(f"{label}: response {result['response %']:.1f}% (floor {result['floor (log2)']:.2f} log2, "
          f"calibration {result['calibration %']:.2f}%, {result['well-measured genes']} well-measured genes)")
