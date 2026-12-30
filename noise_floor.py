"""
Noise-floor response: the percentage of genes whose treated-vs-control difference exceeds the largest differences seen
between replicate samples of the same condition.

Design: paired replicates. Each replicate pair contains one control and one treated sample processed together.

  y[g, s]  = log2(DESeq2-normalized pseudobulk count + 0.5), well-measured genes only
  null     = |y[g, c, b] - y[g, c, b']| for each condition c and each two pairs b < b' (same condition, different pairs)
  floor F  = 99th percentile of the null, pooled over genes and comparisons
  R_b      = % of genes with |y[g, treated, b] - y[g, control, b]| > F   (within pair b)
  R        = mean of R_b over pairs
If treatment has no effect, R is about 1% (at most: within-pair differences share a batch, null differences do not).

Supplementary Material S4 of the accompanying paper describes the method and its behavior under downsampling.
"""
from itertools import combinations

import numpy as np
import pandas as pd


def deseq2_fit(raw_counts, metadata, condition_col='condition', pair_col='pair', control='control'):
    """
    Normalize raw pseudobulk counts with pyDESeq2, as in the paper.

    raw_counts: genes x samples DataFrame of integer counts (one column per sample, summed over the group's nuclei)
    metadata:   samples x columns DataFrame with the condition and replicate-pair columns, indexed like raw_counts.columns
    Genes are kept if they have >= 3 counts in >= 3 samples and >= 10 counts in total. Design ~pair + condition.
    Returns (normalized counts, genes x samples; intercept per gene). The intercept is pyDESeq2's fitted log expression
    of control samples in the reference pair, on the natural-log scale.
    """
    from pydeseq2.dds import DeseqDataSet

    kept = raw_counts[((raw_counts >= 3).sum(axis=1) >= 3) & (raw_counts.sum(axis=1) >= 10)].astype(int)
    meta = metadata.loc[kept.columns, [pair_col, condition_col]].copy()
    others = sorted(set(meta[condition_col]) - {control})
    meta[condition_col] = pd.Categorical(meta[condition_col], categories=[control] + others)
    dds = DeseqDataSet(counts=kept.T, metadata=meta, design=f'~{pair_col} + {condition_col}', refit_cooks=True, quiet=True)
    dds.deseq2()
    normalized = pd.DataFrame(dds.layers['normed_counts'].T, index=kept.index, columns=kept.columns)
    intercept = pd.Series(dds.varm['LFC']['Intercept'].to_numpy(), index=kept.index)
    return normalized, intercept


def well_measured_log_counts(normalized_counts, intercept, min_intercept=4.0, pseudocount=0.5):
    """
    log2(normalized count + pseudocount) for well-measured genes: intercept > min_intercept.
    With pyDESeq2's natural-log intercept, 4 corresponds to about e^4 = 55 normalized counts in control samples.
    """
    well = intercept.index[intercept > min_intercept]
    return np.log2(normalized_counts.loc[well] + pseudocount)


def noise_floor_response(log_counts, metadata, condition_col='condition', pair_col='pair',
                         control='control', treated='treated', quantile=0.99):
    """
    log_counts: genes x samples DataFrame from well_measured_log_counts
    metadata:   samples x columns DataFrame; each replicate pair must contain exactly one control and one treated sample
    Returns a dict: floor (log2), response % per pair, response % (mean of pairs), calibration % (mean % of the null
    comparisons themselves beyond the floor; about 1% by construction), number of well-measured genes.
    """
    meta = metadata.loc[log_counts.columns]
    sample = {}
    for name, row in meta.iterrows():
        key = (row[condition_col], row[pair_col])
        if key in sample:
            raise ValueError(f'more than one sample for {key}')
        sample[key] = name
    pairs = sorted(meta[pair_col].unique())
    missing = [(c, b) for c in (control, treated) for b in pairs if (c, b) not in sample]
    if missing:
        raise ValueError(f'missing samples: {missing}')

    null = [log_counts[sample[(c, a)]] - log_counts[sample[(c, b)]] for c in (control, treated) for a, b in combinations(pairs, 2)]
    floor = np.quantile(np.abs(np.concatenate(null)), quantile)
    per_pair = {b: 100 * (np.abs(log_counts[sample[(treated, b)]] - log_counts[sample[(control, b)]]) > floor).mean() for b in pairs}
    calibration = np.mean([100 * (np.abs(d) > floor).mean() for d in null])
    return {'floor (log2)': floor, 'response % per pair': per_pair, 'response %': np.mean(list(per_pair.values())),
            'calibration %': calibration, 'well-measured genes': len(log_counts)}
