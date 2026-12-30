# Noise-floor response

Code for the noise-floor response described in Supplementary Material S4 of [paper citation to be added].

The noise-floor response is the percentage of genes whose treated-vs-control difference exceeds the noise floor: the 99th percentile of differences between replicate samples of the same condition. It compares the size of a transcriptional response between groups of cells that differ greatly in number, where counts of differentially expressed genes mostly reflect statistical power.

## Design it applies to

Pseudobulk data from paired replicates: each replicate pair contains one control and one treated sample, processed together. At least two pairs are needed; the paper used three.

## Method

For one group of cells (a cell type or cluster), with pseudobulk counts summed per sample:

1. Normalize with pyDESeq2 (design `~pair + condition`). Keep genes with at least 3 counts in at least 3 samples and at least 10 counts in total.
2. Keep well-measured genes: DESeq2 intercept > 4. The intercept is the fitted expression of control samples in the reference pair on the natural-log scale, so 4 corresponds to about 55 normalized counts.
3. y = log2(normalized count + 0.5).
4. Null differences: for each condition, the difference in y between every two replicate pairs (6 comparisons per gene with 3 pairs).
5. Noise floor F: the 99th percentile of the absolute null differences, pooled over genes and comparisons.
6. Response for pair b: the percentage of genes whose absolute treated-vs-control difference within the pair exceeds F. The noise-floor response is the mean over pairs.

Without a treatment effect the response is about 1%, and at most that: within-pair differences share a batch, while null differences span batches. `calibration %` (the percentage of the null comparisons themselves beyond F) is about 1% by construction.

## Usage

```python
from noise_floor import deseq2_fit, well_measured_log_counts, noise_floor_response

# raw_counts: genes x samples pseudobulk counts; metadata: one row per sample with 'condition' and 'pair' columns
normalized, intercept = deseq2_fit(raw_counts, metadata, control='control')
log_counts = well_measured_log_counts(normalized, intercept)
result = noise_floor_response(log_counts, metadata, control='control', treated='treated')
print(result['response %'], result['floor (log2)'])
```

If normalized counts and intercepts already exist from a DESeq2 run with the same design, pass them straight to `well_measured_log_counts`.

`example_simulated.py` runs the method on simulated data (3 pairs, 3,000 genes): about 20% response when 20% of genes are shifted 4-fold, and about 0% when nothing is shifted.

## Requirements

Tested with Python 3.13.5, numpy 2.3.4, pandas 2.3.3 and pydeseq2 0.5.4. pyDESeq2 is needed only for `deseq2_fit`.

```
pip install -r requirements.txt
```

## License

MIT (see LICENSE).
