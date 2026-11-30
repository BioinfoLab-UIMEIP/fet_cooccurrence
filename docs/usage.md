# Usage

## Run
```bash
./fet_cooccurrence <input.vcf> <output.tsv> [--biallelic-only] [--samples] [--split-pos N]
```

## Options
- `--biallelic-only`: skip variants with more than one ALT allele.
- `--samples`: add the sample lists of each variant (off by default).
- `--split-pos N`: only test pairs with one variant at `POS < N` and the other at `POS >= N`; Bonferroni then uses that number of pairs.

## Input
A VCF file with one column per sample. Genotype `0` = absence, `1`-`4` = presence, anything else = missing.

## Output
A tab-delimited table with one row per pair with p < 0.001:

`V1_ID V2_ID V1_pos V2_pos Distance V1_count V2_count a b c d OR CILower CIUpper p-val PAdjusted -logP_adj [Samples_V1 Samples_V2]`

- `a, b, c, d`: both present, only V1, only V2, both absent
- `p-val`: Fisher's exact test (hypergeometric distribution)
- `PAdjusted`: Bonferroni, min(1, p x number of pairs)

## Notes
- `OR` and its CI are `0` when `b` or `c` is `0`.
