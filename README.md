# fet_cooccurrence

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24691042.svg)](https://doi.org/10.5281/zenodo.24691042)

**fet_cooccurrence** tests all pairs of variants in a VCF file for association with **Fisher's exact test**, using hybrid **CPU (OpenMP) + GPU (OpenCL)** acceleration. For every pair it builds a 2×2 contingency table of presence/absence across samples, and reports the odds ratio, its 95% confidence interval, the exact p-value and a Bonferroni-adjusted p-value.

It was developed to detect co-occurrence patterns between variants or k-mers across large collections of bacterial genomes.

## Features

- Exact two-sided Fisher p-values (hypergeometric distribution, Boost.Math)
- Genotypes stored as bit sets; 2×2 tables and a conservative Fisher p-value are computed on the GPU with OpenCL (CPU OpenCL fallback)
- Exact p-values for the remaining candidates (Boost.Math) and the output are handled in parallel with OpenMP
- Every pair of variants is tested
- Optional restriction to pairs between two groups of variants (`--split-pos`)
- Optional list of the samples carrying each variant
- Only pairs with p < 0.001 are written to the output

## Installation

### Requirements
- C++17 compiler with OpenMP support (on macOS, GCC from Homebrew; Apple clang has no OpenMP)
- [Boost](https://www.boost.org/) headers (Boost.Math)
- OpenCL headers and runtime

### Build
```bash
git clone https://github.com/BioinfoLab-UIMEIP/fet_cooccurrence
cd fet_cooccurrence
make                 # Linux
make CXX=g++-15      # macOS (Homebrew GCC)
```

Binary produced: `./fet_cooccurrence`. Set `PREFIX=/path` if Boost is not under `/usr/local`.

## Usage

```bash
./fet_cooccurrence <input.vcf> <output.tsv> [--biallelic-only] [--samples] [--split-pos N]
```

| Option | Description |
|---|---|
| `--biallelic-only` | Skip variants with more than one ALT allele |
| `--samples` | Add two columns listing the samples with each variant (off by default; it makes the output much larger) |
| `--split-pos N` | Only test pairs in which one variant has `POS < N` and the other `POS >= N`. The number of tests used for the Bonferroni correction is then the number of such pairs |

Example:
```bash
make run
Rscript tests/validate_fisher.R     # compares the p-values with R's fisher.test()
```

### Input
A VCF file with one column per sample. In each genotype field, `0` is absence, `1`–`4` is presence, and anything else (e.g. `.`) is missing data. Samples with missing data in either variant are excluded from that pair's table.

### Output
Tab-delimited, one row per significant pair:

| Column | Meaning |
|---|---|
| `V1_ID`, `V2_ID` | Variant IDs |
| `V1_pos`, `V2_pos`, `Distance` | Positions and absolute distance |
| `V1_count`, `V2_count` | Number of samples with each variant |
| `a`, `b`, `c`, `d` | 2×2 table: both present, only V1, only V2, both absent |
| `OR`, `CILower`, `CIUpper` | Odds ratio and 95% CI (log approximation) |
| `p-val` | Fisher's exact test p-value |
| `PAdjusted` | Bonferroni: min(1, p × number of pairs) |
| `-logP_adj` | −log10 of `PAdjusted` |
| `Samples_V1`, `Samples_V2` | Comma-separated samples (only with `--samples`) |

## Notes and limitations

- `OR`, `CILower` and `CIUpper` are reported as `0` when `b` or `c` is zero.
- Only pairs with p < 0.001 are written; with many significant pairs the output file can be very large. Use `--split-pos` when only pairs between two groups of variants are of interest.
- The p-value threshold (`P_VALUE_THRESHOLD`, 0.001) and the batch size (`BATCH_SIZE`) are compile-time constants.
- Tested on macOS 15 (iMac Pro, Radeon Pro Vega 56).

## Citation

Software archive: [10.5281/zenodo.24691042](https://doi.org/10.5281/zenodo.24691042).

If you use **fet_cooccurrence**, please cite the associated publication (see `CITATION.cff`).

## License

Released under the MIT License.

## Contact

Roberto C. Torres  
Medical Research Unit on Infectious and Parasitic Diseases (UIMEIP)  
Instituto Mexicano del Seguro Social (IMSS)  
Mexico City, Mexico
