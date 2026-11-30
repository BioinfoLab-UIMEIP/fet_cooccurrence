# fet_cooccurrence

## Pairwise Fisher's exact tests between variants

![License](https://img.shields.io/badge/license-MIT-blue)
![Language](https://img.shields.io/badge/language-C++17-blue)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20macOS-lightgrey)

**fet_cooccurrence** tests all pairs of variants in a VCF file with Fisher's exact test, using hybrid **CPU + GPU (OpenCL)** acceleration, and reports odds ratios, confidence intervals, exact p-values and Bonferroni-adjusted p-values.

## Quick start

```bash
git clone https://github.com/BioinfoLab-UIMEIP/fet_cooccurrence
cd fet_cooccurrence
make CXX=g++-15
./fet_cooccurrence examples/example.vcf out.tsv --biallelic-only
```

- Installation: [install](install.md)
- Usage: [usage](usage.md)
