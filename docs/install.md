# Installation

## Dependencies
- C++17 compiler with OpenMP
- Boost (Boost.Math headers)
- OpenCL headers + runtime (GPU optional; CPU OpenCL fallback supported)

## Linux
```bash
sudo apt-get install g++ libboost-dev ocl-icd-opencl-dev
make
```

## macOS
```bash
brew install gcc boost
make CXX=g++-15
```

This produces `./fet_cooccurrence`.

## Minimal test
```bash
make run
Rscript tests/validate_fisher.R
```
