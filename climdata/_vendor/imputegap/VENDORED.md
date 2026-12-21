# Vendored imputegap

- **Upstream:** [ImputeGAP](https://github.com/eXascaleInfolab/ImputeGAP), version 1.1.1
  (PyPI `imputegap==1.1.1`)
- **Licence:** MIT, see [LICENSE.txt](LICENSE.txt)

## Why it is vendored

The upstream package requires `pycatch22`, which cannot be installed reliably
with pip on every platform. climdata uses only a small part of imputegap, so
it carries that part here.

## What is kept

Only what climdata's `Imputer` needs for its four methods, **SoftImpute**,
**CDRec**, **XGBOOST** and **BRITS**:

- `recovery/` (`imputation`, `manager`, `evaluation`, `downstream`), `tools/utils.py`
- `algorithms/` for the four methods
- `wrapper/AlgoPython/BRITS/` (needs PyTorch)
- `env/default_values.toml`
- `algorithms/lib/lib_cdrec.{so,dylib}` and `lib_soft_impute.{so,dylib}`. These
  are the precompiled libraries from the upstream 1.1.1 wheel, byte-identical,
  for Linux x86-64 and macOS arm64. On Linux they need OpenBLAS
  (`libopenblas.so.0`). The macOS libraries are linked against Homebrew's
  `armadillo` 14, `arpack` and `openblas` under `/opt/homebrew`. Homebrew now
  ships armadillo 15, so they do not load; rebuilding them from the upstream
  C++ sources on a Mac would restore macOS support.

Upstream datasets, notebooks, slides, benchmark and optimisation tooling, the
C++ sources and the other algorithms were removed in climdata 1.1.0.
`recovery/imputation.py` still contains the branches for the removed
algorithms; calling them raises `ModuleNotFoundError`.

## Local changes

- Absolute `imputegap.` imports point to `climdata._vendor.imputegap.`.
- `tools/utils.py` loads `env/` and `algorithms/lib/` from this package, not
  from an installed upstream `imputegap`. A library that fails to load raises
  an `OSError` that names the supported platforms and OpenBLAS.
- `env/default_values.toml`: plot colours differ from upstream.
- `algorithms/xgboost.py`: columns without gaps are skipped and a single
  mask is used for prediction and assignment (pandas >= 3 rejected the
  upstream code).
