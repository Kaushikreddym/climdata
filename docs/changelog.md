# Changelog

## v1.1.0 - 2026-12-21

**Breaking changes**:

-   Python 3.10 or newer is required (xclim, xsdba and wetterdienst already
    needed it).
-   climdata no longer silences warnings on import. Several modules called
    `warnings.filterwarnings("ignore", category=Warning)`, which hid every
    warning in the whole Python session. You may now see warnings from xarray,
    dask and other libraries that were hidden before.
-   Optional imputation dependencies (`scikit-learn`, `toml`, `xlsxwriter`,
    `ujson`) moved to the new `climdata[impute]` extra.

**New features**:

-   `climdata` command-line tool: `climdata key=value ...` runs extract →
    (index) → CSV, with `--help` and `--version`. The console script was
    declared before but pointed at a module that did not exist.
-   `climdata[impute]` extra. `climdata[full]` now includes `impute` and `grid`.

**Improvements**:

-   `import climdata` no longer loads the vendored imputegap or warns about
    `pycatch22`. Imputation is imported only when it is used.
-   Runtime requirements now match the code. `netCDF4` and `h5netcdf` are
    declared, since several readers need them. Direct imports (`numpy`,
    `shapely`, `fsspec`, `cf_xarray`, `omegaconf`, `pyyaml`, `urllib3`) are
    listed. Unused packages and dev tools were removed.
-   Packaging: licence metadata uses the SPDX `license = "MIT"` format; the
    wheel is tagged `py3` only. The GUI, the research scripts in
    `climdata/sdba_usecase` and the usecase notebooks are left out of the sdist.
-   Download shell scripts moved to `scripts/`, and the LLM demo notebook moved
    to `docs/examples/llm/`; neither ships in the package any more.
-   Linting switched from flake8 to ruff (`ruff check .`). All findings are fixed.
-   Metadata: `CITATION.cff` and `codemeta.json` match the package version and
    are now updated by bump-my-version. The ISIMIP3BASD reference title is
    corrected, and the DFG funding (FAIRagro, project number 501899475) is
    recorded.
-   README rewritten: working links, the CLI, the extras, and a licensing
    section that separates the MIT code, the vendored code and the provider
    data licences (MSWX: CC BY-NC 4.0).

**Housekeeping**:

-   Removed committed `.DS_Store` files and a broken `pyside-setup` submodule
    entry; `usecase/` is no longer tracked.
-   GUI build scripts moved from `build/` to `climdata_gui/build/`.
