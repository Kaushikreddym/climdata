# Changelog

## v1.3.1 - 2026-12-21

**Bug fixes**:

-   `CITATION.cff` gives a single licence (`MIT`) so Zenodo can archive the
    release; it rejected the v1.3.0 list. The abstract states that the
    vendored ISIMIP3BASD is AGPL-3.0-or-later. No code changes.

## v1.3.0 - 2026-12-21

**Licence**:

-   The package is now declared `MIT AND AGPL-3.0-or-later`. climdata's own
    code stays MIT; the vendored ISIMIP3BASD used by `climdata.sdba` is
    AGPL-3.0-or-later. Its two modified files now carry dated modification
    notices, its README lists every change, and all three licence files ship
    in the wheel. `CITATION.cff` and `codemeta.json` list both licences.

**Bug fixes**:

-   `xclim` capped below 1.0. xclim 1.0 (Python 3.11+) renamed
    `xclim.indices` to `xclim.compute`, so `calc_index` failed on fresh
    installs with `ModuleNotFoundError`.

-   NASA POWER accepts a bounding box, `region` or polygon `aoi`. It used to
    send `latitude=None` to the point API and fail with HTTP 422. Boxes use
    the regional endpoint (one request per variable, tiled at 10°); boxes under
    its 2° minimum are widened for the request and clipped back.

**Documentation**:

-   Docs rewritten around ten sections (install, datasets, workflow,
    configuration, indices, examples, API, citing, FAIRagro). Merged pages:
    `usage`, `common`, `dataset_catalogue`, `MSWX_guide`, `faq`.
    `dwd_format_guide` became `crop_model_export` and now documents the
    `simplace`/`monica` formats that `to_csv` actually supports.
-   Example notebooks cut from 11 to 8: `mswx_example` merged into Getting
    started; `multi_dataset_comparison` and `cmip_obs_comparison` merged into
    Models vs observations (no hvplot/bokeh dependency). The LLM test harness
    moved to `tests/notebooks/`. Outputs and local paths removed; credentialed
    cells tagged `requires-credentials`.
-   Fixed MSWX key overrides in the notebooks (`dsinfo.MSWX`, not
    `dsinfo.mswx`, which Hydra rejects).
-   API reference split into one page per module group, with a new page for
    the climate assistant (`climdata.LLM`); sidebar sections now collapse.
-   Cite the Zenodo concept DOI 10.5281/zenodo.19554925, which always resolves
    to the latest release.
-   CI: `mkdocs build --strict`. `scripts/check_notebooks.py` checks notebooks
    for outputs, local paths and credential tags.

## v1.1.0 - 2026-12-21

**Breaking changes**:

-   Python 3.10 or newer is required (xclim, xsdba and wetterdienst already
    needed it).
-   climdata no longer silences warnings on import. Several modules called
    `warnings.filterwarnings("ignore", category=Warning)`, which hid every
    warning in the whole Python session. You may now see warnings from xarray,
    dask and other libraries that were hidden before.
-   Optional imputation dependencies (`scikit-learn`, `toml`, `ujson`,
    `xgboost`) moved to the new `climdata[impute]` extra. `climdata[full]` no
    longer installs ML backends that only the removed imputegap algorithms used
    (mlflow, optuna, shap, lightgbm, ray and others).

**Bug fixes**:

-   Gap filling now works. The vendored imputegap imported the upstream
    `imputegap` package and loaded its config and compiled libraries from there,
    and those files were not in the repository. As a result `Imputer.impute()`
    failed with `ModuleNotFoundError` for every method. The vendored copy is now
    self-contained: it ships `default_values.toml` and the precompiled CDRec and
    SoftImpute libraries, byte-identical to upstream 1.1.1. They work on Linux
    x86-64; on Windows and macOS use XGBOOST or BRITS.
-   `Imputer` flattened `(variable, time, lat, lon)` into series in the wrong
    order, which mixed time steps across grid cells. It also undid the
    normalisation with statistics that contained NaN, so any series with a gap
    came back all-NaN. Both are fixed, and real end-to-end imputation tests were
    added.
-   Compatibility with xclim 1.x: indicators now return a one-variable
    `Dataset`, which `extreme_index` unwraps. The vendored XGBOOST imputer no
    longer fails with pandas 3.
-   The dataset catalogue (`list_available_data`, `explore`, `find`) was empty
    on Windows: `parameters.yaml` was read with the system encoding (cp1252)
    instead of UTF-8, and the error was swallowed.

**New features**:

-   `climdata` command-line tool: `climdata key=value ...` runs extract →
    (index) → CSV, with `--help` and `--version`. The console script was
    declared before but pointed at a module that did not exist.
-   `climdata[impute]` extra. `climdata[full]` now includes `impute` and `grid`.

**Improvements**:

-   `import climdata` no longer loads the vendored imputegap, and the
    `pycatch22` warning is gone (nothing uses it). Imputation is imported only
    when it is used.
-   Vendored imputegap trimmed to the four methods climdata exposes (SoftImpute,
    CDRec, XGBOOST, BRITS): 308 unused files (about 93 MB of datasets, notebooks,
    slides, C++ sources and other algorithms) removed. The upstream MIT licence
    and a `VENDORED.md` describing the changes were added.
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
