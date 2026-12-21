# climdata

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19554926.svg)](https://doi.org/10.5281/zenodo.19554926)
[![image](https://img.shields.io/pypi/v/climdata.svg)](https://pypi.python.org/pypi/climdata)
[![image](https://img.shields.io/conda/vn/conda-forge/climdata.svg)](https://anaconda.org/conda-forge/climdata)

climdata provides one interface for extracting climate data from many providers
(MSWX, CMIP6, NASA POWER, DWD, HYRAS, ERA5, W5E5, NEX-GDDP and more), computing
extreme indices, and converting results to tabular form. The `ClimData` class is
central: it manages configuration, extraction, index computation and I/O.

## Key features

- Provider-agnostic extraction for a point, a bounding box or a shapefile
- Unit normalization via xclim
- Extreme indices, bias correction (BCSD) and gap filling
- Long-form pandas DataFrames from xarray Datasets
- A workflow runner for chained actions, configured with Hydra
- FAIR output crates that record provenance

## Installation

climdata needs Python 3.10 or newer.

```bash
conda create -n climdata python=3.11 -y
conda activate climdata

# conda-only: xesmf needs the ESMF C library, which pip cannot install
conda install -c conda-forge xesmf

pip install climdata                # from PyPI
# or, from a clone of this repository:
pip install -e .
```

`xesmf` is used for conservative regridding and BCSD bias correction
(`climdata.sdba`). Everything else works without it.

Optional extras:

```bash
pip install "climdata[impute]"   # gap filling with the vendored imputegap
pip install "climdata[grid]"     # Dask-parallel reprojection (odc-geo)
pip install "climdata[full]"     # impute + grid + all ML backends
```

`climdata[impute]` provides SoftImpute, CDRec and XGBOOST gap filling. SoftImpute
and CDRec run on Linux x86-64 only and need OpenBLAS, which conda environments
include. On macOS, XGBOOST needs `brew install libomp`. BRITS also needs PyTorch, which is
not a pip extra. See [docs/installation.md](docs/installation.md#imputation-backends).

## Quick example

```python
from climdata import ClimData

overrides = [
    "dataset=mswx",
    "lat=52.5",
    "lon=13.4",
    "time_range.start_date=2014-01-01",
    "time_range.end_date=2014-12-31",
    "variables=[tasmin,tasmax,pr]",
    "data_dir=/path/to/data",
    "index=tn10p",
]

extractor = ClimData(overrides=overrides)
ds = extractor.extract()                 # xarray.Dataset
ds_index = extractor.calc_index(ds)      # uses cfg.index
df = extractor.to_dataframe(ds_index)
extractor.to_csv(df, filename="index.csv")
```

The same run from the command line:

```bash
climdata dataset=mswx lat=52.5 lon=13.4 \
    time_range.start_date=2014-01-01 time_range.end_date=2014-12-31 \
    "variables=[tasmin,tasmax,pr]" data_dir=/path/to/data index=tn10p
```

To see what is available before extracting anything:

```python
import climdata as cd

cd.list_available_data()
cd.explore("NEXGDDP")
cd.find(variable="pr", frequency="daily")
```

## Workflow runner

Use `run_workflow` for multi-step sequences:

```python
result = extractor.run_workflow(actions=["extract", "calc_index", "to_dataframe", "to_csv"])
```

`WorkflowResult` holds the dataset(s), dataframe(s) and filenames produced.

## Documentation

- Full documentation: https://Kaushikreddym.github.io/climdata
- API reference: [docs/api.md](docs/api.md)
- Example notebooks: [docs/examples/](docs/examples/)
- Default configuration: [climdata/conf/](climdata/conf/)

## Contributing

See [docs/contributing.md](docs/contributing.md). Before opening a pull request, run:

```bash
pip install -r requirements_dev.txt
ruff check .
pytest
```

## Citation

If you use climdata in your research, please cite it. GitHub's "Cite this
repository" button reads [CITATION.cff](CITATION.cff).

**DOI:** https://doi.org/10.5281/zenodo.19554926

```bibtex
@software{muduchuru_climdata,
  title   = {climdata: Automated Climate Data Extraction and Processing},
  author  = {Muduchuru, Kaushik},
  year    = {2026},
  version = {1.1.0},
  doi     = {10.5281/zenodo.19554926},
  url     = {https://github.com/Kaushikreddym/climdata}
}
```

Muduchuru, K. (2026). *climdata: Automated climate data extraction and
processing* (v1.1.0). https://doi.org/10.5281/zenodo.19554926

## Acknowledgements

climdata is developed within FAIRagro, funded by the Deutsche
Forschungsgemeinschaft (DFG, German Research Foundation), project number
501899475.

## Licensing

Code, vendored code and data are under different terms:

- **climdata code:** MIT. See [LICENSE](LICENSE).
- **Vendored code:** keeps its own licence.
  - `climdata/_vendor/isimip3basd` is AGPL-3.0, see its [LICENSE.txt](climdata/_vendor/isimip3basd/LICENSE.txt).
  - `climdata/_vendor/imputegap` is a trimmed copy of ImputeGAP 1.1.1 (MIT), see its [LICENSE.txt](climdata/_vendor/imputegap/LICENSE.txt) and [VENDORED.md](climdata/_vendor/imputegap/VENDORED.md).
- **Data:** climdata only downloads data, and every dataset stays under its
  provider's licence and terms of use. You are responsible for following them.
  In particular:

### MSWX: non-commercial use only

**MSWX** (Multi-Source Weather) is released under the **CC BY-NC 4.0** licence.

- Allowed: academic research, non-profit scientific studies, personal
  projects, non-commercial government or NGO applications.
- Not allowed: commercial use, products or for-profit services.

To access MSWX data:

1. Visit [https://www.gloh2o.org/mswx/](https://www.gloh2o.org/mswx/).
2. Submit a data request for non-commercial use.
3. Once approved, set up a Google Drive service account as described below.

By using MSWX through climdata you agree to the CC BY-NC 4.0 terms.

## Credentials

### Google Drive service account (MSWX)

climdata downloads MSWX files from a shared Google Drive folder using a
**service account**.

1. In the [Google Cloud Console](https://console.cloud.google.com/), create a
   project (Select Project, then New Project).
2. Under **APIs & Services → Library**, enable the **Google Drive API**.
3. Under **IAM & Admin → Service Accounts**, create a service account. No roles
   are needed for read-only Drive access.
4. Open the account, go to **Keys → Add Key → Create new key**, and choose
   **JSON**.
5. Store the key **outside the repository** and point climdata at it, for example
   `dsinfo.MSWX.params.google_service_account=/path/to/service.json`.

> Never commit a service-account key. `climdata/conf/service.json` is gitignored,
> but a key outside the repository is safer.

### Copernicus CDS API key (ERA5)

1. Create an account on the
   [Copernicus Climate Data Store](https://cds.climate.copernicus.eu/).
2. Accept the licence on the ERA5 dataset page you want to use.
3. Copy your API key from your CDS profile into `~/.cdsapirc`:

   ```text
   url: https://cds.climate.copernicus.eu/api
   key: <your-api-key>
   ```

4. Restrict its permissions: `chmod 600 ~/.cdsapirc`.
