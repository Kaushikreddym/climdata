# Installation

## Stable release

A conda environment is recommended, because several of climdata's geospatial
dependencies (`cartopy`, `rasterio`, `geopandas`) are considerably easier to
install that way:

```bash
conda create -n climdata python=3.11 -y
conda activate climdata

pip install climdata
```

## From source

```bash
git clone https://github.com/Kaushikreddym/climdata
cd climdata
pip install -e .
```

Or directly:

```bash
pip install git+https://github.com/Kaushikreddym/climdata
```

## Optional extras

Most providers work with the base install. These add capability:

| Extra | Command | Enables |
|---|---|---|
| Imputation | `pip install climdata[impute]` | Gap filling with the vendored imputegap |
| Regridding (Dask) | `pip install climdata[grid]` | Parallel reprojection via `odc-geo` |
| Everything optional | `pip install climdata[full]` | `impute` + `grid` + all ML backends |
| Conservative regridding (conda only) | `conda install -c conda-forge xesmf` | Area-weighted regridding, and BCSD. Not installable with pip: it needs the ESMF C library |
| Bias correction | `conda install -c conda-forge iris` | `climdata.sdba` |

The provider clients (intake-esm, isimip-client, wetterdienst, cdsapi) and the
plotting stack (cartopy, matplotlib) are part of the base install.

### Imputation backends

climdata fills gaps with four methods from a vendored copy of
[ImputeGAP](https://github.com/eXascaleInfolab/ImputeGAP) 1.1.1:

| Method | Needs | Platforms |
|---|---|---|
| `SoftImpute`, `CDRec` | `pip install climdata[impute]` | Linux x86-64 |
| `XGBOOST` | `pip install climdata[impute]` | all (macOS: `brew install libomp`) |
| `BRITS` | `climdata[impute]` + PyTorch | all |

`SoftImpute` and `CDRec` use precompiled C++ libraries that ship with climdata.
On Linux they need OpenBLAS (`libopenblas.so.0`). Conda environments already
have it; otherwise run `conda install -c conda-forge libopenblas` or install
your distribution's OpenBLAS package (for example `apt install libopenblas0`).

They are not available on Windows or macOS; use `XGBOOST` or `BRITS` there.
The upstream macOS libraries are linked against Homebrew's armadillo 14, and
Homebrew now ships armadillo 15, so they no longer load.

On macOS, `XGBOOST` needs the OpenMP runtime: `brew install libomp`.

`BRITS` needs PyTorch, which climdata does not install because it is large and
platform-specific:

```bash
# CPU build, sufficient for gap filling
pip install torch --index-url https://download.pytorch.org/whl/cpu
```

For GPU builds see the [PyTorch installation guide](https://pytorch.org/get-started/locally/).

## Credentials

Three providers need an account. The rest need nothing.

### MSWX — Google Drive service account

MSWX is distributed from a shared Google Drive folder, so downloads go through
the Drive API with a service-account key. The [MSWX guide](MSWX_guide.md) walks
through creating one, and covers the CC BY-NC 4.0 licence terms.

Once you have the key:

```bash
mkdir -p ~/.climdata
mv ~/Downloads/your-key.json ~/.climdata/service.json
chmod 600 ~/.climdata/service.json
```

```python
overrides = [
    "dataset=mswx", ...,
    "dsinfo.MSWX.params.google_service_account=~/.climdata/service.json",
]
```

The key is only required for data not already on disk.

### ERA5 — Copernicus CDS

1. Register at the [Copernicus Climate Data Store](https://cds.climate.copernicus.eu/user/register).
2. Open your [user profile](https://cds.climate.copernicus.eu/user) and reveal your API key.
3. Write `~/.cdsapirc`:

    ```
    url: https://cds.climate.copernicus.eu/api
    key: <your-api-key>
    ```

4. Restrict the permissions: `chmod 600 ~/.cdsapirc`

You must also accept each dataset's licence once, in the CDS web interface,
before the API will serve it.

### ISIMIP

No account is needed, only the client:

```bash
pip install isimip-client
```

## Checking the install

```python
import climdata as cd

print(cd.__version__)
cd.list_available_data()        # should print the catalogue
```

If that prints eleven providers, the configuration was found and you are ready.

## Development

```bash
pip install -e .
pip install -r requirements_dev.txt

pytest tests/                   # the offline suite
```

The test suite is offline by default. `tests/test_datasets_extraction.py` and
`tests/test_point_workflow.py` need real data paths and credentials and skip
themselves when `CI` is set.
