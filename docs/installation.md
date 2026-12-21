# Installation

Python 3.10 or newer. Conda is easiest for the geospatial stack.

```bash
conda create -n climdata -c conda-forge python=3.11 xesmf -y
conda activate climdata
pip install climdata
```

From source: `pip install -e .` in a clone of the repository.

## Extras

| Install | Adds |
|---|---|
| `pip install "climdata[impute]"` | Gap filling (SoftImpute, CDRec, XGBOOST) |
| `pip install "climdata[grid]"` | Dask-parallel reprojection (`odc-geo`) |
| `pip install "climdata[full]"` | `impute` + `grid` |
| `conda install -c conda-forge xesmf` | Conservative regridding and BCSD (`climdata.sdba`); not pip-installable |
| `pip install torch --index-url https://download.pytorch.org/whl/cpu` | `impute=BRITS` |

| Imputation method | Platforms |
|---|---|
| `SoftImpute`, `CDRec` | Linux x86-64; needs OpenBLAS (`conda install -c conda-forge libopenblas`) |
| `XGBOOST` | All; macOS needs `brew install libomp` |
| `BRITS` | All; needs PyTorch |

## Credentials

Only MSWX and ERA5 need an account.

- [ ] **MSWX** (CC BY-NC 4.0): request access at [gloh2o.org/mswx](https://www.gloh2o.org/mswx/).
- [ ] Create a Google Cloud service account with the **Google Drive API** enabled; download its JSON key.
- [ ] Save the key as `conf/service.json` in your working directory, or pass
      `dsinfo.MSWX.params.google_service_account=/path/to/key.json`. Never commit it.
- [ ] **ERA5**: register at the [Copernicus CDS](https://cds.climate.copernicus.eu/), accept the dataset licence, and write `~/.cdsapirc`:

```text
url: https://cds.climate.copernicus.eu/api
key: <your-api-key>
```

- [ ] `chmod 600 ~/.cdsapirc conf/service.json`

## Check

```python
import climdata

print(climdata.__version__)
climdata.list_available_data()
```
