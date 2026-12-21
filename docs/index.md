# climdata

[![PyPI](https://img.shields.io/pypi/v/climdata.svg)](https://pypi.python.org/pypi/climdata)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19554926.svg)](https://doi.org/10.5281/zenodo.19554926)

One configuration-driven API for climate data at a point, box or polygon.

- **Extract** from [ten providers](datasets.md) (observations, reanalyses, CMIP6) with CF variable names and units.
- **Compute** [45 xclim indices](indices.md) declared in configuration, not code.
- **Export** long-form DataFrames, CSV, NetCDF, crop-model files or a FAIR RO-Crate.

## Install

```bash
pip install climdata
```

## Quick start

```python
from climdata import ClimData

ex = ClimData(overrides=[
    "dataset=hyras", "lat=52.5", "lon=13.4", "variables=[tasmin,tasmax]",
    "time_range.start_date=2018-06-01", "time_range.end_date=2018-08-31",
    "index=hot_spell_frequency",
])
ds = ex.extract()                          # xarray.Dataset
df = ex.to_dataframe(ex.calc_index(ds))    # long-form pandas
```

Change `dataset=` to switch providers; variable names and units stay the same.
Next: [Workflow](workflow.md) · [Configuration](configuration.md) · [Examples](examples.md).
