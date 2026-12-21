# climdata

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19554925.svg)](https://doi.org/10.5281/zenodo.19554925)
[![PyPI](https://img.shields.io/pypi/v/climdata.svg)](https://pypi.python.org/pypi/climdata)
[![conda-forge](https://img.shields.io/conda/vn/conda-forge/climdata.svg)](https://anaconda.org/conda-forge/climdata)

One configuration-driven API for climate data at a point, box or polygon:
MSWX, CMIP6, NEX-GDDP, W5E5, NASA POWER, DWD stations, HYRAS, HOSTRADA and ERA5,
with xclim indices, bias correction, regridding and FAIR export.

**Documentation: https://Kaushikreddym.github.io/climdata**

## Install

```bash
pip install climdata                 # extras: [impute], [grid], [full]
conda install -c conda-forge xesmf   # optional: conservative regridding, BCSD
```

MSWX and ERA5 need credentials; see [Installation](https://Kaushikreddym.github.io/climdata/installation/).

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

## Links

- [Datasets](https://Kaushikreddym.github.io/climdata/datasets/) · [Workflow](https://Kaushikreddym.github.io/climdata/workflow/) · [Configuration](https://Kaushikreddym.github.io/climdata/configuration/) · [Indices](https://Kaushikreddym.github.io/climdata/indices/)
- [Example notebooks](docs/examples/) · [API reference](https://Kaushikreddym.github.io/climdata/api/)
- [Contributing](docs/contributing.md) · [Changelog](docs/changelog.md) · [Issues](https://github.com/Kaushikreddym/climdata/issues)

## Citation and licence

Cite DOI [10.5281/zenodo.19554925](https://doi.org/10.5281/zenodo.19554925) ([CITATION.cff](CITATION.cff)).
Code is MIT, except the vendored and modified `isimip3basd` (used by `climdata.sdba`), which is AGPL-3.0-or-later; the package as a whole is `MIT AND AGPL-3.0-or-later`. Data keep their providers' licences, and **MSWX is CC BY-NC 4.0 (non-commercial only)**.
See [Citing & licence](https://Kaushikreddym.github.io/climdata/citing/).

Developed within [FAIRagro](https://fairagro.net), funded by the DFG (project 501899475).
