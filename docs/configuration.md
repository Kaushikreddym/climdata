# Configuration

climdata is configured with [Hydra](https://hydra.cc). Defaults live in `climdata/conf/`, and the first run copies them to `./conf`, where you can edit them. Overrides apply on top.

| Key | Default | Meaning |
|---|---|---|
| `dataset` | `MSWX` | Provider key, case-insensitive ([Datasets](datasets.md)) |
| `variables` | all | CF names, e.g. `[tasmin,tasmax,pr]` |
| `time_range.start_date`, `.end_date` | `1989-01-01`, `2020-12-31` | ISO dates |
| `lat`, `lon` | `null` | Point extraction |
| `box.lat_min` … `box.lon_max` | `null` | Bounding box |
| `region` | `null` | Named box: `europe`, `germany`, `asia`, `india`, `usa` |
| `aoi` | `null` | GeoJSON point or polygon (string) |
| `shapefile` | `null` | Path to a polygon file |
| `data_dir` | `./data` | Download cache |
| `index` | `null` | [Index](indices.md) name |
| `impute` | `null` | `BRITS`, `XGBOOST`, `CDRec`, `SoftImpute` |
| `experiment_id`, `source_id`, `table_id` | `historical`, `MIROC6`, `day` | CMIP6 selection |
| `target_projection`, `target_resolution` | `null` | Reprojection target, e.g. `EPSG:4326`, `0.1 deg` |
| `regrid.method` | `bilinear` | `nearest`, `bilinear`, `average`, … |
| `output.out_dir` | `.` | Output folder |
| `output.fair.enabled` | `true` | Write into an RO-Crate |
| `dsinfo.<DATASET>.params.*` | — | Provider settings, e.g. `dsinfo.MSWX.params.google_service_account` |
| `extinfo.indices.<name>.args.*` | — | Index arguments |

Resolution units must match the CRS: `km`/`m` for projected, `deg`/`arcsec` for geographic.

## Overrides

Bounding box and region:

```python
from climdata import ClimData

ex = ClimData(overrides=[
    "dataset=hyras", "variables=[tas]",
    "box.lat_min=52.3", "box.lat_max=52.7", "box.lon_min=13.0", "box.lon_max=13.8",
    "time_range.start_date=2014-01-01", "time_range.end_date=2014-01-31",
])
```

CMIP6 scenario and model:

```python
ex = ClimData(overrides=[
    "dataset=cmip", "lat=52.5", "lon=13.4", "variables=[tas,pr]",
    "experiment_id=ssp245", "source_id=MPI-ESM1-2-LR",
    "time_range.start_date=2050-01-01", "time_range.end_date=2050-12-31",
])
```

Index argument (`+` adds a key absent from the defaults):

```python
ex = ClimData(overrides=[
    "dataset=hyras", "region=germany", "variables=[tasmin,tasmax]",
    "index=heat_wave_frequency",
    "+extinfo.indices.heat_wave_frequency.args.thresh_tasmin='18 degC'",
])
```

The same overrides work on the command line:

```bash
climdata dataset=hyras lat=52.5 lon=13.4 "variables=[tasmin,tasmax]" index=hot_spell_frequency
```
