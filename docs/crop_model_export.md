# Crop-model export

`to_csv(format="simplace")` or `format="monica"` writes one tab-separated file per grid cell, with DWD-style column names, ready for SIMPLACE or MONICA.

```python
from climdata import ClimData

ex = ClimData(overrides=[
    "dataset=hyras", "variables=[tas,tasmin,tasmax,pr]",
    "box.lat_min=52.40", "box.lat_max=52.42", "box.lon_min=13.40", "box.lon_max=13.42",
    "time_range.start_date=2020-01-01", "time_range.end_date=2020-12-31",
])
ex.extract()
ex.to_dataframe()
out_dir = ex.to_csv(format="simplace", fair=False)
```

Layout: `<out_dir>/<col>/<DATASET>_Daily_C<col>R<row>.csv`; columns run west → east, rows north → south.

| CF name | Column |
|---|---|
| `time` | `Date` |
| `tas` | `TempMean` |
| `tasmin` | `TempMin` |
| `tasmax` | `TempMax` |
| `pr` | `Precipitation` |
| `rsds` | `Radiation` |
| `rlds` | `LongwaveRadiation` |
| `sfcWind` | `Windspeed` |
| `hurs` | `RelHum` |
| `huss` | `SpecHum` |

Units are those of the extracted dataset (see `units` in `to_dataframe()`); convert before export if your model expects others.
