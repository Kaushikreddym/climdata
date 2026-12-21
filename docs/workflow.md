# Workflow

A run is a configuration plus a sequence of actions. Each step stores its result on the extractor, so the next step needs no arguments.

![climdata workflow: extract, calc_index, to_dataframe, to_csv](assets/climdata_schematic.svg)

## Step by step

```python
from climdata import ClimData

POINT = [
    "dataset=hyras", "lat=52.5", "lon=13.4", "variables=[tasmin,tasmax]",
    "time_range.start_date=2018-06-01", "time_range.end_date=2018-08-31",
    "index=hot_spell_frequency",
]
ex = ClimData(overrides=POINT)

ds = ex.extract()                  # xarray.Dataset
ds_index = ex.calc_index(ds)       # uses cfg.index
df = ex.to_dataframe(ds_index)     # long-form: time, lat, lon, variable, value, units, source
path = ex.to_csv(df)               # FAIR crate by default; fair=False for a bare file
```

## In one call

```python
result = ClimData(overrides=POINT).run_workflow(
    actions=["extract", "calc_index", "to_csv"]
)
result.keys()
```

## Actions

| Action | Method | Needs |
|---|---|---|
| `extract` | `extract()` | `dataset`, location, `variables`, `time_range` |
| `impute` | `impute()` | `impute=<method>` |
| `calc_index` | `calc_index()` | `index=<name>` |
| `reproject` | `reproject()` | `target_projection`, `target_resolution` |
| `to_csv` | `to_dataframe()`, then `to_csv()` | a dataset; `format`: `default`, `simplace`, `monica` ([crop models](crop_model_export.md)) |
| `to_nc` | `to_nc()` | a dataset |
| `upload_netcdf`, `upload_csv` | — | `file=` path to existing data |

## `WorkflowResult`

| Field | Set by |
|---|---|
| `dataset` | `extract`, `upload_*` |
| `index_ds` | `calc_index` |
| `impute_ds` | `impute` |
| `reprojected_ds` | `reproject` |
| `dataframe` | `to_csv` |
| `filename`, `index_filename`, … | `to_csv`, `to_nc` |
| `crate_dir` | `to_csv`, `to_nc` with FAIR output on |
| `cfg` | always |

`to_csv` writes tab-separated files. Each stage is also kept on the extractor: `ex.ds`, `ex.index_ds`, `ex.impute_ds`, `ex.reprojected_ds`.
