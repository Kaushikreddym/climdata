# Bias correction & downscaling

`climdata.sdba` wraps ISIMIP3BASD (Lange, 2019): bias-correct a GCM at its own resolution, then downscale it to the observation grid. Needs `xesmf` (conda). The fine grid must be an integer multiple of the coarse grid.

```python
import numpy as np
import pandas as pd
import xarray as xr

from climdata.sdba import BCSD


def field(lat, lon, start, years, offset):
    time = pd.date_range(start, periods=365 * years, freq="D")
    season = 10 * np.sin(2 * np.pi * time.dayofyear.to_numpy() / 365)[:, None, None]
    noise = np.random.default_rng(0).normal(0, 2, (time.size, lat.size, lon.size))
    tas = 283.15 + offset + season + noise
    ds = xr.Dataset({"tas": (("time", "lat", "lon"), tas)},
                    coords={"time": time, "lat": lat, "lon": lon})
    ds.tas.attrs["units"] = "K"
    return ds


fine = np.arange(50.05, 52.0, 0.1), np.arange(10.05, 12.0, 0.1)   # 0.1°
coarse = np.arange(50.5, 52.0, 1.0), np.arange(10.5, 12.0, 1.0)   # 1°

obs_fine = field(*fine, "2001-01-01", 5, 0.0)
sim_hist = field(*coarse, "2001-01-01", 5, 2.0)     # model runs 2 K warm
sim_fut = field(*coarse, "2041-01-01", 5, 4.0)

paths = BCSD(variable="tas").run(
    obs_fine=obs_fine, sim_hist_coarse=sim_hist, sim_fut_coarse=sim_fut,
    output_path="bcsd_out", model="demo", scenario="ssp585",
)
paths[:2]
```

Pass a list (`BCSD(variable=["pr", "tas", "tasmax", "tasmin"])`) for multivariate (MBCn) bias correction; `run()` then returns `{variable: [paths]}`. Downscaling stays univariate. To keep `tasmin ≤ tas ≤ tasmax`, correct `dtr` instead of `tasmax` and apply `climdata.sdba.temperature.enforce_temperature_order`.

| Variable | Distribution | Trend preservation | Bounds |
|---|---|---|---|
| `tas` | normal | additive | — |
| `pr` | gamma | mixed | ≥ 0 |
| `rsds` | beta | bounded | [0, max] |
| `hurs` | beta | bounded | [0, 100] |
| `sfcWind` | Weibull | mixed | ≥ 0 |

Defaults live in `BiasCorrection.DEFAULT_CONFIGS`; override them with `bias_correction_kwargs`. Worked example on real data: [BCSD notebook](examples/sdba/sdba.ipynb).
