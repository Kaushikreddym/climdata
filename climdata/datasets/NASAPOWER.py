"""NASA POWER point and regional access.

The POWER (Prediction Of Worldwide Energy Resources) daily API serves
agro-climatology time series on a 0.5° × 0.625° grid. A point request
(``lat``/``lon``) returns one series; a box (``box.*``, ``region`` or a polygon
``aoi``) goes to the regional endpoint and returns a ``(time, lat, lon)`` grid.

Example:
    >>> power = POWER(cfg)          # doctest: +SKIP
    >>> power.fetch()               # doctest: +SKIP
    >>> power.load()                # doctest: +SKIP
    >>> power.ds                    # doctest: +SKIP
"""

import math

import numpy as np
import requests
import pandas as pd
import xarray as xr
from omegaconf import OmegaConf

POINT_URL = "https://power.larc.nasa.gov/api/temporal/daily/point"
REGIONAL_URL = "https://power.larc.nasa.gov/api/temporal/daily/regional"
# Limits of the regional endpoint: one parameter per request, at most 366 days,
# and a latitude and longitude range each between 2 and 10 degrees.
REGIONAL_MIN_SPAN = 2.0
REGIONAL_MAX_SPAN = 10.0


class POWER:
    """Fetch and assemble NASA POWER daily data for a point or a box.

    Follows the same ``fetch`` → ``load`` → ``extract`` lifecycle as the gridded
    providers, so :class:`~climdata.utils.wrapper_workflow.ClimateExtractor` can
    drive it identically. The location comes from the configuration: ``lat`` and
    ``lon`` select the point endpoint; otherwise ``box.*``, or ``region`` (looked
    up in ``bounds``), selects the regional endpoint. Regional requests are made
    once per variable and split into tiles of at most 10°. Boxes narrower than
    the endpoint's 2° minimum are widened for the request and clipped back
    afterwards, keeping the nearest grid cell if none falls inside. Periods
    longer than a year are requested one calendar year at a time.

    Variable names are translated through ``cfg.dsinfo.POWER.variables``: CF names
    (``tasmax``, ``pr``) on the climdata side, POWER ``api_id`` codes
    (``T2M_MAX``, ``PRECTOTCORR``) on the wire.

    Attributes:
        cfg (DictConfig): Hydra configuration supplying ``lat``/``lon`` or
            ``box``/``region``, ``variables``, ``time_range`` and ``dsinfo.POWER``.
        raw (dict | None): The decoded JSON response, set by :meth:`fetch`. For a
            box: ``{"box": {...}, "features": {variable: [GeoJSON features]}}``.
        ds (xr.Dataset | None): The assembled dataset, set by :meth:`load`.
    """

    def __init__(self, cfg):
        """Bind a configuration.

        No network call is made here.

        Args:
            cfg (DictConfig): Configuration with ``lat``, ``lon``, ``variables``,
                ``time_range.start_date`` / ``.end_date``, and a
                ``dsinfo.POWER.variables`` mapping.
        """
        self.cfg = cfg
        self.raw = None
        self.ds = None

    # ---------------------------------------------------------
    # Step 1: Fetch data from NASA POWER
    # ---------------------------------------------------------
    def fetch(self):
        """Request the daily point series from the POWER API.

        Builds a single query for all configured variables over the full
        configured date range and stores the decoded JSON on :attr:`raw`.

        Returns:
            None: The response is stored on :attr:`raw`.

        Raises:
            requests.HTTPError: If the API returns a non-2xx status — most often
                an unsupported variable code or an out-of-range date.
            KeyError: If a configured variable has no ``api_id`` in
                ``cfg.dsinfo.POWER.variables``.
        """
        lat, lon = self._get("lat"), self._get("lon")
        box = None if (lat is not None and lon is not None) else self._box()
        if box is None and (lat is None or lon is None):
            raise ValueError(
                "NASA POWER needs a location: set lat and lon, a box "
                "(box.lat_min ... box.lon_max), a region or an aoi."
            )

        start = self.cfg.time_range.start_date.replace("-", "")
        end = self.cfg.time_range.end_date.replace("-", "")
        api_ids = {v: self.cfg.dsinfo.POWER.variables[v].api_id for v in self.cfg.variables}

        if box is None:
            r = requests.get(POINT_URL, params={
                "parameters": ",".join(api_ids.values()), "community": "AG",
                "latitude": lat, "longitude": lon,
                "start": start, "end": end, "format": "JSON",
            })
            r.raise_for_status()
            self.raw = r.json()
            return

        features = {}
        for var, api_id in api_ids.items():
            features[var] = []
            for tile in _tiles(_widen(box)):
                for chunk_start, chunk_end in _years(start, end):
                    r = requests.get(REGIONAL_URL, params={
                        "parameters": api_id, "community": "AG",
                        "latitude-min": tile["lat_min"], "latitude-max": tile["lat_max"],
                        "longitude-min": tile["lon_min"], "longitude-max": tile["lon_max"],
                        "start": chunk_start, "end": chunk_end, "format": "JSON",
                    })
                    r.raise_for_status()
                    features[var].extend(r.json()["features"])
        self.raw = {"box": box, "features": features}

    def _get(self, key):
        """Config value or ``None`` if the key is absent."""
        return OmegaConf.select(self.cfg, key, default=None)

    def _box(self):
        """The requested bounding box from ``box.*`` or ``region``, else ``None``."""
        box = self._get("box")
        if box is not None and box.get("lat_min") is not None:
            return {k: float(box[k]) for k in ("lat_min", "lat_max", "lon_min", "lon_max")}
        region = self._get("region")
        if region is not None:
            b = self.cfg.bounds[region]
            return {k: float(b[k]) for k in ("lat_min", "lat_max", "lon_min", "lon_max")}
        return None

    # ---------------------------------------------------------
    # Step 2: Load JSON into xarray Dataset
    # ---------------------------------------------------------
    def load(self):
        """Convert the fetched JSON into an :class:`xarray.Dataset`.

        Renames POWER ``api_id`` columns back to CF names, parses the
        ``YYYYMMDD`` keys into a ``time`` coordinate, attaches the request's
        latitude and longitude as scalar coordinates, and copies ``long_name``
        and ``units`` from the configuration onto each variable.

        POWER encodes gaps as the sentinel ``-999``; those values are passed
        through unchanged, so screen for them before computing statistics.

        Returns:
            None: The dataset is stored on :attr:`ds`.

        Raises:
            TypeError: If :meth:`fetch` has not been called (``raw`` is ``None``).
            KeyError: If the response carries no ``properties.parameter`` block,
                which is how the API reports a rejected request.
        """
        if "features" in self.raw:
            self._load_regional()
            return

        data = self.raw["properties"]["parameter"]

        df = pd.DataFrame(data)
        df.index = pd.to_datetime(df.index, format="%Y%m%d")
        var_map = {
            v.api_id: cmip_id
            for cmip_id, v in self.cfg.dsinfo.POWER.variables.items()
        }
        df = df.rename(columns=var_map)
        self.ds = xr.Dataset.from_dataframe(df)

        # Add coords
        self.ds = self.ds.assign_coords(
            latitude=self.cfg.lat,
            longitude=self.cfg.lon
        )
        self.ds = self.ds.rename({"index":"time"})
        self.ds.latitude.attrs["units"] = "degrees_north"
        self.ds.longitude.attrs["units"] = "degrees_east"

        for cmip_id in self.ds.data_vars:
            if cmip_id in self.cfg.dsinfo.POWER.variables:
                vinfo = self.cfg.dsinfo.POWER.variables[cmip_id]

                self.ds[cmip_id].attrs.update({
                    "long_name": vinfo.long_name,
                    "units": vinfo.units,
                    "source": "NASA POWER",
                    "api_id": vinfo.api_id,
                })

    def _load_regional(self):
        """Assemble regional features into a ``(time, lat, lon)`` dataset."""
        box = self.raw["box"]
        arrays = {}
        for var, feats in self.raw["features"].items():
            api_id = self.cfg.dsinfo.POWER.variables[var].api_id
            cells = {}                          # (lat, lon) -> {YYYYMMDD: value}
            for f in feats:                     # merges years; tile edges overlap
                lon_f, lat_f = f["geometry"]["coordinates"][:2]
                cells.setdefault((lat_f, lon_f), {}).update(f["properties"]["parameter"][api_id])
            days = sorted(next(iter(cells.values())))
            lats = sorted({k[0] for k in cells})
            lons = sorted({k[1] for k in cells})
            grid = np.full((len(days), len(lats), len(lons)), np.nan)
            for (lat_f, lon_f), values in cells.items():
                grid[:, lats.index(lat_f), lons.index(lon_f)] = [values[d] for d in days]
            arrays[var] = xr.DataArray(
                grid, dims=("time", "lat", "lon"),
                coords={"time": pd.to_datetime(days, format="%Y%m%d"),
                        "lat": lats, "lon": lons},
            )
        ds = xr.Dataset(arrays).sortby(["lat", "lon"])
        ds = ds.sel(lat=_inside(ds.lat.values, box["lat_min"], box["lat_max"]),
                    lon=_inside(ds.lon.values, box["lon_min"], box["lon_max"]))
        ds.lat.attrs["units"] = "degrees_north"
        ds.lon.attrs["units"] = "degrees_east"
        for var in ds.data_vars:
            vinfo = self.cfg.dsinfo.POWER.variables[var]
            ds[var].attrs.update({"long_name": vinfo.long_name, "units": vinfo.units,
                                  "source": "NASA POWER", "api_id": vinfo.api_id})
        self.ds = ds

    # ---------------------------------------------------------
    # Step 3: Extract (temporal subsetting etc.)
    # ---------------------------------------------------------
    def extract(self, start=None, end=None):
        """Narrow the loaded dataset to a time window.

        There is no spatial argument: the API already returned exactly one point.
        Calling with neither bound is a no-op, which is what lets the generic
        workflow invoke ``extract`` unconditionally.

        Args:
            start (str | datetime, optional): Inclusive start of the window.
                Open-ended if ``None``.
            end (str | datetime, optional): Inclusive end of the window.
                Open-ended if ``None``.

        Returns:
            None: :attr:`ds` is replaced in place.
        """
        if start or end:
            self.ds = self.ds.sel(time=slice(start, end))

    # ---------------------------------------------------------
    # Step 4: Save methods (same API as CMIP)
    # ---------------------------------------------------------
    def save_netcdf(self, filename):
        """Write the loaded dataset to NetCDF.

        Args:
            filename (str): Destination path. The parent directory must exist.

        Returns:
            None
        """
        self.ds.to_netcdf(filename)

    def save_csv(self, filename):
        """Write the loaded dataset to CSV, one row per timestep.

        Args:
            filename (str): Destination path. The parent directory must exist.

        Returns:
            None
        """
        self.ds.to_dataframe().to_csv(filename)


def _widen(box, min_span=REGIONAL_MIN_SPAN):
    """Grow a box to the regional endpoint's minimum span, about its centre."""
    out = dict(box)
    for lo, hi, limit in (("lat_min", "lat_max", 90.0), ("lon_min", "lon_max", 180.0)):
        span = out[hi] - out[lo]
        if span < min_span:
            mid = (out[hi] + out[lo]) / 2
            out[lo] = max(-limit, mid - min_span / 2)
            out[hi] = min(limit, out[lo] + min_span)
            out[lo] = out[hi] - min_span
    return out


def _tiles(box, max_span=REGIONAL_MAX_SPAN):
    """Split a box into tiles of at most ``max_span`` degrees (each ≥ 2°)."""
    def edges(lo, hi):
        n = max(1, math.ceil((hi - lo) / max_span))
        step = (hi - lo) / n
        return [(lo + i * step, lo + (i + 1) * step) for i in range(n)]

    return [{"lat_min": a, "lat_max": b, "lon_min": c, "lon_max": d}
            for a, b in edges(box["lat_min"], box["lat_max"])
            for c, d in edges(box["lon_min"], box["lon_max"])]


def _years(start, end):
    """Split ``YYYYMMDD`` bounds into calendar-year chunks (≤ 366 days each)."""
    first, last = int(start[:4]), int(end[:4])
    return [(start if y == first else f"{y}0101", end if y == last else f"{y}1231")
            for y in range(first, last + 1)]


def _inside(values, lo, hi):
    """Grid values within ``[lo, hi]``; the nearest one if none falls inside."""
    values = np.asarray(values)
    keep = values[(values >= lo) & (values <= hi)]
    if keep.size:
        return keep
    return values[[np.abs(values - (lo + hi) / 2).argmin()]]
