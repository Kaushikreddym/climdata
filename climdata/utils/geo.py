"""Coordinate-order-safe spatial selection on regular lat/lon grids.

``ds.sel(lat=slice(lat_min, lat_max))`` silently returns *zero* rows when the
latitude axis is stored north-to-south, as ISIMIP (W5E5, CMIP-W5E5) and many
CMIP files are. A box over a 0..360 longitude axis has the same problem for
negative longitudes. :func:`select_box` selects by boolean index on the 1-D
coordinates instead, so it works whatever the axis order or longitude
convention, and keeps the dataset's own coordinate order.
"""

from __future__ import annotations

import logging
from typing import Mapping, Optional, Tuple

import numpy as np
import xarray as xr

logger = logging.getLogger(__name__)

_LAT_NAMES = ("lat", "latitude")
_LON_NAMES = ("lon", "longitude")


def _find(ds, names, given):
    if given is not None:
        return given
    for n in names:
        if n in ds.coords or n in ds.dims:
            return n
    raise ValueError(f"No coordinate named any of {names} in the dataset.")


def _wrap180(x):
    return ((np.asarray(x, dtype=float) + 180.0) % 360.0) - 180.0


def _axis_mask(vals, lo, hi, *, periodic=False):
    """Boolean mask of ``vals`` inside ``[lo, hi]``.

    With ``periodic`` (longitude) both sides are compared on -180..180, and a
    box with ``lo > hi`` there is taken to cross the antimeridian.
    """
    if periodic:
        v, lo, hi = _wrap180(vals), float(_wrap180(lo)), float(_wrap180(hi))
        if lo <= hi:
            return (v >= lo) & (v <= hi)
        return (v >= lo) | (v <= hi)
    v = np.asarray(vals, dtype=float)
    return (v >= lo) & (v <= hi)


def _nearest_if_inside(vals, lo, hi, mask, *, periodic=False):
    """For a box narrower than one cell, fall back to the cell nearest its centre.

    Only when the box lies within the axis' extent: a box outside the data's
    coverage stays empty so the caller can report it.
    """
    if mask.any() or vals.size == 0:
        return mask
    v = _wrap180(vals) if periodic else np.asarray(vals, dtype=float)
    centre = float(_wrap180((lo + hi) / 2.0)) if periodic else (lo + hi) / 2.0
    step = float(np.nanmedian(np.abs(np.diff(np.sort(v))))) if v.size > 1 else 0.0
    if not periodic and not (np.nanmin(v) - step <= centre <= np.nanmax(v) + step):
        return mask
    dist = np.abs(v - centre)
    if periodic:
        dist = np.minimum(dist, 360.0 - dist)
    if step and dist.min() > step:
        return mask
    out = np.zeros_like(mask)
    out[int(np.nanargmin(dist))] = True
    return out


def select_box(
    ds,
    lat_min: float,
    lat_max: float,
    lon_min: float,
    lon_max: float,
    *,
    lat: Optional[str] = None,
    lon: Optional[str] = None,
):
    """Subset ``ds`` to a lat/lon box, whatever the axis order or lon convention.

    Args:
        ds (xr.Dataset | xr.DataArray): Data on 1-D latitude/longitude
            dimension coordinates (2-D coordinates are masked instead).
        lat_min, lat_max, lon_min, lon_max (float): Box bounds in degrees;
            longitudes may be given on either -180..180 or 0..360. Swapped
            latitude bounds are accepted.
        lat, lon (str, optional): Coordinate names; found automatically.

    Returns:
        Same type as ``ds``: the cells inside the box. A box narrower than one
        cell yields the nearest cell; a box outside the grid yields an empty
        selection.
    """
    lat_name = _find(ds, _LAT_NAMES, lat)
    lon_name = _find(ds, _LON_NAMES, lon)
    lat_lo, lat_hi = sorted((float(lat_min), float(lat_max)))
    lon_lo, lon_hi = float(lon_min), float(lon_max)

    lat_c, lon_c = ds[lat_name], ds[lon_name]
    if lat_c.ndim == 1 and lon_c.ndim == 1 and lat_name in ds.dims and lon_name in ds.dims:
        lat_v, lon_v = lat_c.values, lon_c.values
        m_lat = _axis_mask(lat_v, lat_lo, lat_hi)
        m_lon = _axis_mask(lon_v, lon_lo, lon_hi, periodic=True)
        m_lat = _nearest_if_inside(lat_v, lat_lo, lat_hi, m_lat)
        m_lon = _nearest_if_inside(lon_v, lon_lo, lon_hi, m_lon, periodic=True)
        if not (m_lat.any() and m_lon.any()):
            logger.warning(
                "Box lat=[%s, %s] lon=[%s, %s] matches no grid cells "
                "(grid lat %.2f..%.2f, lon %.2f..%.2f).",
                lat_lo, lat_hi, lon_lo, lon_hi,
                np.nanmin(lat_v), np.nanmax(lat_v), np.nanmin(lon_v), np.nanmax(lon_v),
            )
        return ds.isel({lat_name: np.flatnonzero(m_lat), lon_name: np.flatnonzero(m_lon)})

    # Curvilinear grid: mask on the 2-D coordinates and drop empty rows/cols.
    mask = (
        _axis_mask(lat_c.values, lat_lo, lat_hi)
        & _axis_mask(lon_c.values, lon_lo, lon_hi, periodic=True)
    )
    return ds.where(xr.DataArray(mask, dims=lat_c.dims), drop=True)


def select_box_dict(ds, box: Mapping[str, float], **kw):
    """:func:`select_box` taking a ``{lat_min, lat_max, lon_min, lon_max}`` dict."""
    return select_box(ds, box["lat_min"], box["lat_max"],
                      box["lon_min"], box["lon_max"], **kw)


def select_window(ds, lon: float, lat: float, buffer_deg: float, **kw):
    """Cells within ``buffer_deg`` of a point (at least the nearest cell)."""
    return select_box(ds, lat - buffer_deg, lat + buffer_deg,
                      lon - buffer_deg, lon + buffer_deg, **kw)
