"""End-to-end gap filling with the vendored imputegap.

These run ``Imputer.impute()`` for real. Until 1.1.0 no test did, and every
method failed with ``ModuleNotFoundError: No module named 'imputegap'``.
"""

import ctypes
import importlib.resources
import importlib.util
import platform

import numpy as np
import pandas as pd
import pytest
import xarray as xr

pytest.importorskip("toml", reason="climdata[impute] not installed")
from climdata.impute.impute_xarray import Imputer  # noqa: E402


def _lib_loads(name):
    ext = ".dylib" if platform.system() == "Darwin" else ".so"
    path = importlib.resources.files("climdata._vendor.imputegap").joinpath(
        "algorithms/lib/" + name + ext
    )
    try:
        ctypes.CDLL(str(path))
        return True
    except OSError:
        return False


needs_lib = {
    "SoftImpute": "lib_soft_impute",
    "CDRec": "lib_cdrec",
}


@pytest.fixture(scope="module")
def gappy():
    rng = np.random.default_rng(0)
    time = pd.date_range("2000-01-01", periods=200)
    base = 10 + 3 * np.sin(np.arange(200) / 15)
    truth = (base[:, None, None]
             + np.arange(9).reshape(1, 3, 3) * 0.5
             + rng.normal(scale=0.2, size=(200, 3, 3)))
    values = truth.copy()
    values[40:55, 1, 1] = np.nan
    values[120:126, 0, 2] = np.nan
    ds = xr.Dataset(
        {"tas": (("time", "lat", "lon"), values)},
        coords={"time": time, "lat": [1.0, 2.0, 3.0], "lon": [1.0, 2.0, 3.0]},
    )
    return ds, truth, np.isnan(values)


@pytest.mark.parametrize("method", ["SoftImpute", "CDRec", "XGBOOST"])
def test_impute_fills_gaps_and_keeps_observations(gappy, method):
    if method == "XGBOOST":
        if importlib.util.find_spec("xgboost") is None:
            pytest.skip("xgboost not installed")
        try:
            import xgboost  # noqa: F401
        except Exception as exc:  # e.g. missing libomp on macOS
            pytest.skip(f"xgboost cannot load its native library: {exc}")
    if method in needs_lib and not _lib_loads(needs_lib[method]):
        pytest.skip(f"compiled {method} library not loadable on this platform")

    ds, truth, gap = gappy
    out = Imputer(ds, method=method).impute()["tas"]
    out = out.transpose("time", "lat", "lon").values

    assert not np.isnan(out).any()
    # observed cells are returned unchanged
    np.testing.assert_allclose(out[~gap], truth[~gap], atol=1e-6)
    # the gaps are filled with plausible values (noise sd is 0.2)
    assert np.abs(out[gap] - truth[gap]).mean() < 1.0
