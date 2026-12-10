"""Headless self-test of the packaged app: ``climdata_gui.exe --self-test REPORT``.

Some failures exist only in the frozen build: a module PyInstaller did not
bundle, package metadata (dist-info) it left out, worker processes that start
a second dashboard instead of their task. Running the BASD backend inside the
exe, offline on synthetic data, is the only way to see them before a user does.

Writes one line per check to REPORT and exits 0 when everything passed.
"""

from __future__ import annotations

import os
import sys
import tempfile
import time
import traceback
from typing import Callable, List, Tuple


def _synthetic(variable: str, start, end, offset: float, calendar: str = "standard"):
    import numpy as np
    import pandas as pd
    import xarray as xr

    rng = np.random.default_rng(abs(hash((variable, str(start), offset))) % 2**32)
    if calendar == "standard":
        t = pd.date_range(str(start), str(end), freq="D")
    else:
        e = str(end)
        if calendar == "360_day" and e.endswith("-31"):
            e = e[:-2] + "30"
        t = xr.date_range(f"{start} 12:00", f"{e} 12:00", freq="D",
                          calendar=calendar, use_cftime=True)
    doy = np.asarray(t.dayofyear)
    n = len(t)
    if variable == "pr":
        v = np.where(rng.random(n) < 0.45, rng.gamma(0.8, 4 + offset, n), 0.0)
        units = "mm d-1"
    else:
        v = 13 + offset + 9 * np.sin(2 * np.pi * (doy - 110) / 365) + rng.normal(0, 2.5, n)
        units = "degC"
    return xr.Dataset({variable: (("time",), v, {"units": units})},
                      coords={"time": t, "lat": 51.5, "lon": 9.9})


def _basd_case(method: str, variable: str, calendar: str) -> str:
    from datetime import date

    from backend import basd

    def fake_extract(dataset, var, start, end, lat, lon, box, data_dir, exp, src, log):
        if dataset == "obs":
            return _synthetic(var, start, end, 0.0)
        return _synthetic(var, start, end, 2.0 if exp == "historical" else 4.0, calendar)

    real_extract, real_esm = basd._extract, basd.ESM_DATASETS
    basd._extract, basd.ESM_DATASETS = fake_extract, tuple(real_esm) + ("model",)
    try:
        out = tempfile.mkdtemp(prefix="climdata_selftest_")
        r = basd.run_basd(
            ref_dataset="obs", ref_start=date(2008, 1, 1), ref_end=date(2014, 12, 31),
            target_dataset="model", target_start=date(2015, 1, 1),
            target_end=date(2017, 12, 31), method=method, variable=variable,
            lat=51.5, lon=9.9, box=None, out_dir=out, experiment_id="ssp370",
            source_id="SELFTEST", log=lambda m: None,
        )
    finally:
        basd._extract, basd.ESM_DATASETS = real_extract, real_esm
    import numpy as np
    da = r.dataset[variable] if hasattr(r.dataset, "data_vars") else r.dataset
    finite = float(np.isfinite(np.asarray(da.values, dtype=float)).mean())
    if finite < 0.99:
        raise AssertionError(f"only {finite:.0%} of the corrected values are finite")
    if r.filename and not os.path.exists(r.filename):
        raise AssertionError("output file was not written")
    after = (r.metrics or {}).get("after", {}).get("model_bias")
    return f"n={da.sizes.get('time')} finite={finite:.0%}" + (
        f" bias_after={after:+.3f}" if after is not None else "")


def _metadata() -> str:
    from importlib import metadata

    need = ["pandas", "numpy", "xarray", "dask", "xsdba", "scipy", "cftime"]
    missing = []
    for pkg in need:
        try:
            metadata.distribution(pkg)
        except metadata.PackageNotFoundError:
            missing.append(pkg)
    if missing:
        raise AssertionError(f"no dist-info for {', '.join(missing)}")
    from climdata.utils.provenance import software_environment
    pk = software_environment()["packages"]
    return f"all present; provenance records {len(pk)} package versions"


def _imports() -> str:
    import importlib

    mods = ["climdata", "climdata.sdba", "climdata.LLM.orchestrator", "xsdba",
            "iris", "wetterdienst", "intake_esm", "openai", "backend.assistant",
            "backend.comparison", "backend.basd"]
    for m in mods:
        importlib.import_module(m)
    return f"{len(mods)} modules"


def run(report_path: str) -> int:
    checks: List[Tuple[str, Callable[[], str]]] = [
        ("imports", _imports),
        ("package metadata", _metadata),
    ]
    for method in ("qdm", "dqm", "qm", "bcsd"):
        checks.append((f"BASD {method} tasmax standard",
                       lambda m=method: _basd_case(m, "tasmax", "standard")))
    checks += [
        ("BASD qdm tasmax noleap", lambda: _basd_case("qdm", "tasmax", "noleap")),
        ("BASD qdm tasmax 360_day", lambda: _basd_case("qdm", "tasmax", "360_day")),
        ("BASD bcsd tasmax 360_day", lambda: _basd_case("bcsd", "tasmax", "360_day")),
        ("BASD qdm pr noleap", lambda: _basd_case("qdm", "pr", "noleap")),
        ("BASD bcsd pr noleap", lambda: _basd_case("bcsd", "pr", "noleap")),
    ]
    failed = 0
    lines = [f"climdata_gui self-test  frozen={getattr(sys, 'frozen', False)}  "
             f"python={sys.version.split()[0]}"]
    for name, fn in checks:
        t0 = time.time()
        try:
            detail = fn()
            lines.append(f"PASS  {name:28s} {detail}  ({time.time() - t0:.0f}s)")
        except Exception as exc:  # noqa: BLE001 — every failure is reported
            failed += 1
            tb = traceback.format_exc().strip().splitlines()
            lines.append(f"FAIL  {name:28s} {type(exc).__name__}: {exc}")
            lines += ["      " + ln for ln in tb[-12:]]
        with open(report_path, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    lines.append(f"{len(checks) - failed}/{len(checks)} passed")
    with open(report_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return 1 if failed else 0
