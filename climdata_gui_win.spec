# -*- mode: python ; coding: utf-8 -*-
# PyInstaller spec for climdata_gui — Windows x86_64 one-folder distribution
#
# Run from the workspace root (Windows, inside the conda env):
#   pyinstaller climdata_gui_win.spec --noconfirm
# or via the wrapper:
#   bash climdata_gui/build/build_windows.sh
#
# Output: dist/climdata_gui/climdata_gui.exe
#
# Mirrors climdata_gui.spec (macOS) but drops the .app BUNDLE, the arm64
# target_arch, and adds Windows-only DLL/plugin handling.

import os
import sys

# ── Bundle THIS checkout of climdata, not whatever the env has installed ──
# The build env may carry an (editable) install of an older climdata checkout;
# PyInstaller would then freeze that copy, silently dropping newer modules
# such as climdata.LLM and the provenance/RO-Crate writer. Putting the repo
# root first on sys.path makes both the collect_* helpers below (which import
# in this interpreter) and Analysis (via pathex) resolve the local package.
_REPO_ROOT = os.path.abspath(SPECPATH)
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)
for _mod in [m for m in sys.modules if m == 'climdata' or m.startswith('climdata.')]:
    del sys.modules[_mod]

from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules, copy_metadata

block_cipher = None

# ── Skip test/testing submodules when walking a package's tree ────────────
# The scientific stack ships its test suites inside the installed package
# (xarray.tests, pandas.tests, scipy...tests, pint.testsuite, ...). None of
# that code ever runs in the frozen app, but collect_all()/collect_submodules()
# walk it unconditionally and hand PyInstaller thousands of extra modules to
# statically analyze — a large chunk of both build time and bundle size.
def _skip_tests(name: str) -> bool:
    parts = name.lower().split('.')
    return not any(
        p in ('tests', 'testing', 'testsuite', 'conftest') or p.startswith('test_')
        for p in parts
    )

# ── Collect packages that ship non-Python data files ──────────────────────
# collect_all() returns (datas, binaries, hiddenimports) for each package.
hydra_datas,     hydra_bins,     hydra_hidden     = collect_all('hydra', filter_submodules=_skip_tests)
omegaconf_datas, omegaconf_bins, omegaconf_hidden = collect_all('omegaconf', filter_submodules=_skip_tests)
mpl_datas,       mpl_bins,       mpl_hidden       = collect_all('matplotlib', filter_submodules=_skip_tests)
cartopy_datas,   cartopy_bins,   cartopy_hidden    = collect_all('cartopy', filter_submodules=_skip_tests)
pyproj_datas,    pyproj_bins,    pyproj_hidden     = collect_all('pyproj', filter_submodules=_skip_tests)
xclim_datas,     xclim_bins,     xclim_hidden      = collect_all('xclim', filter_submodules=_skip_tests)
climdata_datas,  climdata_bins,  climdata_hidden   = collect_all('climdata', filter_submodules=_skip_tests)

# ── Dataset-specific packages (namespace / plugin / data-file heavy) ───────
# google-api-python-client + google-auth are namespace packages; PyInstaller's
# static tracer cannot follow them without explicit collect_all.
google_datas,       google_bins,       google_hidden       = collect_all('googleapiclient', filter_submodules=_skip_tests)
# google.auth / google.oauth2 live in the same namespace; collect via submodules
googleauth_datas,   googleauth_bins,   googleauth_hidden   = [], [], collect_submodules('google.auth', filter=_skip_tests)
googleoauth_datas,  googleoauth_bins,  googleoauth_hidden  = [], [], collect_submodules('google.oauth2', filter=_skip_tests)

intake_datas,       intake_bins,       intake_hidden       = collect_all('intake', filter_submodules=_skip_tests)
intakeesm_datas,    intakeesm_bins,    intakeesm_hidden    = collect_all('intake_esm', filter_submodules=_skip_tests)
wetterdienst_datas, wetterdienst_bins, wetterdienst_hidden = collect_all('wetterdienst', filter_submodules=_skip_tests)
cdsapi_datas,       cdsapi_bins,       cdsapi_hidden       = collect_all('cdsapi', filter_submodules=_skip_tests)
rasterio_datas,     rasterio_bins,     rasterio_hidden     = collect_all('rasterio', filter_submodules=_skip_tests)
cfxarray_datas,     cfxarray_bins,     cfxarray_hidden     = collect_all('cf_xarray', filter_submodules=_skip_tests)
yamale_datas,       yamale_bins,       yamale_hidden       = collect_all('yamale', filter_submodules=_skip_tests)

# ── Package metadata (dist-info) read at runtime ───────────────────────────
# PyInstaller bundles a package's code but not its dist-info. Code that asks
# importlib.metadata about a package then believes it is not installed:
# dask's optional-dependency check raises "Missing optional dependency
# 'pandas'" inside xsdba's map_blocks, and provenance's software_environment
# silently drops the versions it records. Missing packages are skipped.
metadata_datas = []
for _dist in (
    # dask.import_optional_dependency
    'pandas', 'numpy', 'xarray', 'pyarrow', 'bottleneck', 'bokeh',
    # provenance._TRACKED_PACKAGES
    'xclim', 'dask', 'netCDF4', 'h5netcdf', 'rioxarray', 'rasterio', 'pyproj',
    'hydra-core',
    # version-checked elsewhere in the stack (xsdba, xarray backends, numba)
    'distributed', 'scipy', 'xsdba', 'cftime', 'numba', 'numbagg', 'flox',
    'fsspec', 'zarr', 'pint', 'scitools-iris', 'polars', 'intake-esm',
    'wetterdienst', 'openai',
):
    try:
        metadata_datas += copy_metadata(_dist)
    except Exception:
        pass

# ── Windows-only: pull in the GDAL/PROJ data trees that conda ships in the
# environment root (Library/share) rather than inside the wheel. rasterio and
# pyproj resolve these at runtime via GDAL_DATA / PROJ_DATA; without them the
# frozen app fails on the first CRS lookup.
conda_datas = []
_env_root = os.environ.get('CONDA_PREFIX', '')
if _env_root:
    for _sub, _dest in (
        (os.path.join('Library', 'share', 'gdal'), 'Library/share/gdal'),
        (os.path.join('Library', 'share', 'proj'), 'Library/share/proj'),
    ):
        _src = os.path.join(_env_root, _sub)
        if os.path.isdir(_src):
            conda_datas.append((_src, _dest))

# Ship an icon only if one has been added to the repo.
_icon = os.path.join('climdata_gui', 'resources', 'icons', 'climdata.ico')
icon_path = _icon if os.path.isfile(_icon) else None

# CA bundle for utils/certs.py, shipped as certifi/cacert.pem. conda-forge's
# certifi no longer carries its own cacert.pem: where() points at the
# ca-certificates file (Library/ssl/cacert.pem on Windows, ssl/cacert.pem
# elsewhere), which collect_data_files('certifi') does not pick up. Bundle
# whichever file where() names, so either certifi flavour works.
import certifi as _certifi
_ca_file = _certifi.where()
if not os.path.isfile(_ca_file):
    raise SystemExit(f"certifi.where() names {_ca_file}, which does not exist; "
                     "HTTPS in the frozen app would fail. Install ca-certificates.")
ca_datas = [(_ca_file, 'certifi')]

a = Analysis(
    # Entry point — climdata_gui/main.py
    ['climdata_gui/main.py'],

    # Add climdata_gui/ to sys.path so top-level imports like
    # "from app import create_app" and "from gui.main_window import …" work.
    # Mirrors what _ensure_on_path() does at runtime.
    # The repo root comes first so `import climdata` resolves to this checkout.
    pathex=[_REPO_ROOT, 'climdata_gui'],

    binaries=(
        hydra_bins + omegaconf_bins + mpl_bins +
        cartopy_bins + pyproj_bins + xclim_bins + climdata_bins +
        google_bins + googleauth_bins + googleoauth_bins +
        intake_bins + intakeesm_bins +
        wetterdienst_bins + cdsapi_bins +
        rasterio_bins + cfxarray_bins +
        yamale_bins
    ),

    datas=[
        # GUI resources (Leaflet HTML/JS/CSS, marker PNGs)
        # Destination matches paths.resource_path("resources/html/…") in _MEIPASS
        ('climdata_gui/resources',   'resources'),

        # Hydra config (dataset list, variable mappings, regions)
        ('climdata_gui/conf',        'conf'),

        # QSS theme loaded by app.py via resource_path("gui/styles/theme.qss")
        ('climdata_gui/gui/styles',  'gui/styles'),
    ] + collect_data_files('certifi') + ca_datas   # CA bundle — see utils/certs.py
      + hydra_datas + omegaconf_datas + mpl_datas
      + cartopy_datas + pyproj_datas + xclim_datas + climdata_datas
      + google_datas + googleauth_datas + googleoauth_datas
      + intake_datas + intakeesm_datas
      + wetterdienst_datas + cdsapi_datas
      + rasterio_datas + cfxarray_datas
      + yamale_datas
      + metadata_datas
      + conda_datas,

    hiddenimports=[
        # ── PySide6 / QtWebEngine ──────────────────────────────────────────
        # These are loaded dynamically by map_widget.py; not detected by
        # PyInstaller's static import scanner.
        'PySide6.QtWebEngineWidgets',
        'PySide6.QtWebEngineCore',
        'PySide6.QtWebEngineQuick',
        'PySide6.QtWebChannel',
        'PySide6.QtNetwork',
        'PySide6.QtPositioning',
        'PySide6.QtPrintSupport',

        # ── GUI top-level modules (resolved via pathex=['climdata_gui']) ───
        'app',
        'gui',
        'gui.main_window',
        'gui.map_widget',
        'gui.controls',
        'gui.controls.dataset_selector',
        'gui.controls.date_range_picker',
        'gui.controls.yaml_editor',
        'backend',
        'backend.config_builder',
        'backend.runner',
        'backend.worker',
        'models',
        'models.app_state',
        'utils',
        'utils.paths',
        'utils.secrets',
        'utils.selftest',

        # ── Windows-only stdlib bits pulled in dynamically ────────────────
        # multiprocessing uses the spawn start method on Windows; dask and
        # the worker thread rely on it being importable in the frozen app.
        'multiprocessing.popen_spawn_win32',
        'multiprocessing.spawn',
        'encodings.idna',
        'win32timezone',

        # ── Scientific stack — lazy/plugin-loaded submodules ──────────────
        *collect_submodules('geopandas', filter=_skip_tests),
        *collect_submodules('rioxarray', filter=_skip_tests),
        *collect_submodules('xarray', filter=_skip_tests),
        *collect_submodules('dask', filter=_skip_tests),
        *collect_submodules('dask.dataframe', filter=_skip_tests),
        *collect_submodules('fiona', filter=_skip_tests),
        *collect_submodules('shapely', filter=_skip_tests),
        *collect_submodules('pandas', filter=_skip_tests),
        *collect_submodules('numpy', filter=_skip_tests),
        *collect_submodules('scipy', filter=_skip_tests),
        *collect_submodules('zarr', filter=_skip_tests),
        *collect_submodules('wetterdienst', filter=_skip_tests),
        *collect_submodules('pint', filter=_skip_tests),
        *collect_submodules('cdsapi', filter=_skip_tests),
        *collect_submodules('aiohttp', filter=_skip_tests),
        *collect_submodules('rasterio', filter=_skip_tests),
        *collect_submodules('cf_xarray', filter=_skip_tests),
        *collect_submodules('intake', filter=_skip_tests),
        *collect_submodules('intake_esm', filter=_skip_tests),
        *collect_submodules('seaborn', filter=_skip_tests),
        *collect_submodules('sklearn', filter=_skip_tests),
        *collect_submodules('statsmodels', filter=_skip_tests),
        *collect_submodules('xsdba', filter=_skip_tests),          # BASD tab: QDM / DQM / QM
        'certifi',                             # TLS trust store (utils/certs.py)
        *collect_submodules('pyarrow', filter=_skip_tests),

        # ── Assistant tab (climdata.LLM) ──────────────────────────────────
        # The SAIA client is built lazily inside build_client(), so the static
        # tracer never sees `from openai import OpenAI`.
        *collect_submodules('climdata.LLM', filter=_skip_tests),
        *collect_submodules('openai', filter=_skip_tests),
        'backend.assistant',

    ] + hydra_hidden + omegaconf_hidden + mpl_hidden
      + cartopy_hidden + pyproj_hidden + xclim_hidden + climdata_hidden
      + google_hidden + googleauth_hidden + googleoauth_hidden
      + intake_hidden + intakeesm_hidden
      + wetterdienst_hidden + cdsapi_hidden
      + rasterio_hidden + cfxarray_hidden
      + yamale_hidden,

    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],

    # Strip unused GUI toolkits to reduce bundle size
    #
    # The deep-learning imputation methods below (transformers/timm/cv2/
    # tensorflow/lightning/datasets and friends) are pulled in transitively
    # by vendored climdata/_vendor/imputegap algorithm wrappers — NuwaTS,
    # GPT4TS, GAIN, GRIN, MRNN. climdata_gui only exposes BRITS, XGBOOST,
    # CDRec and SoftImpute (see climdata_gui/conf/mappings/imputation.yaml),
    # so those algorithms — and their heavy dependencies — are unreachable
    # from the GUI and safe to drop. torch itself stays: BRITS needs it.
    excludes=[
        'tkinter', 'PyQt5', 'PyQt6', 'wx', '_tkinter',
        'transformers', 'tokenizers', 'huggingface_hub', 'safetensors',
        'sentencepiece', 'accelerate',
        'timm', 'torchvision', 'torchaudio',
        'cv2', 'tensorflow', 'tensorboard',
        'lightning', 'pytorch_lightning',
        'datasets',
    ],

    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='climdata_gui',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,          # `strip` needs binutils; not available on Windows
    upx=False,            # UPX corrupts Qt6 DLLs
    console=False,        # Suppress console window (windowed app)
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,     # Follows the interpreter (x86_64)
    codesign_identity=None,
    entitlements_file=None,
    icon=icon_path,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=False,
    upx_exclude=[],
    name='climdata_gui',
)
