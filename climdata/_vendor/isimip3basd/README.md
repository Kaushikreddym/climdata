# ISIMIP3BASD (vendored, modified)

This directory contains a **modified** copy of ISIMIP3BASD v2.5.0, the code for
bias adjustment and statistical downscaling used in ISIMIP3. `climdata.sdba`
imports it.

- **Upstream:** ISIMIP3BASD v2.5.0, archived at <https://doi.org/10.5281/zenodo.2549631>
- **Reference:** Lange, S. (2019). Trend-preserving bias adjustment and statistical
  downscaling with ISIMIP3BASD (v1.0). *Geoscientific Model Development*, 12(7),
  3055–3070. <https://doi.org/10.5194/gmd-12-3055-2019>
- **Copyright:** (C) 2019 Potsdam Institute for Climate Impact Research (PIK)
- **Licence:** GNU Affero General Public License v3.0 or later, see
  [LICENSE.txt](LICENSE.txt). The rest of climdata is MIT; because climdata
  imports this code, anyone who redistributes climdata, or runs a modified
  version as a network service, must also meet the AGPL terms for this
  directory.

## Changes made by climdata

| Date | File | Change |
|---|---|---|
| 2026-01-30 | all | Vendored into `climdata/_vendor/isimip3basd`; `__init__.py` added. |
| 2026-05-22 | `bias_adjustment.py` | Call `.compute()` only on lazy (dask) chunks. |
| 2026-06-11 | `bias_adjustment.py`, `statistical_downscaling.py` | Replace `multiprocessing.Pool` with `concurrent.futures.ProcessPoolExecutor`; set shared globals in the parent process; report progress. |

`utility_functions.py`, `LICENSE.txt`, `README.txt` and `CHANGELOG.txt` are unchanged
from upstream. The full history of each file is in this repository's git log.
