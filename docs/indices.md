# Indices

Set `index=<name>`; climdata calls the xclim function with the inputs and defaults below. Change arguments with `+extinfo.indices.<name>.args.<arg>=<value>`. Percentile indices (`tn10p`, `tg90p`, `r75p`, …) compute their own baseline from the extracted period; use ≥30 years.

```python
from climdata import ClimData

ex = ClimData()
sorted(ex.get_indices(["tasmin", "tasmax"]))
```

| `index=` | xclim function | Inputs | Defaults |
|---|---|---|---|
| `daily_pr_intensity` | `daily_pr_intensity` | pr | thresh=10 mm/day, freq=YS, op=>= |
| `Rx1day` | `max_n_day_precipitation_amount` | pr | window=1, freq=YS |
| `Rx3day` | `max_n_day_precipitation_amount` | pr | window=3, freq=YS |
| `dry_days` | `dry_days` | pr | thresh=0.2 mm/d, freq=YS, op=< |
| `dry_spell_frequency` | `dry_spell_frequency` | pr | thresh=1.0 mm, window=3, freq=YS, resample_before_rl=True, op=sum |
| `dry_spell_max_length` | `dry_spell_max_length` | pr | thresh=1.0 mm, window=3, freq=YS, resample_before_rl=True, op=sum |
| `dry_spell_total_length` | `dry_spell_total_length` | pr | thresh=1.0 mm, window=3, freq=YS, resample_before_rl=True, op=sum |
| `r75p` | `days_over_precip_thresh` | pr, p75 | freq=YS |
| `f75p` | `fraction_over_precip_thresh` | pr, p75 | freq=YS |
| `max_cdd` | `maximum_consecutive_dry_days` | pr | freq=YS, thresh=1 mm/day |
| `max_cwd` | `maximum_consecutive_wet_days` | pr | freq=YS, thresh=1 mm/day |
| `prcptot` | `prcptot` | pr | freq=YS, thresh=0 mm/day |
| `precip_seasonality` | `precip_seasonality` | pr | freq=YS |
| `SPI1` | `standardized_precipitation_index` | pr | freq=MS, window=1, dist=gamma |
| `SPI3` | `standardized_precipitation_index` | pr | freq=MS, window=3, dist=gamma |
| `SPI6` | `standardized_precipitation_index` | pr | freq=MS, window=6, dist=gamma |
| `wet_spell_frequency` | `wet_spell_frequency` | pr | freq=YS, window=3, thresh=10.0 mm, op=sum |
| `wet_spell_max_length` | `wet_spell_max_length` | pr | freq=YS, window=3, thresh=10.0 mm, op=sum |
| `wet_spell_total_length` | `wet_spell_total_length` | pr | freq=YS, window=3, thresh=10.0 mm, op=sum |
| `wetdays` | `wetdays` | pr | freq=YS, thresh=3.0 mm/day, op=>= |
| `wetdays_prop` | `wetdays_prop` | pr | freq=YS, thresh=3.0 mm/day, op=>= |
| `heat_wave_index` | `heat_wave_index` | tasmax | freq=YS, thresh=25 degC, window=5 |
| `heat_wave_frequency` | `heat_wave_frequency` | tasmin, tasmax | freq=YS, window=3 |
| `heat_wave_max_length` | `heat_wave_max_length` | tasmin, tasmax | freq=YS, window=3 |
| `heat_wave_total_length` | `heat_wave_total_length` | tasmin, tasmax | freq=YS, window=3 |
| `heating_degree_days` | `heating_degree_days` | tas | freq=YS, thresh=17 degC |
| `hot_spell_frequency` | `hot_spell_frequency` | tasmax | freq=YS, window=3 |
| `hot_spell_max_length` | `hot_spell_max_length` | tasmax | freq=YS, window=3 |
| `hot_spell_total_length` | `hot_spell_total_length` | tasmax | freq=YS, window=3 |
| `hot_spell_max_magnitude` | `hot_spell_max_magnitude` | tasmax | freq=YS, window=3 |
| `huglin_index` | `huglin_index` | tas, tasmax | freq=YS |
| `ice_days` | `ice_days` | tasmax | freq=YS, thresh=0 degC |
| `isothermality` | `isothermality` | tasmin, tasmax | freq=YS |
| `keetch_byram_drought_index` | `keetch_byram_drought_index` | pr, tasmax, pr_annual | freq=YS |
| `maximum_consecutive_frost_days` | `maximum_consecutive_frost_days` | tasmin | freq=YS, thresh=0 degC |
| `maximum_consecutive_frost_free_days` | `maximum_consecutive_frost_free_days` | tasmin | freq=YS, thresh=0 degC |
| `maximum_consecutive_tx_days` | `maximum_consecutive_tx_days` | tasmax | freq=YS, thresh=25 degC |
| `temperature_seasonality` | `temperature_seasonality` | tas | freq=YS |
| `tg10p` | `tg10p` | tas, tas_per | freq=YS |
| `tg90p` | `tg90p` | tas, tas_per | freq=YS |
| `tg_days_above_10degC` | `tg_days_above` | tas | freq=YS, thresh=10 degC, op=>= |
| `tg_days_below_10degC` | `tg_days_below` | tas | freq=YS, thresh=10 degC, op=<= |
| `warmest_quarter` | `tg_mean_warmcold_quarter` | tas | op=warmest, freq=YS |
| `coldest_quarter` | `tg_mean_warmcold_quarter` | tas | op=coldest, freq=YS |
| `tn10p` | `tn10p` | tasmin, tasmin_per | freq=YS |

Add an index by adding an entry to `conf/mappings/indices.yaml` with `function`, `variables` and `args`.
