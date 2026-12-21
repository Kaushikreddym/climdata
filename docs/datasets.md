# Datasets

Set the source with `dataset=<key>`; every source returns CF names and units.

| Source | `dataset=` | Variables | Spatial / temporal | Coverage | Licence | Credential |
|---|---|---|---|---|---|---|
| MSWX (GloH2O) | `mswx` | tas, tasmin, tasmax, pr, rsds, hurs, sfcWind | 0.1° / daily | Global, 1979–present | CC BY-NC 4.0 | Google service account |
| CMIP6 (Pangeo cloud) | `cmip` | tas, tasmin, tasmax, pr, rsds, sfcWind | ~1° (model) / daily | Global, 1850–2100 | CC BY 4.0 | — |
| CMIP6 bias-adjusted to W5E5 (ISIMIP3b) | `cmip_w5e5` | tas, tasmin, tasmax, pr, rsds, rlds, hurs, sfcWind, ps, psl | 0.5° / daily | Global, 1850–2100 | CC BY 4.0 | — |
| NEX-GDDP-CMIP6 | `nexgddp` | tas, tasmin, tasmax, pr, rsds, rlds, hurs, huss, sfcWind | 0.25° / daily | Global, 1950–2100 | CC BY 4.0 / CC0 (per model) | — |
| W5E5 | `w5e5` | tas, tasmin, tasmax, pr, rsds, rlds, hurs, huss, sfcWind, ps | 0.5° / daily | Global, 1979–2019 | CC BY 4.0 | — |
| NASA POWER | `power` | tas, tasmin, tasmax, pr, rsds, sfcWind | 0.5° × 0.625°, point or box / daily | Global, 1981–present | NASA open data | — |
| DWD stations | `dwd` | tas, tasmin, tasmax, pr, rsds, hurs, sfcWind | nearest station / daily, hourly | Germany | CC BY 4.0 | — |
| HYRAS (DWD) | `hyras` | tas, tasmin, tasmax, pr, rsds, hurs, et0, evpot, soilMoist, soilTemp | 1 km / daily | Germany, 1951–present | CC BY 4.0 | — |
| HOSTRADA (DWD) | `hostrada` | rsds, wspd | 1 km / hourly | Germany, 1995–present | CC BY 4.0 | — |
| ISIMIP agricultural outputs | `agri_isimip` | yield, biom, lai, aet, evap, plantyear | 0.5° / per season | Global, 1986–2100 | CC BY 4.0 | — |
| ERA5 | `climdata.ERA5` (not `dataset=`) | any CDS single- or pressure-level variable | 0.25° / hourly | Global, 1940–present | CC BY 4.0 | `~/.cdsapirc` |

ERA5 is a mirroring tool: `ERA5Mirror` downloads whole global months to Zarr and is used directly, not through `ClimData`.

!!! warning "MSWX is non-commercial"
    CC BY-NC 4.0 allows research and non-profit use only. Check each provider's terms before redistributing data.

## Find data in code

No downloads:

```python
import climdata

climdata.list_available_data()
climdata.explore("NEXGDDP")
climdata.find(variable="pr", frequency="daily")
climdata.inspect("HYRAS", variable="pr")
```
