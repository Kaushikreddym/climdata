# Citing & licence

Cite the archived release: DOI [10.5281/zenodo.19554926](https://doi.org/10.5281/zenodo.19554926). GitHub's "Cite this repository" reads [`CITATION.cff`](https://github.com/Kaushikreddym/climdata/blob/main/CITATION.cff).

```bibtex
@software{muduchuru_climdata,
  title   = {climdata: Automated climate data extraction and processing},
  author  = {Muduchuru, Kaushik},
  year    = {2026},
  version = {1.2.0},
  doi     = {10.5281/zenodo.19554926},
  url     = {https://github.com/Kaushikreddym/climdata}
}
```

Also cite the data you use, and Lange (2019, [doi:10.5194/gmd-12-3055-2019](https://doi.org/10.5194/gmd-12-3055-2019)) for bias correction.

| Component | Licence |
|---|---|
| climdata | MIT |
| `climdata/_vendor/isimip3basd` | AGPL-3.0 |
| `climdata/_vendor/imputegap` | MIT (ImputeGAP 1.1.1) |
| Data | Each provider's own terms ([Datasets](datasets.md)) |

!!! warning "MSWX: CC BY-NC 4.0"
    Non-commercial use only: research, non-profit, personal, and public-sector work. Commercial products and for-profit services are not allowed. By downloading MSWX through climdata you accept these terms.

FAIR crates written by `to_nc` and `to_csv` record the source licence in `meta.json` and `ro-crate-metadata.json`.
