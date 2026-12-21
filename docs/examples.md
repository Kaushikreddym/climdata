# Examples

Each notebook starts with one cell of imports and constants, writes downloads to `./data`, and ships without outputs. Cells tagged `requires-credentials` need the key listed below.

| Notebook | Source | Credentials |
|---|---|---|
| [Getting started](examples/wrapper_workflow.ipynb) | HYRAS, CMIP6, MSWX | MSWX key (section 5 only) |
| [CMIP6 bias-adjusted (W5E5)](examples/datasets/cmip_w5e5_example.ipynb) | ISIMIP3b | — |
| [Models vs observations](examples/datasets/models_vs_observations.ipynb) | CMIP6, NEX-GDDP, HYRAS, MSWX | MSWX key (optional) |
| [Heat waves over Germany](examples/indices/heatwave_germany.ipynb) | HYRAS | — |
| [Reprojection](examples/grid/reprojection.ipynb) | HYRAS, MSWX | MSWX key (optional) |
| [FAIR provenance](examples/fair/fair_provenance.ipynb) | HYRAS | — |
| [Bias correction & downscaling](examples/sdba/sdba.ipynb) | MSWX, CMIP6 | MSWX key |
| [Climate assistant (LLM)](examples/llm/orchestrator_demo.ipynb) | POWER, CMIP6 via LLM plan | `SAIA_API_KEY` |

Every notebook was executed in full, credentials included, before release.

Run one locally:

```bash
jupyter nbconvert --to notebook --execute docs/examples/grid/reprojection.ipynb
```
