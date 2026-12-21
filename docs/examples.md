# Examples

Each notebook starts with one cell of imports and constants, writes downloads to `./data`, and ships without outputs. Cells tagged `requires-credentials` need the key listed below.

| Notebook | Source | Credentials | CI |
|---|---|---|---|
| [Getting started](examples/wrapper_workflow.ipynb) | HYRAS, CMIP6, MSWX | MSWX key (section 5 only) | lint + tags |
| [CMIP6 bias-adjusted (W5E5)](examples/datasets/cmip_w5e5_example.ipynb) | ISIMIP3b | — | lint |
| [Models vs observations](examples/datasets/models_vs_observations.ipynb) | CMIP6, NEX-GDDP, HYRAS, MSWX | MSWX key (optional) | lint + tags |
| [Heat waves over Germany](examples/indices/heatwave_germany.ipynb) | HYRAS | — | lint |
| [Reprojection](examples/grid/reprojection.ipynb) | HYRAS, MSWX | MSWX key (optional) | executed |
| [FAIR provenance](examples/fair/fair_provenance.ipynb) | HYRAS | — | executed |
| [Bias correction & downscaling](examples/sdba/sdba.ipynb) | MSWX, CMIP6 | MSWX key | lint + tags |
| [Climate assistant (LLM)](examples/llm/orchestrator_demo.ipynb) | POWER, CMIP6 via LLM plan | `SAIA_API_KEY` | lint + tags |

**CI:** *executed* means run with `pytest --nbval-lax` on every pull request. *lint* means `ruff` and nbformat checks only: the notebook downloads several GB or calls a paid API. *tags* means the credentialed cells are verified to carry `requires-credentials`. Every notebook was executed in full, credentials included, before release.

Run one locally:

```bash
jupyter nbconvert --to notebook --execute docs/examples/grid/reprojection.ipynb
```
