# Model data

Inputs the fast model (`R-fast/`) reads, kept in the repository so a checkout can run it without
the shared drive.

```
data/
  model_inputs/
    state_inputs.rds    every state's model inputs, packed (5.0 MB; the .RData files are 931 MB)
    manifest.json       the source files (md5), step, sizes and round-trip accuracy
  taxes/
    cigarette_prices_by_state_2025.csv   price per pack and initial price by state (run_tax_grid.R,
                                         run_tax_figures.R)
```

## Model inputs

`state_inputs.rds` holds, for each of the 51 states (50 + DC) and both sexes, what the cohort model
reads from the `.RData` inputs in `01_input_data/data/state_inputs/` (`mort_rates/p.mort_XX`, `smk_XX`,
`pop_XX`, `le_XX`):

| Input | Source objects |
|---|---|
| Never / current smoker mortality probability, by age and birth cohort | `m_p_?.mortNS_AC`, `mortCS_AC` and their `_AP` (age × year) versions |
| Former smoker mortality by years since quit (1–40) | `a_p_?.mortYSQ_AC`, `a_p_?.mortYSQ_AP` |
| Initiation and cessation probabilities | `m_?.initAC`, `m_?.cessAC` |
| Never-smoker life expectancy | `m_?.NS.LE` |
| Census population | `df_?.census_data` |

Left out because the model never reads them: the other columns of the `_AC` arrays, the former smoker
(`*FS*`) mortality matrices, the never / current / former prevalence matrices in `smk_XX`, and
`mort_rates/mort_XX`. The `_AP` arrays repeat the `_AC` values (year = cohort + age), so only the
cohorts born before 1908 are taken from them.

Values are stored to a relative precision of 1e-4 (each within 0.005% of the original; exact zeros
kept), delta-coded along age and birth cohort and xz-compressed, with the former smoker inputs of all
states in one stream (many states share exact values); `R-fast/lib/model_inputs.R` describes the format and
reads it. On the 2025 inputs, the tax grid run on this file against the `.RData` files:

| | State files | US files |
|---|---|---|
| Values compared | 563 M | 11 M |
| Same to 4 significant figures | 99.67% | 99.85% |
| Within 0.1% | 100% | over 99.999% |
| Largest difference | 0.015% | 0.16% (a prevalence difference of 2e-5, off by 4e-8) |

Values below 0.1% of their column's largest in each file are not counted. The model reads the
`.RData` files instead when `inputs.model_inputs` is a folder holding `state_inputs/`.

### Rebuilding

When the `.RData` inputs change, set `inputs.data_dir` in `R-fast/config.yml` (the folder holding
`state_inputs/`) and run, from the repository root:

```bash
Rscript R-fast/tools/pack_model_inputs.R     # -> data/model_inputs/ (~40 s)
```

It checks each state as it packs (the `_AP` inputs equal the sheared `_AC` ones, former smoker
mortality lies between never and current, and every decoded value is within the step) and records
the source files' md5 in `manifest.json`. `--step=1e-5` stores the values more precisely (larger file).
