# Fast cigarette-tax runs

A fast reimplementation of the cigarette-tax analysis in `R/`. It produces the same outputs from the same inputs:

- **`run_tax_grid.R`** writes the TCP tool files for the price-per-pack × added-tax grid for every state and the US. On a 12-core M3 Pro with 8 workers, writing the packed TCP tool data takes about 4 s: 0.4 s to start, about 2.6 s for the model (at 6 tax levels per state, see below), each state's packing fit and its display fixes, and 1.0 s for the US's fixes and writing the files (the exact CSVs: about 14 s). Every number the website shows is then the CSVs' (below). The script restarts itself once with a larger R vector heap (`R_VSIZE=1G`; R reads it only at startup; the restart costs ~0.1 s), so the workers collect garbage less often (~0.5 s faster); set `R_VSIZE` yourself to choose another size. The first run on a machine takes longer, as it also compiles the C++ kernels (`lib/cohort_kernel.cpp`, `lib/pack_kernel.cpp`; a few seconds), byte-compiles the `lib/` files (1 s; `source_compiled()` in `lib/packages.R`, so the forked workers don't each compile them again), unpacks the model inputs' YSQ arrays (~230 MB) and builds the US population weights from their CSV (3 s); all are kept in the user cache for later runs. Writing the 98,280 per-tag CSVs as well runs all 843 scenarios × 7 policy years and takes longer. The original pipeline needed `R/03_main_analysis.R`, then `processing.ipynb`, then `update_us_results.py`, an estimated 19 hours on the same machine.
- **`run_tax_figures.R`** runs the no-policy baseline and the +$1 to +$5 tax runs, then draws the tax figures from `R/04_visualization_policy_specific.R` for the US and every state, as SVGs with an `index.html` page showing them all. Each state's prevalence figures also show the US in grey. This takes about 20 s.
  - The US is all states together, each with its own tax increase. Deaths and life-years are summed over states, and prevalence is weighted by each state's census population.

Only the tax policy is covered. Smoke-free air laws, tobacco control spending, warnings and the other scripts in `R/` are unchanged and still run as before.

## Setup

1. Copy `config.example.yml` to `config.yml` and set the output paths. `config.yml` is git-ignored because its paths are specific to your machine.
   - The model's inputs are in this repo (`data/`, see `data/README.md`): every state's mortality, smoking, population and life-expectancy inputs packed into one 5 MB file, and the cigarette prices. The original `.RData` inputs (931 MB, `inputs.data_dir`) are only needed to rebuild that file (`tools/pack_model_inputs.R`) or to run `tools/check_equivalence.R`.
   - Relative paths in the file are resolved from the file's own folder.
   - Any setting can be overridden for a single run with a flag, writing `_` as `-`, for example `--final-dir=/tmp/out --states=AK,CA --cache=off`.
   - `--config=<file>` uses a different config file.
2. R packages install themselves: each script installs any it needs from CRAN the first time it runs (`lib/packages.R`). The grid uses `Rcpp`, `readr`, `vroom`, `usmap`, `yaml`, `jsonlite` and `matrixStats`; the figures also use `dplyr`, `ggplot2` and `scales`.
   - The compiled kernel needs a C++ compiler (Xcode Command Line Tools on macOS).
   - Without a compiler, the scripts fall back to pure R. The results are the same; only the speed changes.

## Run

Run from the repository root:

```bash
Rscript R-fast/run_tax_grid.R      # TCP tool files -> grid.final_dir and/or grid.coef_dir
Rscript R-fast/run_tax_figures.R   # .rds lists, SVG figures and index.html -> figures.out_dir
```

`grid.final_dir` gets the per-tag CSVs the TCP tool has used so far (98,280 files, 5.7 GB). `grid.coef_dir`
gets the same results packed for the TCP tool: one file per policy year holding every state and tag,
plus one with the baselines and the US population weights, 9 files in all. The tool decodes them in
the browser and builds the US from the states (tcp-tool `docs/data/policy-coefficients.md`);
`lib/coefficients.R` describes the format. `grid.coef_target` sets how exactly:

- `compact` (default, about 3.3 MB): every number the website shows (hovers, end labels, heroes:
  deaths avoided and life-years for males, females and both; prevalence and reduction) has the same
  text as with the CSVs, the US included: 0 of 333 million displayed values differ (tcp-tool
  `cypress/scripts/check-packed-display.mjs`), and every chart line is within 0.04% of its chart's
  height. This takes display fixes (`grid.coef_fix`, on by default; below). Without them
  (`--coef-fix=false`, about 3.2 MB, ~2.4 s): 99.96% of values match the CSVs to 4 significant
  figures, every displayed number is within one displayed digit, and about 0.1% show another last
  digit.
- `display` (about 2.2 MB, about 2.5 s slower): what the website shows. Every displayed number is
  within one displayed digit and every chart line within 0.25% of the chart's height (tcp-tool
  `cypress/scripts/check-packed-display.mjs`).

Either directory can be set alone; `--final-dir=` on the command line skips the CSVs:

```bash
Rscript R-fast/run_tax_grid.R --final-dir= --coef-dir=../tcp-tool/public/data/taxes/2.0.5-packed   # ~4 s (--coef-fix=false: ~2.4 s)
```

Without CSVs, the model only runs at no tax and 6 tax increases per state (4 without display fixes,
3 for `display`; 306, 255 or 204 runs instead of 843). The tax enters the model only through the price change
`tax / (price + tax/2)`, and every output is a smooth function of it, so each scenario is
interpolated from those runs as a polynomial in it. Every value of every table, state and policy
year is within 2e-7% of the model's own with 6 levels, 0.0006% with 4 and 0.026% with 3; with 6 not
one of the 60 million displayed state values shows another digit than the exact runs' (222 with 4).
`experiments/interp_lab.R` (`--nodes=3` for 3) checks the values (rerun it after changing the model
or its inputs). `--interp=off`
runs every scenario. The CSVs always come from exact runs.

With interpolation and `compact`, the packing fit also works from the tax-level runs alone
(6 with display fixes, 4 without; `grid.coef_basis: nodes`, the default): each table's rows × 6 (or 4) values are fitted, and the
scenarios' basis is the interpolation weights times the runs' basis. Every scenario is a fixed
combination of the runs, so this fits the same information at a fraction of the work, and the
file format is unchanged.

Display fixes (`grid.coef_fix`, compact only). A fit is a small fraction of a displayed digit off,
but a value near a rounding boundary can still show another last digit (5.26k against 5.27k). For
every scenario the packer decodes each value as the browser will (`pack_decode_full()`,
`pack_area_columns()`: the same float32 basis, derived rows and baselines), formats it as the
website does (`abbreviateHero()`, one or two decimals of a percent; `pack_kernel.cpp` reproduces
d3-format's rounding exactly, ties included), and compares it with the CSV's text. Each value that
differs is stored as the CSV's own 6-significant-figure decimal, which the browser parses to the
same double the CSV gave. The US, which the browser builds from the states, gets its own fixes
against the US CSVs (`pack_us_fixes()`), computed while each policy year's file is written. About
98,000 values (0.03%) are fixed, 0.5 MB before gzip, +0.08 MB in the files. The CSV values come
from the interpolated runs, so this needs 6 levels (above), and the US's from the states' scenarios
as the US CSVs are built (`us_terms()`, `us_results_values()`). Most values don't need the CSV's
exact value to decide: an approximation (the node runs times the job's interpolation weights,
before the CSVs' rounding to 6 significant figures) settles every cell whose text can't change
within that rounding of it (half a unit of the 6th digit; 2e-5 relative for the US, whose CSVs
round each state first). One C++ pass per table (`pack_fix_scan_cpp()`) checks every cell from
the decoded fit and the node runs without building value matrices; only the ~0.3% left (~3% for
the US) get their exact CSV value (`pack_interp_cells_cpp()`: the same doubles as the CSV path).
The US's decoded values are the states' summed in C++ (`pack_us_accumulate_cpp()`). `coef_basis: fit` fits
the interpolated scenarios instead.

`tools/pack_csv_tree.R` packs any policy's existing CSV tree (taxes, air laws, T21, expenditure,
health warnings, nicotine) the same way, from seconds to about 2 minutes (air laws reads 8 GB).
Taxes leaves the US to the browser (`--us=derived`, with `inputs.population_csv`); the others store it:

```bash
Rscript R-fast/tools/pack_csv_tree.R --src=/path/to/taxes/2.0.4 --out=/path/to/taxes/2.0.4-packed --us=derived
Rscript R-fast/tools/pack_csv_tree.R --src=/path/to/airlaws/2.0.1 --out=/path/to/airlaws/2.0.1-packed --target=display
Rscript R-fast/tools/pack_csv_tree.R --src=/path/to/tcexp/2.0.1 --out=/path/to/tcexp/2.0.1-packed --target=display
```

`--target=display` (air laws, expenditure: 4–6× smaller) packs to what the app shows rather than
the CSVs' printed digits: a coarse fit plus the stored residuals of every scenario's curve still off
by more than 0.1% of its own largest value, and scenarios with next to no effect as exact zeros
(`pack_display_opts()` in `lib/coefficients.R`).

## Files

| File | Purpose |
|---|---|
| `run_tax_grid.R` | TCP tool files for the scenario grid (states and US) |
| `run_tax_figures.R` | `baseline_results.rds`, `tax_out_list.rds`, `figs/tax/*.svg` (and/or `.jpg`) and `index.html` |
| `lib/tcp_fast.R` | The model: same functions as `R/02_model_functions.R`, fast |
| `lib/cohort_kernel.cpp` | Compiled cohort model and smoking-attributable-death sum |
| `lib/us_results.R` | US results: population-weighted average of the state results |
| `lib/coefficients.R` | Packs policy results for the TCP tool (`grid.coef_dir`, `tools/pack_csv_tree.R`) |
| `lib/model_inputs.R` | Reads the packed model inputs (`data/model_inputs/`); format and encoding |
| `lib/config.R` | Reads `config.yml` and command-line overrides |
| `lib/gallery.R` | `index.html`: every figure on one page, by state |
| `lib/packages.R` | Installs missing R packages from CRAN on first run |
| `config.example.yml` | Template listing every setting |
| `tools/check_equivalence.R` | Test: fast functions give `identical()` results to `R/02_model_functions.R` |
| `tools/compare_trees.R` | Test: compares two output trees file by file and cell by cell |
| `tools/pack_csv_tree.R` | Packs an existing policy CSV tree for the TCP tool |
| `tools/pack_model_inputs.R` | Packs the `.RData` state inputs into `data/model_inputs/state_inputs.rds` |

The tax figure functions live in `R/tax_plots.R`. Both `R/04_visualization_policy_specific.R` and `run_tax_figures.R` load that file, so the figures are defined in one place.

## How it differs from the original

The model arithmetic is unchanged. `lib/tcp_fast.R` performs every operation in the same order as `R/02_model_functions.R`, and `tools/check_equivalence.R` checks that every object it returns is `identical()` to the original's. The speed comes from doing less repeated work.

| Original (`R/`) | Fast (`R-fast/`) |
|---|---|
| Runs every grid tag: 51 states × 90 tags × 7 policy years = 32,130 `runstates()` calls | Runs one scenario per distinct total tax increase, `max(0, target − state price) + added tax`: 843 scenarios. Tags with the same total produce identical files. |
| Each `runstates()` call reloads the state's inputs and reruns the no-policy baseline | The inputs, mortality tables and baseline are computed once per state |
| Loops over cohort, age and year in R: 5–8 s per `runstates()` call | Vectorised R, or a compiled C++ kernel with the same arithmetic: about 6 ms per call |
| `generate_TCPoutput()` rebuilds every table for each scenario | `tcp_tables()` computes the row layout and baseline columns once per state and policy year |
| Writes per-scenario CSVs. `processing.ipynb` (pandas) then reshapes them into the TCP tool tree, and `update_us_results.py` builds the US results. | Writes the TCP tool tree and the US files directly, in a single step |
| A full copy of every duplicate file | Duplicates are symlinks to one file (`link: symlink`). `aws s3 cp` / `sync` uploads them as real files. |
| Recomputes everything on each run | The same by default. `--cache=on` saves each scenario's results (~0.5 GB) and reuses them while the inputs and model code are unchanged, e.g. when only the output or packing code changed. Packed-only runs interpolate instead (above) and don't use it |

Output compared with the original pipeline:

- **Compared with the earlier version of this code**, which emulated pandas to reproduce `processing.ipynb` byte for byte: every state file is byte-identical. Of the 98,280 files, only 7 US deaths and lyg files differ. Each has one near-zero cell that is exactly 0 here and pandas float noise (~1e-29) in that version.
- **`tcp-data` 2.0.4:** both this code and the original R code differ from the published 2.0.4 only in near-zero cells of deaths and lyg, such as `-3.6e-15` against `0`. All differences are at most 1e-8 in absolute size, or 2.3e-12 relative to the column's largest value, and every results file is identical.
- **`run_tax_figures.R` lists:** they keep only `df_mort.outputs` and `df_CSprevs.by.state` (plus `initprice` and `tax_raise`), which is everything the figure scripts read. The original also stored `l_prev_out`, about 50 MB per scenario.

## Checking changes

```bash
Rscript R-fast/tools/check_equivalence.R --states=AK,CA --policy-years=2026,2040   # against HEAD's R/02
Rscript R-fast/experiments/interp_lab.R   # interpolated scenarios against exact runs, every state and table
Rscript R-fast/tools/compare_trees.R --ref=<previous output> --new=<new output>
```
