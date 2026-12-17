# Artificial light at night (ALAN) and pregnancy outcomes: systematic review and meta-analysis

Data and R code for a systematic review and meta-analysis of outdoor artificial light at night (ALAN) exposure and maternal and birth outcomes, including gestational diabetes (GDM) and preterm birth (PTB).

> **Status:** manuscript in preparation. PROSPERO registration: _CRDxxxxxxxxx (to be added)_.

## Repository structure

```
.
├── data/
│   ├── ALAN_meta_analysis_dataset.xlsx   # analysis-ready extraction dataset
│   └── quality/
│       ├── OHAT_risk_of_bias.csv         # OHAT risk-of-bias ratings (main tool), with tiers
│       └── NOS_quality.csv               # Newcastle-Ottawa Scale scores (supplementary)
├── R/
│   ├── convert_HR_to_OR.R                # HR -> OR conversion for Mu 2026 (documents values in PTB_meta)
│   ├── run_meta.R                        # GDM and PTB random-effects meta-analyses + sensitivity analyses
│   ├── run_maternal_composite.R          # exploratory pooled "any maternal complication" analysis
│   ├── forest_by_outcome.R               # forest plots of all studies grouped by outcome
│   ├── forest_supplementary.R            # one forest plot per pooled analysis (supplementary figures)
│   └── run_rob_sensitivity.R             # sensitivity analyses by OHAT risk-of-bias tier
├── results/                              # all tables (.csv) and figures (.png/.pdf) produced by the code
├── run_all.R                             # runs every script in order
├── LICENSE                               # MIT
└── ALAN_pregnancy_meta_analysis.Rproj    # RStudio project (sets the working directory)
```

## Data

`data/ALAN_meta_analysis_dataset.xlsx` holds the extracted and verified effect estimates from the included studies. Sheets:

| Sheet | Contents |
|---|---|
| `Notes` | Definitions, harmonisation rules and key assumptions |
| `GDM_meta` | One row per study estimate used in the GDM meta-analyses |
| `PTB_meta` | One row per study estimate used in the PTB meta-analyses |
| `All_estimates_corrected` | Full extraction of every reported estimate, with log effect (`yi`) and standard error (`sei`) |
| `Corrections_log` | Every cell changed during verification against the full texts |

Effect estimates were harmonised to a common scale (per 1 SD of ALAN, and per 10 nW/cm²/sr) assuming a log-linear dose-response. Hazard ratios (Mu 2026) were converted to odds ratios following Shor et al. (2017). Assumptions are listed in the `Notes` sheet.

Full-text articles are copyrighted and are **not** included.

## Methods in brief

- Random-effects meta-analysis (REML estimator of τ²) with Hartung-Knapp-Sidik-Jonkman confidence intervals; Wald intervals and fixed-effect estimates reported for comparison.
- 95% prediction intervals; heterogeneity by I², τ² and Cochran's Q.
- One estimate per independent dataset in each analysis.
- Sensitivity analyses: leave-one-out, exposure window, exposure scale, study design, and OHAT risk-of-bias tier.

## How to run

Requirements: R (≥ 4.1) and the packages **metafor** and **readxl**.

```r
install.packages(c("metafor", "readxl"))
```

Then, from the repository root (or after opening `ALAN_pregnancy_meta_analysis.Rproj` in RStudio):

```bash
Rscript run_all.R
```

Each script can also be run on its own from the repository root, e.g. `Rscript R/run_meta.R`. All paths are relative to the repository root, and outputs are written to `results/`.

Main outputs:

| File | Description |
|---|---|
| `results/meta_results.csv` | Pooled estimates for all GDM and PTB analyses |
| `results/forest_maternal_by_outcome.png/.pdf` | Forest plot, maternal outcomes |
| `results/forest_infant_by_outcome.png/.pdf` | Forest plot, birth and infant outcomes |
| `results/forest_GDM_T1.png`, `forest_GDM_T2.png` | GDM, first and second trimester |
| `results/forest_PTB_primary.png`, `forest_PTB_without_Sun2023.png` | Preterm birth |
| `results/maternal_composite_results.csv` and `forest_maternal_composite_*.png` | Exploratory composite maternal outcome |
| `results/rob_sensitivity_results.csv` | Risk-of-bias sensitivity analyses |

Results were produced with R 4.3.3, metafor 4.4.0 and readxl 1.4.3.

## Citation

If you use this code or data, please cite:

> _Authors. Title. Journal. Year. DOI: to be added._

## License

Released under the [MIT License](LICENSE).

## Contact

_Corresponding author name and email, to be added._
