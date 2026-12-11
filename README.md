# Three-Arm Randomised Trial: Efficacy, Safety and Repeated-Measures Pipeline (R)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25097494.svg)](https://doi.org/10.5281/zenodo.25097494)

A reproducible R workflow for a **three-arm, dose-ranging randomised controlled trial** (control, low dose, high dose; `n = 150`, 50 per arm). It is demonstrated on an ICU trial of an oral vasopressor-sparing adjunct in septic shock, with vasopressor weaning as the primary endpoint.

> **Data notice:** Synthetic data modelled on a real clinical research project; original data withheld for confidentiality.
>
> `R/00_generate_synthetic_data.R` draws all variables from a Gaussian copula built only from aggregate parameters: quantiles, category proportions and latent correlations estimated with polyserial, polychoric and tetrachoric methods, including correlations with the allocated arm. Allocation is fixed at 50 per arm. Weaning time is censored at 168 h for patients who are not weaned.

---

## Statistical methods demonstrated

| Step | Methods |
| :--- | :--- |
| Baseline balance | Shapiro-Wilk-guided ANOVA or Kruskal-Wallis; Fisher's exact test (Monte Carlo for multi-level factors) |
| Primary binary endpoint | Risk ratio (Katz log CI) and risk difference (Newcombe hybrid score CI) for each dose versus control; Fisher's exact test; Cochran-Armitage test for dose-response trend |
| Time to event | Kaplan-Meier medians with 95% CIs, log-rank test, Cox model adjusted for baseline SOFA, Schoenfeld residual test of proportional hazards |
| Secondary endpoints | Kruskal-Wallis with Holm-adjusted pairwise Wilcoxon tests versus control; binary secondary outcomes as for the primary endpoint |
| Safety | Adverse-event rates by arm with risk ratios, risk differences and Fisher's exact tests (continuity handling for zero cells) |
| Repeated measures | Linear mixed-effects models (`lme4`, `lmerTest`) with arm x time fixed effects and random patient intercept; Type III ANOVA with Satterthwaite df; `emmeans` arm-versus-control contrasts with Holm adjustment |
| Figures | Cumulative weaning curves, model-based trajectories with 95% CIs, forest plot of risk ratios |

---

## Repository structure

```text
three-arm-rct-efficacy-safety-pipeline/
├── run_all.R                          # Runs the full pipeline
├── R/
│   ├── 00_install_packages.R
│   ├── 00_generate_synthetic_data.R   # data/synthetic_three_arm_rct_n150.csv
│   ├── 01_efficacy_safety_analysis.R  # Tables 1-5
│   ├── 02_repeated_measures_lmm.R     # Tables 6-7
│   ├── 03_generate_figures.R          # Figures 1-3
│   ├── utils_synthetic.R              # Gaussian-copula simulator
│   └── utils_stats.R                  # Formatting helpers
├── data/
└── output/ (tables/, figures/)
```

## Quick start

```r
source("R/00_install_packages.R")  # first time only
source("run_all.R")
```

Tested with R 4.6. Required packages: `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `survival`, `lme4`, `lmerTest`, `emmeans`.

---

## Sample outputs (synthetic data)

### Risk ratios versus control
![Risk ratio forest plot](output/figures/Figure3_risk_ratio_forest.png)

### Model-based trajectories
![Mixed-model trajectories](output/figures/Figure2_LMM_trajectories.png)

---

## Author

**Islam Elsayed Elnemr**, MBBCh, M.Sc., FCCS
- ORCID: [0000-0002-4415-7304](https://orcid.org/0000-0002-4415-7304)
- GitHub: [github.com/IslamElnemr](https://github.com/IslamElnemr)

## How to cite

See [`CITATION.cff`](CITATION.cff).

## License

MIT License. See [LICENSE](LICENSE).
