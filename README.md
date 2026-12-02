# Predicting long-term evolutionary outcomes from fluctuating selection estimates

Code and data accompanying the manuscript:

> Predicting long-term evolutionary outcomes from fluctuating selection estimates: revisiting the optimal clutch size in stochastic environments (MS 63091, revised manuscript).

## Overview

This repository contains the R and Stan code used to fit the statistical models, estimate the theoretical quantities, and reproduce the tables and figures in the manuscript. We use Bayesian random-regression models of fluctuating selection to estimate the long-run optimum, the effects of environmental stochasticity on expected selection and the extent to which tracking a fluctuating optimum reduces variation in selection.

The empirical analysis revisits the study of clutch size and recruitment in great tits (*Parus major*) at Wytham Woods, Oxford, UK (Boyce & Perrins, 1987), using data from 1980–2022. Model specifications and derivations are given in Supplements S1–S4 of the revised manuscript.

## Repository structure

```text
.
├── README.md
├── data.csv
├── Setup.R
├── MainModels.R
├── GaussianModelSimple.stan
├── MainTables.R
├── FigureInputs.R
├── SensitivityModels.R
├── FigureConcept.R
├── FigureData.R
├── FigureStochastic.R
├── run_all.R
├── inputs/        # Generated tables and numerical values for the manuscript
├── figure_data/   # Numerical summaries used to draw Figures 2 and 3
└── Figures/       # Figure PDFs
```

## Requirements

The analyses were conducted in R (version 4.5.1). Model fitting and posterior summaries require the following packages:

```r
install.packages(c("brms", "rstan", "posterior"))
```

A working RStan installation and C++ toolchain are required to fit the models. The version of `brms` must support the `beta_binomial()` family used in the sensitivity analysis. See the [RStan installation guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started) for setup instructions.

The three plotting scripts use base R and can be run without fitting the models. A Cairo PDF device is preferred for font embedding.

## Data

`data.csv` contains the breeding and recruitment variables used in the analysis. Each row represents a breeding attempt.

| Variable | Description |
| --- | --- |
| `year` | Breeding year |
| `cs` | Clutch size (number of eggs) |
| `layday` | Laying date in days, on the original data scale |
| `hatchdate` | Hatch date; used to exclude attempts with missing hatch dates |
| `recruit` | Number of offspring recruiting to the breeding population the following year |

`Setup.R` prepares the data, excludes attempts with missing values in the required variables and excludes 2023 because recruitment in the following year was not yet available. The analysed data consist of 10,453 breeding attempts over 43 years (1980–2022). Clutch size is standardised over all years and, where required, centred within years. Laying date is centred within years, population density is calculated from the number of breeding attempts, and relative fitness is calculated as recruitment divided by the annual mean.

The Wytham Woods great tit data are managed by the University of Oxford. The data are provided here for reproducibility during peer review; any further use is subject to the applicable data-access conditions.

## Reproducing the analyses

Set the R working directory to the root of the repository (the directory containing `data.csv` and `run_all.R`). To run all model-fitting, table-generation and plotting steps:

```r
source("run_all.R")
```

Alternatively, from a terminal in the same directory:

```bash
Rscript run_all.R
```

The workflow also records the R session information and package versions in `sessionInfo.txt`. The following steps can be run individually.

### 1. Principal models and derived quantities

```r
source("MainModels.R")
```

This script fits the five principal models described in Supplement S3. The models include laying date, its interaction with clutch size and population density as covariates, as specified in the manuscript.

| Model | Description | Cached fit in `models/` |
| --- | --- | --- |
| Log-linear | Negative-binomial model of absolute recruitment, with clutch size centred over all years | `m1_loglinear.rds` |
| Gaussian fitness function | Negative-binomial model with year-specific peak height and optimum position, fitted directly in Stan | `m2_gaussian.rds` |
| Within-year | Negative-binomial model with clutch size centred within years | `m3_withinyear.rds` |
| Relative fitness | Gaussian identity-link regression of recruitment divided by its annual mean | `m4_relative.rds` |
| Tracking | Log-linear model including annual mean clutch size and its interaction with clutch size | `m5_tracking.rds` |

`MainModels.R` also calculates the derived theoretical quantities and calls `MainTables.R` and `FigureInputs.R`. These generate Table 2, Tables S1–S2, the numerical values reported in the manuscript, and the posterior summaries used to plot Figures 2–3.

### 2. Sensitivity analyses

```r
source("SensitivityModels.R")
```

This script fits the two additional models described in Supplement S4 and compares their estimates with those of the principal log-linear model:

- A beta-binomial model of recruitment probability per egg (`m6_beta_binomial.rds`).
- A negative-binomial model allowing the strength of stabilising selection to vary among years (`m7_variable_curvature.rds`).

Run `MainModels.R` first, as the sensitivity analysis requires the fitted principal log-linear model. The sensitivity tables are written to `inputs/`.

### 3. Figures

```r
source("FigureConcept.R")
source("FigureData.R")
source("FigureStochastic.R")
```

| Script | Figure |
| --- | --- |
| `FigureConcept.R` | Figure 1: Illustrative effects of variation in the height and position of the fitness peak on arithmetic and geometric mean fitness |
| `FigureData.R` | Figure 2: Annual fitness functions and arithmetic and geometric mean fitness for great tit clutch size |
| `FigureStochastic.R` | Figure 3: Temporal variance in log-fitness and the contribution of the covariance penalty to expected selection |

The scripts write PDFs to `Figures/`. Figure 1 is independent of the empirical analyses. Figures 2 and 3 can be reproduced directly from the supplied CSV files in `figure_data/`, without refitting the statistical models.

## Model fitting and reproducibility

Fitted model objects are not included in the repository. The scripts create the `models/` directory and save fitted objects there. Existing fits from the same analysis can be reused; to refit a model, move or remove its corresponding cached RDS file before running the script.

The `brms` models use three chains with 4,000 iterations per chain, and the direct Stan model uses four chains with 2,000 iterations per chain. Half of the iterations are warm-up. All fits use seed 1. The sensitivity models use `init = 0` and `adapt_delta = 0.95`. The principal `brms` models use default priors, and the priors for the Gaussian fitness-function model are defined in `GaussianModelSimple.stan`. See Supplement S3 for further details.

The repository includes the generated table files, numerical summaries and figure PDFs used for the manuscript. The complete workflow regenerates these outputs. Retain a copy of the supplied outputs if you want to compare them against newly fitted models. Posterior summaries from new fits may differ slightly due to Monte Carlo variation or differences between software versions.

## Output files

- `inputs/table_main.csv` and `inputs/table_main.tex`: Table 2.
- `inputs/table_S1.tex` and `inputs/table_S2.tex`: Supplementary model estimates and diagnostics.
- `inputs/table_S_distribution.tex` and `inputs/table_S_curvature.tex`: Sensitivity analyses in Supplement S4.
- `inputs/results_numbers.tex`: LaTeX commands containing the numerical results reported in the manuscript.
- `figure_data/`: Posterior summaries for the empirical figures.
- `Figures/`: Three figure PDFs.

The LaTeX files in `inputs/` are fragments for inclusion in the manuscript and supplementary material, rather than standalone documents. The notation table (Table 1) is part of the manuscript and is not generated by R.

## Citation

Please cite the accompanying manuscript when referring to these analyses. Author details are omitted from this README during anonymous peer review.

The statistical analyses use `brms` (Bürkner, 2017) and Stan (Carpenter et al., 2017).
