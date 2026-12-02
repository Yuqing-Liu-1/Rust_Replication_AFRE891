# Replication of Rust (1987) in R

**AFRE 891 Final Project: replication package**

This package replicates **Table IX**, **Table X** and **Figure 3** of:

> Rust, J. (1987). "Optimal Replacement of GMC Bus Engines: An Empirical Model of
> Harold Zurcher." *Econometrica*, 55(5), 999–1033.
> **Paper:** <https://doi.org/10.2307/1911259> (also on JSTOR: <https://www.jstor.org/stable/1911259>)

The model is a dynamic discrete choice model of bus engine replacement. It is
estimated by the nested fixed point (NFXP) maximum likelihood algorithm.
All 12 estimated models (2 tables × 3 bus samples × 2 discount factors) reproduce
the published estimates.

## Why this subset

The project focuses on Tables IX and X and Figure 3, with the instructor's
approval:

* They are the paper's main structural results, including the test of whether the manager is forward-looking or myopic.
* Their published values are available, so every number can be checked against a target.
* One estimator produces all of them.

Section 1.3 of the report explains this choice in full.

## Folder structure

```
Rust-Replication/
├── README.md                     <- this file
├── Rust-Replication.Rproj        <- RStudio project (open this first)
├── Rust1987_Replication.Rmd      <- MAIN FILE: walks through the full replication
├── Rust1987_Replication.html     <- knitted output of the main file
├── R/
│   ├── data.R                    <- reads raw data, builds the estimation panel
│   ├── nfxp.R                    <- NFXP estimator (Bellman solver + likelihood + BHHH)
│   └── tables.R                  <- formats the comparison tables
├── raw_data/                     <- original data, unchanged, from Rust's NFXP archive
│   ├── README                    <- Rust's description of the data files
│   └── *.asc                     <- 9 files, one per bus model (Groups 1-4 are used)
└── data/
    └── published_estimates.csv   <- published Table IX / X values used for comparison
```

## What each script does

| File | Task |
|---|---|
| `R/data.R` | `read_bus_group()` reads one raw `.asc` file into a month × bus matrix. `discretize_group()` turns it into the estimation panel: mileage since replacement, mileage bin `x`, replacement decision `d`, and mileage increment `dx`. It is a line-by-line port of Rust's `STORDAT.GPR`. `load_bus_data()` pools several bus groups. |
| `R/nfxp.R` | `transition_matrix()` builds the mileage transition matrix. `bellman()` is the Bellman operator. `solve_ev()` solves the fixed point using contraction plus Newton–Kantorovich steps. `make_loglik()` returns the per-observation log-likelihood. `estimate_nfxp()` runs Rust's three-stage estimator with BHHH from the `maxLik` package. `fitted_hazard()` gives P(replace \| x). |
| `R/tables.R` | `compare_panel()` and `lr_panel()` put our estimates next to the published ones. |
| `Rust1987_Replication.Rmd` | Sources the three scripts above, runs all estimations, and produces every table and figure. |

## How to replicate

1. Open `Rust-Replication.Rproj` in RStudio. This sets the working directory, and
   all file paths are relative to the project folder.
2. Install the required packages (once):
   ```r
   install.packages(c("maxLik", "ggplot2", "kableExtra", "rmarkdown", "knitr"))
   ```
3. Open `Rust1987_Replication.Rmd` and click **Knit**.

You do not need to run the scripts in `R/` separately; the Rmd sources them in
its `setup` chunk, in the order `data.R`, `nfxp.R`, `tables.R`. The first knit
takes about 2 minutes, mostly the *n* = 175 models. The estimates are then
cached in `Rust1987_Replication_cache/`; delete that folder to re-estimate from
scratch.

Tested with R 4.3.3 and maxLik 1.6.10.

## Where each output is produced

The section numbers refer to the knitted report.

| Output | Section in the Rmd | Chunk |
|---|---|---|
| Data description and sample sizes | 4 Data | `data` |
| All 12 model estimates | 6 Estimation | `estimate` |
| **Table IX** (Panels A, B, C) | 7.1 | `table9` |
| **Table X** (Panels A, B, C) | 7.2 | `table10` |
| **Figure 3** | 7.3 | `figure3` |

## Data source

The `raw_data/*.asc` files and `raw_data/README` are taken unchanged from John
Rust's NFXP archive: <https://editorialexpress.com/jrust/nfxp.zip>. They contain
monthly odometer readings and engine replacement dates for 162 buses of the
Madison Metropolitan Bus Company, December 1974 to May 1985. Tables IX and X use
Groups 1–4: 104 buses and 8,156 bus-months.

`data/published_estimates.csv` contains the published values of Rust (1987),
Tables IX and X, as transcribed in Ferrall (2023),
<https://ferrall.github.io/OODP/Rust1987.html>.

## Quick example

```r
source("R/data.R"); source("R/nfxp.R")
d   <- load_bus_data(4, n = 90)               # Group 4: 4,292 bus-months
fit <- estimate_nfxp(d, n = 90, beta = 0.9999)
cbind(estimate = fit$coef, se = fit$se)       # RC = 10.075, theta11 = 2.293
```
