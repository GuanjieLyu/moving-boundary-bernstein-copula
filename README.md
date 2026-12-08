# On the moving-boundary expansions for the empirical Bernstein copula

**Guanjie Lyu and Selim O. Susam**

[simulation.R](simulation.R) reproduces the Monte Carlo study in Section 4 and Appendix C of the manuscript. It generates all data from fixed random seeds. No external datasets, saved results or other scripts are needed.

## Requirements

Install the R packages once from the R console:

```r
install.packages(c("copula", "ggplot2", "Rcpp"))
```

Use R with Cairo PDF support and a working C++ compiler for Rcpp (Rtools on Windows). Installing packages from source may also require the GSL development libraries. The reference environment is Linux (WSL), R 4.5.2, copula 1.1-6, ggplot2 4.0.2 and Rcpp 1.1.1.

## Run

From a terminal in the folder containing the script:

```sh
Rscript simulation.R
```

Alternatively, set the R working directory to that folder and run `source("simulation.R")` in a fresh R session. The default is one worker. On Linux or macOS, an optional argument sets the worker count, for example `Rscript simulation.R 8`. Native Windows uses one worker.

The script runs 1,000 replications per configuration. It creates three folders in the working directory and replaces outputs with the same names on subsequent runs.

| Folder | Contents |
|---|---|
| `figures/` | Seven PDFs: Figures 4.1-4.4 and C.1-C.3 |
| `tables/` | Four CSV files: Tables 4.1 and C.1-C.3 |
| `results/` | Simulation summaries and Frank bias diagnostics |

## Experiments

1. **Moving-boundary rates.** Independence, FGM and Frank copulas at four corners. Figures 4.1 and 4.2 compare scaled mean squared errors with theoretical constants. Figure C.1 examines the refined approximation for Frank.
2. **Estimator comparison.** Figures 4.3, C.2 and C.3 compare the empirical Bernstein copula and the empirical copula at identical moving points. Clayton is included only in this comparison.
3. **Relative error.** Figure 4.4 examines relative mean squared error for the local corner probability under FGM and Frank copulas.

The main simulation uses seed 5071200 plus the job index. The relative-error experiment uses seed 20261207. The script checks the estimators against direct Bernstein sums and prints the R session information at completion.
