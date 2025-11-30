# Reproducing results for "Exact confidence intervals for the mixing distribution from binomial mixture distribution samples"
#######################################################################

1. Install from CRAN the following packages:
  `Rcpp, ggplot2, doRNG, doParallel, hash, RcppThread, R.rsp,deconvolveR`

2. Install the 'mcleod' package from https://github.com/barakbri/mcleod using the following R commands:

```
Sys.setenv(USE_CXX14 = 1)
# install.packages("devtools") # install only if devtools not previously installed
devtools::install_github('barakbri/mcleod', build_vignettes = TRUE)
```

End-User Documentation: R code documentation and examples for different use cases can be found for the following functions:

 - `mcleod(...)` - provides Bayes estimate for the mixing distribution (also how to plot Bayes estimate of the mixing distribution)
 - `mcleod.estimate.CI(...)` - estimate Confidence Curves (also has examples on how to plot curves)
 - `mcleod.estimate.CI.single.q(...)` - estimate CI for a single value of Q
 - `mcleod.estimate.CI.single.theta(...)` - estimate CI for a single value of theta
 
 The package also features an extensive vignette available using:
 `browseVignettes(package = 'mcleod')`

3. Run the script `Analyses.R` using the following modes:
  `MODE = 1` for analyzing the data of Gholami et al. (2015),
  `MODE = 2` for running the simulation example with K=1000 (found in the web appendix).
  `MODE = 3` for running the simulation example with K=100 (found in the web appendix).
  The `MODE` parameter can be set at the header of the script. 
  Please change the number of cores manually before running.

4. Run `Figures.R` to generate Figure 1 found in the introduction. This step uses the results from step 2 (`MODE=1`). The script also requires the `deconvolveR` package from CRAN (implementation of Efron (2016), see step 1 above).

5. Run `Script_for_Examples.R` in order to reproduce the numerical results and plots found in Examples 2.1 and 3.1 of the manuscript. The script references different parts of the text, where computations are explained. 

6. Run `Sim_CIs.R` in order to reproduce the simulation results in Section 4 (July 2025 revision).
This script also uses the `deconvolveR` package.
Please change the `results_dir` argument at the header of the file to indicate where results will be placed.
The file `all_reps_combined.csv` provides the confidence intervals for both methods across all simulations settings and replicates, and was used to generate the summary statistics found in the table of Section 4.

7. Run `Sim_CIs_additional_Figures.R` in order to produce the figures found in appendix D.
Please change the `results_dir` argument at the header of the file to indicate where results will be placed.
Results will consist of PDF figures in a directory structure by mixing distribution, number of binomial draw, and number of samples.