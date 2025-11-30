# Extended simulation script for comparing Bayesian CI (mcleod) vs Efron's DeconvolveR
# Implements settings A–G as specified by the user

# 0. Load required libraries --------------------------------------------------
library(mcleod)       # Your Bayesian CI method
library(deconvolveR)  # Efron's deconvolution

# 1. Global parameters --------------------------------------------------------
# Grid for evaluation
tau <- seq(from = 0.005, to = 0.995, by = 0.005)
# Confidence level for pointwise CIs
alpha_CI <- 0.90
# Tuning parameter for mcleod (NA = paper's data adaptive method)
rho_value <- NA
# Base results directory
results_dir <- "c:/results_20250701_Figures/"

# 2. Define N settings (A.2) --------------------------------------------------
N_settings <- list(
  const20          = function(n) rep(20, n)#,
)
N_labels <- c(
  const20          = "N constant 20"#,
)

# 3. Define mixing distributions (A.3) ----------------------------------------
mixing_dists <- list(
  normal_logodds   = function(n) inv.log.odds(rnorm(n, -2, 0.5) + 3 * rbinom(n,1,0.3)),
  two.mass.25_75   = function(n) sample(c(0.25,0.75), n, TRUE),
  mass0_right_tail = function(n) { comps <- sample(c("pt0","beta"), n, TRUE, prob=c(0.4,0.6)); p<-numeric(n); p[comps=="pt0"]<-0; p[comps=="beta"]<-rbeta(sum(comps=="beta"),3,1); p },
  beta_2_2         = function(n) rbeta(n,2,2)
)
mix_labels <- c(
  normal_logodds   = "Normal log-odds",
  two.mass.25_75   = "Point masses at .25 & .75",
  mass0_right_tail = "40% at 0, rest Beta(3,1)",
  beta_2_2         = "Beta(2,2)"
)

# 4. Build full grid of simulation cases (A) -------------------------------
case_grid <- expand.grid(
  n            = c(250),
  N_setting    = names(N_settings),
  mixing_dist  = names(mixing_dists),
  stringsAsFactors = FALSE
)
# Add human-readable descriptions
case_grid$desc <- with(case_grid,
  paste0("n=", n, "; ", N_labels[N_setting], "; ", mix_labels[mixing_dist])
)

# 5. Precompute large samples for true CDF per mixing dist -------------------
true_samples <- lapply(names(mixing_dists), function(md) mixing_dists[[md]](1e6))
names(true_samples) <- names(mixing_dists)
true_ecdfs <- lapply(true_samples, ecdf)

# 6. Data generation wrapper (C) ---------------------------------------------
generate_data <- function(case_row) {
  n      <- case_row$n
  N      <- N_settings[[case_row$N_setting]](n)
  p_true <- mixing_dists[[case_row$mixing_dist]](n)
  X      <- rbinom(n=n, size=N, prob=p_true)
  list(N=N, p=p_true, X=X)
}

# 7. Method wrappers (D) -----------------------------------------------------
run_mcleod <- function(X, N,q) {
  CI_par <- mcleod.CI.estimation.parameters(rho.set.value = rho_value, alpha.CI = alpha_CI)
  obj    <- mcleod.estimate.CI(X = X, N = N, CI_param = CI_par, compute_CI_curves = TRUE)
  # Interpolate onto tau-grid
  theta_vec <- obj$bank$CI_param$theta_vec
  p_grid    <- inv.log.odds(theta_vec)
  lower_fun <- approxfun(p_grid, obj$computed_curves$q_star_GE, rule=2)
  upper_fun <- approxfun(p_grid, obj$computed_curves$q_star_LE, rule=2)
  a_vec     <- inv.log.odds(obj$res_mcleod_data$parameters_list$a.vec)
  point_fun <- approxfun(a_vec, obj$CDF_data, rule=2)
  data.frame(
    p     = tau,
    est   = point_fun(tau),
    lower = lower_fun(tau),
    upper = upper_fun(tau)
  )
}

run_deconv <- function(X, N) {
  mat    <- cbind(N, X)
  model  <- deconv(tau = tau, X = mat, family = "Binomial", c0 = 1)
  Z      <- qnorm(1 - (1 - alpha_CI)/2)
  G      <- model$stats[, 'G']
  SE     <- model$stats[, 'SE.G']
  data.frame(
    p     = tau,
    est   = G,
    lower = pmax(G - Z * SE, 0),
    upper = pmin(G + Z * SE, 1)
  )
}

# 8. Plotting function (F) ---------------------------------------------------
plot_case <- function(m1, m2, true_ecdf_fun, title, pdf_file, show_point = FALSE) {
  pdf(pdf_file, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  plot(tau, true_ecdf_fun(tau), type = 'l', lwd = 2, ylim = c(0,1),
       main = title, xlab = 'p', ylab = 'CDF F_P(p)')
  if (show_point) {
    lines(tau, m1$est, col = 'blue', lty = 1, lwd = 2)
    lines(tau, m2$est, col = 'red',  lty = 1, lwd = 2)
  }
  lines(tau, m1$lower, col = 'blue', lty = 2, lwd = 2)
  lines(tau, m1$upper, col = 'blue', lty = 2, lwd = 2)
  lines(tau, m2$lower, col = 'red',  lty = 2, lwd = 2)
  lines(tau, m2$upper, col = 'red',  lty = 2, lwd = 2)
}

# 9. Main loop: compute/load & plot (E) -------------------------------------
mode <- "compute_and_plot"  # or "load_and_plot"
cases_to_run <- NULL         # e.g. vector of row indices to recompute, or NULL for all

for (i in seq_len(nrow(case_grid))) {
  if (!is.null(cases_to_run) && !(i %in% cases_to_run)) next
  cs    <- case_grid[i, ]
  dir_i <- file.path(results_dir, cs$mixing_dist, cs$N_setting, paste0("n", cs$n))
  dir.create(dir_i, recursive = TRUE, showWarnings = FALSE)

  data_file    <- file.path(dir_i, "data.rds")
  methods_file <- file.path(dir_i, "methods.rds")
  plot_file    <- file.path(dir_i, "plots.pdf")

  # Generate or load data
  if (mode == "compute_and_plot" || !file.exists(data_file)) {
    data_list <- generate_data(cs)
    saveRDS(data_list, data_file)
  } else {
    data_list <- readRDS(data_file)
  }

  # Run or load methods
  if (mode == "compute_and_plot" || !file.exists(methods_file)) {
    res1 <- run_mcleod(data_list$X, data_list$N)
    res2 <- run_deconv(data_list$X, data_list$N)
    saveRDS(list(mcleod = res1, deconv = res2), methods_file)
  } else {
    out_list <- readRDS(methods_file)
    res1     <- out_list$mcleod
    res2     <- out_list$deconv
  }

  # Plot results
  plot_title <- cs$desc
  plot_case(res1, res2, true_ecdfs[[cs$mixing_dist]], plot_title, plot_file)
}

# End of script
