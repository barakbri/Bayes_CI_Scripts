# Extended quantile-based simulation script for comparing Bayesian CI (mcleod) vs Efron's DeconvolveR
# Supports serial/parallel execution, load vs compute modes, and computes SE tables

# --- 0. Load libraries -------------------------------------------------------
library(mcleod)
library(deconvolveR)
library(doRNG)
library(foreach)
library(doParallel)

# --- 1. Global parameters ---------------------------------------------------
results_dir     <- "c:/results_20250630_q_sim/"
tau             <- seq(0.005, 0.995, 0.005)
q_target        <- 0.4
alpha_CI        <- 0.90
rho_value       <- NA
reps            <- 300 # set number of replicates
parallel        <- FALSE # keep false, parallelization happens on the mcleod level
load_existing   <- TRUE  # if TRUE, load raw_reps.rds when present instead of re-simulating
default_seed    <- 12345
n_workers       <- parallel::detectCores() - 1
set.seed(default_seed)

# --- 2. N-settings ----------------------------------------------------------
N_settings <- list(
  const20  = function(n) rep(20, n),
  const50  = function(n) rep(50, n)
)

# --- 3. Mixing distributions ------------------------------------------------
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

# --- 4. Case grid -----------------------------------------------------------
case_grid <- expand.grid(
  n            = c(80,250),
  N_setting    = names(N_settings),
  mixing_dist  = names(mixing_dists),
  stringsAsFactors = FALSE
)
case_grid$desc <- with(case_grid, paste0(
  "n=", n,
  "; N=",N_setting,
  "; ", mix_labels[mixing_dist]
))

# --- 5. True quantiles ------------------------------------------------------
true_samples <- lapply(mixing_dists, function(f) f(1e6))
# Extract q_target quantile value for each mixing distribution, ensuring names match keys
true_q <- vapply(
  true_samples,
  function(s) quantile(s, probs = q_target-0.001)[[1]], # -0.001 in order to account for deltas/jumps
  numeric(1)
)

# --- 6. CI functions -------------------------------------------------------- CI functions --------------------------------------------------------
run_mcleod_q <- function(X,N) {
  obj <- mcleod.estimate.CI.single.q(
    X = X, N = N, q = q_target,
    CI_param = mcleod.CI.estimation.parameters(
      rho.set.value = rho_value,
      alpha.CI      = alpha_CI,
      do_serial    = FALSE
    )
  )
  c(lower = mcleod::inv.log.odds(obj[1]), upper = mcleod::inv.log.odds(obj[2]))
}
run_deconv_q <- function(X,N) {
  model <- deconv(tau, cbind(N,X), family="Binomial", c0=1)
  Z     <- qnorm(1-(1-alpha_CI)/2)
  G     <- model$stats[,'G']; SE <- model$stats[,'SE.G']
  G_low <- pmax(G - Z*SE,0); G_hi <- pmin(G + Z*SE,1)
  pL    <- approx(G_hi, tau, xout=q_target, rule=2)$y
  pU    <- approx(G_low,tau, xout=q_target, rule=2)$y
  c(lower=pL, upper=pU)
}

# --- 7. Utility metrics -----------------------------------------------------
get_metrics <- function(L, U, p_true) {
  covL  <- mean(L <= p_true, na.rm = TRUE)
  covR  <- mean(U >= p_true, na.rm = TRUE)
  distL <- mean(p_true - L, na.rm = TRUE)
  distR <- mean(U - p_true, na.rm = TRUE)
  condL <- if(any(L <= p_true, na.rm=TRUE)) mean((p_true - L)[L <= p_true], na.rm=TRUE) else NA
  condR <- if(any(U >= p_true, na.rm=TRUE)) mean((U - p_true)[U >= p_true], na.rm=TRUE) else NA
  c(covL, distL, condL, covR, distR, condR)
}

# --- 8. Ensure results dir exists -----------------------------------------
if(!dir.exists(results_dir)) dir.create(results_dir, recursive=TRUE)

# --- 9. Case processing with load vs compute -------------------------------
process_case <- function(cs) {
  dir_i <- file.path(results_dir, cs$mixing_dist, cs$N_setting, paste0('n',cs$n))
  if(!dir.exists(dir_i)) dir.create(dir_i, recursive=TRUE)
  raw_path <- file.path(dir_i,'raw_reps.rds')
  p_true   <- true_q[cs$mixing_dist]
  print(paste0('Case ',cs$mixing_dist))
  
  
  # load or simulate replicates
  if(load_existing && file.exists(raw_path)) {
    df_reps <- readRDS(raw_path)
  } else {
    df_reps <- data.frame(rep=1:reps, L1=NA,U1=NA,L2=NA,U2=NA)
    for(r in seq_len(reps)) {
      print(paste0('iter. ',r,'/',reps))
      N_vec <- N_settings[[cs$N_setting]](cs$n)
      p_vec <- mixing_dists[[cs$mixing_dist]](cs$n)
      X_vec <- rbinom(cs$n, N_vec, p_vec)
      ci1   <- run_mcleod_q(X_vec, N_vec)
      ci2   <- run_deconv_q(X_vec, N_vec)
      df_reps[r,2:5] <- c(ci1, ci2)
    }
    saveRDS(df_reps, raw_path)
  }
  
  csv_path <- file.path(dir_i,'reps_data.csv')
  write.csv(df_reps,file = csv_path)
  
  # compute metrics
  mets1 <- t(sapply(1:reps, function(r) get_metrics(df_reps$L1[r], df_reps$U1[r], p_true)))
  mets2 <- t(sapply(1:reps, function(r) get_metrics(df_reps$L2[r], df_reps$U2[r], p_true)))
  
  mean1 <- colMeans(mets1); mean2 <- colMeans(mets2)
  se1   <- c(
    sqrt(mean1[1]*(1-mean1[1])/reps), sd(mets1[,2])/sqrt(reps), sd(mets1[,3])/sqrt(reps),
    sqrt(mean1[4]*(1-mean1[4])/reps), sd(mets1[,5])/sqrt(reps), sd(mets1[,6])/sqrt(reps)
  )
  se2   <- c(
    sqrt(mean2[1]*(1-mean2[1])/reps), sd(mets2[,2])/sqrt(reps), sd(mets2[,3])/sqrt(reps),
    sqrt(mean2[4]*(1-mean2[4])/reps), sd(mets2[,5])/sqrt(reps), sd(mets2[,6])/sqrt(reps)
  )
  
  data.frame(
    mixing_dist=cs$mixing_dist, N_setting=cs$N_setting, n=cs$n, desc=cs$desc,
    m1_covL=mean1[1],m1_distL=mean1[2],m1_condL=mean1[3],
    m1_covR=mean1[4],m1_distR=mean1[5],m1_condR=mean1[6],
    m2_covL=mean2[1],m2_distL=mean2[2],m2_condL=mean2[3],
    m2_covR=mean2[4],m2_distR=mean2[5],m2_condR=mean2[6],
    se1_covL=se1[1],se1_distL=se1[2],se1_condL=se1[3],
    se1_covR=se1[4],se1_distR=se1[5],se1_condR=se1[6],
    se2_covL=se2[1],se2_distL=se2[2],se2_condL=se2[3],
    se2_covR=se2[4],se2_distR=se2[5],se2_condR=se2[6],
    stringsAsFactors=FALSE
  )
}

# ---10. Execute cases (serial/parallel) ------------------------------------
if(parallel) {
  cl <- makeCluster(n_workers)
  registerDoParallel(cl)
  summary_df <- foreach(i=1:nrow(case_grid), .combine=rbind,
                        .packages=c('mcleod','deconvolveR','doRNG'),
                        .options.RNG=default_seed) %dorng% {
                          process_case(case_grid[i,])
                        }
  stopCluster(cl)
} else {
  summary_df <- do.call(rbind, lapply(1:nrow(case_grid), function(i) process_case(case_grid[i,])))
}

# ---11. Save summaries -----------------------------------------------------
# full table
write.csv(summary_df, file=file.path(results_dir,'summary_with_se.csv'), row.names=FALSE)
# means-only
mean_cols <- grep('^m[12]_', names(summary_df), value=TRUE, invert=FALSE)
summary_means <- summary_df[, c('mixing_dist','N_setting','n','desc',mean_cols)]
write.csv(summary_means, file=file.path(results_dir,'summary_means.csv'), row.names=FALSE)
# SE-only
se_cols <- grep('^se[12]_', names(summary_df), value=TRUE)
summary_ses <- summary_df[, c('mixing_dist','N_setting','n','desc',se_cols)]
write.csv(summary_ses, file=file.path(results_dir,'summary_ses.csv'), row.names=FALSE)

# ---12. Combine all per-case CSVs -----------------------------------------
csv_files <- list.files(results_dir, pattern='reps_data.csv$', recursive=TRUE, full.names=TRUE)
all_reps <- do.call(rbind, lapply(csv_files, function(f) {
  df <- read.csv(f)
  parts <- strsplit(dirname(f), .Platform$file.sep)[[1]]
  n_val      <- sub('^n', '', tail(parts,1))
  N_set      <- tail(parts,2)[1]
  mix_dist   <- tail(parts,3)[1]
  df$mixing_dist <- mix_dist
  df$N_setting   <- N_set
  df$n           <- as.integer(n_val)
  df
}))
write.csv(all_reps, file=file.path(results_dir,'all_reps_combined.csv'), row.names=FALSE)


# End of script
