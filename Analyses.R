# Script 1:
# This script is used for running both the analysis for the Efron data,
# And for the simulation example in the appendix. The file needs to be run
# three times: with MODE=1 for the Efron data analysis, and MODE=2 and MODE=3 for the simulation examples.
# An additional chart is produced via Figures.R, after running this script
# See additional comments in the Readme.txt on how to install the mcleod package and other prerequisites

library(mcleod)
SEED = 20230925

# MODE =1 for running the Efron analysis, MODE = 2 or MODE=3 for the simulation examples
MODE = 1

# Parameters for script and storing results
LABEL = 'NONE' # will be set in each mode for plot labels and directory name
TRUE_KNOWN = F # set to T in the simulation, indicating the true mixture distribution is known and plotted for comparison
SHOW_FIXED_RHO_ALTERNATIVES = F # showed we run an alternative analysis, with fixing the value of rho, and without splitting the data. This is used in the appendix to compare out rho-calibration method yields similar results to an analysis with the best possible value of rho.
OUTPUT_BASE_DIRECTORY = '~/Bayesian_CI_results/' # directory for results
NR.CORES = 32 # number of cores (change before running!). This was run on an i9-13900K , 32 GB ram PC, with UBUNTU 22.4. On windows PCs computation times are higher, due to how multiprocessing is handled.


# Method parameters:
PARAM_RATIO_HOLDOUT = 0.2 # 20% of the data is used for calibrating the value of rho
LEVEL = 6 # number of Polya tree levels
alpha.CI.value = 0.90 # confidence level for pointwise confidence intervals
NR.PERM = 200 # number of permutations for storing P.values.

# These method parameters are set here explicitly, in order to make the code more readable.
# If not set directly, the code will infer the possible candidate values for rho, scanned in the calibration procedure
GRID.SIZE = (5-(-5))/2^LEVEL # the difference between two values in the vector a. value is 0.15625 - this is due to working with a grid [-5,5] and 6 level tree.
MAX_RHO_TO_CONSIDER = floor(1/GRID.SIZE) * GRID.SIZE # the maximum value of rho to consider is the largest shift which is a complete multiple of the grid paramter, that is still smaller than 1 (selected values of rho are generally substantially smaller)
FIXED_RHO_VALUES_TO_CONSIDER = seq(0,MAX_RHO_TO_CONSIDER,GRID.SIZE) # the vector of rho's to consider when calibrating, from 0 to max rho, with "jumps" of the grid parameter

if(MODE == 1 ){ #Analyze Efron data
  library(deconvolveR) # data is given in the package
  data("surg")
  X = surg[,2] # number of successes
  N = surg[,1] # number of draws
  n= length(X) # number of samples
  
  LABEL = 'Efron_data_analysis' # output directory name
  SHOW_FIXED_RHO_ALTERNATIVES = T # whether to perform analysis with fixed values for rho, without splitting the data for calibration. Will also print a comparison plot.
}

if(MODE ==2 ){ #Simulation example with K=1000
  n = 1000  # number of samples
  N = rep(20,n)# number of draws 
  shape_1 = 2 # parameter for the beta distribution
  shape_2 = 2  
  LABEL = 'Simulation' # output directory name
  SHOW_FIXED_RHO_ALTERNATIVES = T # whether to perform analysis with fixed values for rho, without splitting the data for calibration. Will also print a comparison plot.
  set.seed(SEED)
  # generate data
  X = rbinom(n = n,size = N,prob = rbeta(n = n,shape1 = shape_1,shape2 = shape_2))
  
  # here we know the actual value of the mixing distibtution, and we hold the CDF curve using the following variables:
  TRUE_KNOWN = T
  oracle_x = seq(0.01,0.99,0.01)
  oracle_y = pbeta(q = oracle_x,shape1 = shape_1,shape2 = shape_2)
}

if(MODE ==3 ){ #Simulation example with K=100
  n = 100  # number of samples
  N = rep(20,n)# number of draws 
  shape_1 = 2 # parameter for the beta distribution
  shape_2 = 2  
  LABEL = 'Simulation_2' # output directory name
  SHOW_FIXED_RHO_ALTERNATIVES = T # whether to perform analysis with fixed values for rho, without splitting the data for calibration. Will also print a comparison plot.
  set.seed(SEED)
  # generate data
  X = rbinom(n = n,size = N,prob = rbeta(n = n,shape1 = shape_1,shape2 = shape_2))
  
  # here we know the actual value of the mixing distibtution, and we hold the CDF curve using the following variables:
  TRUE_KNOWN = T
  oracle_x = seq(0.01,0.99,0.01)
  oracle_y = pbeta(q = oracle_x,shape1 = shape_1,shape2 = shape_2)
}

# generate directory of all modes:
if(!dir.exists(OUTPUT_BASE_DIRECTORY))
  dir.create(OUTPUT_BASE_DIRECTORY)

# generate directoy for the corrent mode:
OUTPUT_MODE_DIRECTORY = paste0(OUTPUT_BASE_DIRECTORY,'/',LABEL,'/')

if(!dir.exists(OUTPUT_MODE_DIRECTORY))
  dir.create(OUTPUT_MODE_DIRECTORY)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

# object holding parameters for the analysis:
# this section is very verbose, for better readability.
# Parameters  have deafult values or are inferred automatically, but here we specifiy all of them directly.
# See documentation of functions mcleod.CI.estimation.parameters(...) and mcleod.estimate.CI(...) as well as
# the package vignette for additional discussion of parameters and defaults.

CI_param = mcleod.CI.estimation.parameters(theta_vec = seq(-5,5,GRID.SIZE), #This is the a vector - log odds of the probability for success (support of the mixing distribution/ polya tree)
                                           q_vec = seq(0.02,0.98,0.02), # Values for q, over which hypotheses are tested
                                           do_serial = F, # should computation be run in serial/ parallel (we choose parallel)
                                           prior_parameters = mcleod.prior.parameters(Beta.Heirarchical.Levels = LEVEL), #define the number of levels for the tree
                                           rho.estimation.perm = NR.PERM,nr.perms = NR.PERM, #number of permutations used in testing, both for testing hypothesis in the main analysis, and for testing in the calibration phase
                                           alpha.CI = alpha.CI.value, # confidence level for point-wise CI's
                                           rho.set.value = NA, #NA means automatic calibration, with split of the data. If set to a different value, we will not calibrate rho by splitting, and use the selected rho directly.
                                           rho.possible.values = seq(GRID.SIZE,MAX_RHO_TO_CONSIDER,GRID.SIZE), # vector of possible values of rho to consider.
                                           nr.cores = NR.CORES # for parallel computation 
                                           )

# The actual analysis:
Start.time = Sys.time()
CI.est.res = mcleod.estimate.CI(X = X, # successes
                                N = N, # nr. draws
                                CI_param = CI_param, # above parameter object
                                ratio_holdout = PARAM_RATIO_HOLDOUT, # percent of data for holdout
                                compute_P_values_over_grid = F, #This is a brute force computation of P-values over all q0 and p0. This is an option given to the user, but generally this is not needed for analysis.
                                compute_CI_curves = T, # compute CI curves using the algorithm of appendix B.6. "Confidence curves for the mixing distribution"
                                verbose = T) # print progress

End.time = Sys.time() # used for measuring time


# print confidence curves for the single analysis (basic plot, not shown in paper)
pdf(file = paste0(OUTPUT_MODE_DIRECTORY,'/','CI_curves.pdf'))
plot.mcleod.CI(mcleod.CI.obj = CI.est.res,
               X_axis_as_Prob = T,
               add_CI_curves_on_top_of_plot = F,title = LABEL)

if(TRUE_KNOWN){ # for the simulation example the true CDf of the mixing distribution is known and plotted as well
  lines(oracle_x,oracle_y,col = 'blue',lwd =1.5)  
}
dev.off()

# save result object to file. For the EFRON data, this is used in Figures_for_Paper_Submission.R
save(CI.est.res,file = paste0(OUTPUT_MODE_DIRECTORY,'/','CI_est_res.RData'),compress = F)


# Next is an analysis comparing out calibration approach to an alternative analysis
# Where a value of rho is fixed, and all data is used for the main analysis.
# This code section generates a plot comparing the confidence curves obtained
# using both methods (as well as the Bayesian estiamte of the CDF)
# for the simulation example, the true CDF is also plotted

if(SHOW_FIXED_RHO_ALTERNATIVES){
  # this is a list holding all analysis objects
  CI.est.res.fixed.rho.list = list()
  # these are the fixed values of rho to consider for analyses:
  fixed_rho_values = FIXED_RHO_VALUES_TO_CONSIDER
  for(i in 1:length(fixed_rho_values)){
    
    print(paste0('Solving for fixed rho = ',fixed_rho_values[i]))
    
    # parameter object, see comments on the various parameters in the above call for the function
    CI_param_rho_fixed = mcleod.CI.estimation.parameters(theta_vec = seq(-5,5,GRID.SIZE),
                                                         q_vec = seq(0.02,0.98,0.02),
                                                         do_serial = F,
                                                         prior_parameters = mcleod.prior.parameters(Beta.Heirarchical.Levels = LEVEL),
                                                         rho.estimation.perm = NR.PERM,nr.perms = NR.PERM,
                                                         alpha.CI = alpha.CI.value,
                                                         #this is the only parameter that changes, as we fix the value of rho in each iteration to a different candidate value for analysis
                                                         rho.set.value = fixed_rho_values[i],
                                                         nr.cores = NR.CORES)
    # Note: computation of permutation test statistics is time consuming. We can actually compute the CDFs from null samples for a single value of rho
    # and re-use them in different analyses with different values of rho.
    # permutation CDF estimates are transferred between analyses using the variable use_previous_permutation
    use_previous_permutation = NULL
    if(i>1){
      use_previous_permutation = CI.est.res.fixed.rho.list[[1]]
    }
    
    CI.est.res.fixed.rho.list[[i]] = mcleod.estimate.CI(X = X,
                                                        N = N,
                                                        CI_param = CI_param_rho_fixed,
                                                        ratio_holdout = PARAM_RATIO_HOLDOUT, # not used in practice because rho is fixed in CI_param_rho_fixed
                                                        compute_P_values_over_grid = F,
                                                        compute_CI_curves = T,
                                                        verbose = F,
                                                        Use_Existing_Permutations_From_Object = use_previous_permutation)  # pass permutations from previous object.
  }
  
  # output figures 6 and 7 in the appenfix, comparing the CI curves obtained with calibration of rho (same in each subfigure)
  # with the CI curves obtained when setting rho to different value (changes by subfigure)
  pdf(file = paste0(OUTPUT_MODE_DIRECTORY,'/','fixed_rho_comparisons.pdf'))
  par(mfrow=c(3,3))
  for(i in 1:length(fixed_rho_values)){ # iterate over rho values
    # print curves with calibration of rho
    plot.mcleod.CI(mcleod.CI.obj = CI.est.res,
                   X_axis_as_Prob = T,
                   add_CI_curves_on_top_of_plot = F,title = paste0('rho = ',fixed_rho_values[i]))
    
    # for the simulated example - plot the true CDF
    if(TRUE_KNOWN){
      lines(oracle_x,oracle_y,col = 'blue',lwd =1.5)  
    } 
    
    # plot the curves with fixed value of rho and no data split. This is the part that changes between subfigures
    plot.mcleod.CI(mcleod.CI.obj = CI.est.res.fixed.rho.list[[i]],
                   X_axis_as_Prob = T,point_estimate_color = NA,
                   add_CI_curves_on_top_of_plot = T,CI_curves_color = 'purple')  
  }
  dev.off()
  par(mfrow=c(1,1))
}

# save the entire workspace to file (in case we want to reload from this point later on)
save.image(file = paste0(OUTPUT_MODE_DIRECTORY,'/','workspace.RData'),compress = F)
