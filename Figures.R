# Script 2:
# Script is run after running Analyses.R,
# in order to run produce the figure in the intro.
# See additional comments in the Readme.txt on how to install the mcleod package

# Efron Supplementary - Graphs to produce: Scores for candidate rhos for both solutions
load('~/Bayesian_CI_results/Efron_data_analysis/CI_est_res.RData')

# load both the data and Efron's code:
library(deconvolveR)

# compute the ecdf of phat's
phat_surg = deconvolveR::surg[,2]/deconvolveR::surg[,1]
ECDF_phat_surg = ecdf(phat_surg )

#two lines taken from deconvolveR vignette:
tau <- seq(from = 0.01, to = 0.99, by = 0.01)
deconv_model <- deconv(tau = tau, X = surg, family = "Binomial", c0 = 1)


# generate plot
pdf(file = '~/Bayesian_CI_results/Intro_Plot_w_legend.pdf',width = 8,height = 6)
mcleod::plot.mcleod.CI(CI.est.res,point_estimate_color = 'black',CI_curves_color = 'black',override_xlab = 'Malignant Satellite Node Probability',type = 'b',lwd=2,lwd_CI_curves = 2,lty_CI_curves = 2)
lines(seq(0,1,by = 0.05),ECDF_phat_surg(seq(0,1,by = 0.05)),col = 'blue',type = 'b',lwd=2,pch=6,cex = 0.8)
lines(deconv_model$stats[seq(1,99,5),1],deconv_model$stats[seq(1,99,5),4],col = 'red',type = 'b',lwd=2,pch=4,cex = 0.8)
legend(x = 0.5,y=0.4,legend = c(expression("ECDF for " * hat(P)[k]),
                                'Efron (2016)',
                                'Bayes CDF estimate',
                                'Bayes Confidence Curves'),
       col = c('blue','red','black','black'),
       lty = c(1,1,1,2),
       pch = c(6,4,20,NA),lwd = 2,cex = c(0.8,0.8,0.8,0.8))
dev.off()

# in order to quantify the "jump" at the p=0:
CI.est.res$computed_curves$q_star_LE
CI.est.res$computed_curves$q_star_GE


