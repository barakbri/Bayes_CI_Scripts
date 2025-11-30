# Script 3:
# This script is used for generating data, figures and numerical results for Examples 2.1 and 3.1 in the manuscript.
# Example 2.1 - Lines 10 to 140 reproduce Example 2.1. This example demonstrates the construction of CIs for both the noiseless and noist cases.
# This part of the script is borken down into five subsection, each referencing specific lines in the manuscript (under Example 2.1)
# explaining the computation under the binomial mixture model.

# Example 3.1 -  Lines 141 and beyond reproduce Example 3.1,  computing the significance level for several values of rho.
# Different parts of the scripts reference the different part of the example.

# See additional comments in the Readme.txt on how to install the mcleod package and other prerequisites
# The plots and numerical examples in this script are specific to the numerical examples of the paper.
# For end-user documentation of out suggested procedure see examples for the functions
# - mcleod.estimate.CI(...) - estimate Confidence Curves (also has examples on how to plot curves)
# - mcleod.estimate.CI.single.q(...) - estimate CI for a single value of Q
# - mcleod.estimate.CI.single.theta(...) - estimate CI for a single value of theta
# - examples available under the documentation of each function, and in the package vignette.

logit		<- function(p) log(p/(1-p))
inv.logit	<- function(theta)	exp(theta) / (1+exp(theta))

#####################################################

#	Example 2.1 in manuscript
	
#####################################################

m	<- 20 # number of draws per sample
K	<- 80 # number of samples

# generate data:
set.seed(0)

p.tilde	<- seq(0.99,0.01,length = 99)

p.smp	<- rbeta(K,2,2)
X.smp	<- rbinom(K,m,p.smp)
p.hat	<- X.smp / m



# 0. Plot the sampled deviates from the mixing distribution compared with the Phat's
# This generates Figure 2 in the manuscript
#pdf("~/Dropbox/Bayes CI/jcgs application/exa_plt1.pdf")
par(mfcol=c(1,1))
plot(seq(0,1,length = 1000),pbeta(seq(0,1,length = 1000),2,2),ylim = c(0,1),xlim = c(0,1),type = "l",lwd = 3,col=2,lty = 2,ylab = "CDF",xlab = "Success probability")
lines(ecdf(p.smp),col=3,pch=4)
lines(ecdf(p.hat),col=4,pch=19)
abline(h = 0.40,col=1, lty = 1,lwd = 0.5)
#abline(v = qbeta(0.40,2,2),col=1, lty = 1, lwd = 0.5)

legend(0.15,0.8,c("Beta(2,2)  CDF", "P emp. CDF", expression(paste(hat(P)," emp. CDF"))),lty = c(2,1,1),pch = c(NA, 4,19),col= c(2,3,4),lwd = 2)

#	1. Example 2.1 - Construct right side of 0.95 CI for the 0.40 quantile pf the mixing distribution for the no-noise case
# See description for the computation in the manuscript, starting with the words "We apply Algorithm 2.1..."

rej.vec	<- rep(NA,99)

for(i in 1:99)		rej.vec[i]	<- sum(p.smp <= p.tilde[i]) >  qbinom(0.95,K,0.40)

(acc.ind	<- match(F,rej.vec))

p.tilde[acc.ind-1]	# right side of 95% CI

sum(p.smp <= p.tilde[acc.ind-1]) 

#abline(h = qbinom(0.95,K,0.40)/80, col = 3,lty = 2)
#abline(v = p.tilde[acc.ind-1], col = 3,lty = 2)

qbinom(0.95,K,0.4) / 80

#	2. Example 2.1 continued - Construct right side of 0.95 CI for the 0.40 quantile pf the mixing distribution for the NOISY  case
# See description for the computation in the manuscript, starting with the words "Now we assume that we only get to observe..." (second part of Example 2.1)

gamma.0	<- 0.4 + 0.6 * pbinom(m*p.tilde,m,p.tilde)

rej.vec	<- rep(NA,99)

for(i in 1:99)		rej.vec[i]	<- sum(p.hat <= p.tilde[i]) >  qbinom(0.95,K,gamma.0[i])

(acc.ind	<- match(F,rej.vec))

p.tilde[acc.ind]	

p.tilde[acc.ind-1]	# right side of 95% CI
gamma.0[acc.ind-1]					
qbinom(0.95,K,gamma.0[acc.ind-1])
sum(p.hat <= p.tilde[acc.ind - 1])

#abline(h = qbinom(0.95,K,gamma.0[acc.ind-1])/80, col = 4,lty = 2)
#abline(v = p.tilde[acc.ind-1], col = 4,lty = 2)
# dev.off()

#	3. Example 2.1 continued - Construct right side of 0.95 CI for the 0.40 quantile pf the mixing distribution for the NOISY  case with rho = 0.5
# See description in the manuscript, in the last part of Example 2.1, starting with the words "Setting rho = 0.5"

rho			<- 0.5
p.star 		<- inv.logit(logit(p.tilde) + rho)
gamma.0	<- 0.4 + 0.6 * pbinom(m*p.tilde,m,p.star)

rej.vec	<- rep(NA,99)
for(i in 1:99)		rej.vec[i]	<- sum(p.hat <= p.tilde[i]) >  qbinom(0.95,K,gamma.0[i])

(acc.ind	<- match(F,rej.vec))
p.tilde[acc.ind-1]

gamma.0[acc.ind-1]
qbinom(0.95,K,gamma.0[acc.ind-1])
sum(p.hat <= p.tilde[acc.ind-1])	

p.star[acc.ind-1]			 	# right side of 95% CI


#	3a. Construct right side of 0.95 CI for the 0.40 quantile pf the mixing distribution for the NOISY  case with rho = 0.1

rho			<- 0.1
p.star 		<- inv.logit(logit(p.tilde) + rho)
gamma.0	<- 0.4 + 0.6 * pbinom(m*p.tilde,m,p.star)


rej.vec	<- rep(NA,99)

for(i in 1:99)		rej.vec[i]	<- sum(p.hat <= p.tilde[i]) >  qbinom(0.95,K,gamma.0[i])

(acc.ind	<- match(F,rej.vec))
p.tilde[acc.ind]	
p.tilde[acc.ind-1]	
p.star[acc.ind-1]			 	# right side of 95% CI




#	3b. Construct right side of 0.95 CI for the 0.40 quantile pf the mixing distribution for the NOISY  case with rho = 1

rho			<- 1
p.star 		<- inv.logit(logit(p.tilde) + rho)
gamma.0	<- 0.4 + 0.6 * pbinom(m*p.tilde,m,p.star)


rej.vec	<- rep(NA,99)

for(i in 1:99)		rej.vec[i]	<- sum(p.hat <= p.tilde[i]) >  qbinom(0.95,K,gamma.0[i])

(acc.ind	<- match(F,rej.vec))
p.tilde[acc.ind]	
p.tilde[acc.ind-1]	
p.star[acc.ind-1]			 	# right side of 95% CI
	



#####################################################

#	Example 3.1 in manuscript
	
#####################################################


library(mcleod)
 
#Function for retreiving the posterior CDF.
# Returns a list with three entries:
# 1- the 0.025,0.5,0.975 quantiles of the posterior CDF, across the points aj
# 2- p.vec = the inverse log odds of aj's
# 3- a vector of the posterior mean probabilities of the mixing distribution to be smaller than q0 (default value 0.4) , across the different values of aj.

comp.hBeta.CDF <- function(x.vec,n.vec, hBeta.levels = 8,a.0 = 1,q.0 = 0.40)
{
	
	alpha_L = matrix(NA,nrow = hBeta.levels,ncol = 2^(hBeta.levels-1)) # hyper-parameter matrices 
	alpha_U = matrix(NA,nrow = hBeta.levels,ncol = 2^(hBeta.levels-1))

	for(l in 1:hBeta.levels){
 	 	for(k in 1:2^(l-1)){
   			alpha_L[l,k] = a.0
   		 	alpha_U[l,k] = a.0
  		}
	}

	mcleod_res = mcleod(x.vec,n.vec,
                    a.limits = c(-5,5),
                    exact.numeric.integration = T,
                    prior_param = mcleod.prior.parameters(prior.type = MCLEOD.PRIOR.TYPE.BETA.HEIRARCHICAL,
                                                          Beta.Heirarchical.Levels = hBeta.levels,
                                                          Prior_Hyper_Parameters_BetaH_L = alpha_L,
                                                          Prior_Hyper_Parameters_BetaH_U = alpha_U),
                    computational_parameters = mcleod.computational.parameters(nr.gibbs = 1500,
                                                                               nr.gibbs.burnin = 500))

    cumsum_pi = t(apply(t(mcleod_res$additional$original_stat_res$pi_smp)[-(1:mcleod_res$parameters_list$nr.gibbs.burnin),],1,cumsum))
    cumsum_pi = cbind(rep(0,nrow(cumsum_pi)),cumsum_pi)
  
    p.vec     		<- inv.logit(mcleod_res[[1]][[1]])
    quant.CDF 		<- apply(cumsum_pi,2,quantile,c(0.025,0.50,0.975))
    pr.gt.q.tilde	<- apply(q.0 <= cumsum_pi,2,mean)
    
    return(list(quant.CDF,p.vec,pr.gt.q.tilde))
}


#	1. Deconvolution plot for Beta(2,2) sample
# This part generates Figure 3.

n.vec 	<- rep(m,K) 
set.seed(0)
aa1    <- comp.hBeta.CDF(X.smp,n.vec,hBeta.levels = 8,a.0 = 1)

#pdf("~/Dropbox/Bayes CI/jcgs application/exa_plt1a.pdf")
par(mfcol=c(1,2))

#plot(seq(0,1,length = 1000),pbeta(seq(0,1,length = 1000),2,2),ylim = c(0,1),xlim = c(0,1),type = "l",lwd = 2,col=2,ylab = "CDF",xlab = "Success probability")
plot(seq(0,1,length = 1000),pbeta(seq(0,1,length = 1000),2,2),ylim = c(0,1),xlim = c(0,1),type = "l",lwd = 3,col=2,lty = 2,ylab = "CDF",xlab = "Success probability")

lines(ecdf(p.hat),col=4,pch=19)

lines(aa1[[2]],aa1[[1]][2,],col=1,pch = 3,lwd = 2)
#lines(aa1[[2]],aa1[[1]][3,],col=1,lwd = 0.5)
#abline(v = 0.668,lty = 1 , lwd = 0.5)
abline(h = 0.40, lty = 1, lwd = 0.5)
segments(c(0.668),c(0.4),c(0.668),c(1),col = 1, lwd  = 0.5,lty = 1)

legend(0.4,0.2,c("Beta(2,2)  CDF",  expression(paste(hat(P)," emp. CDF")),"hBayes CDF est."),lty = c(2,1,1),pch = c(NA,19, NA),col= c(2,4,1),lwd = 2,cex = 0.7)



set.seed(0)
wc.p	<- sample(c(0,0.668),K,replace = T,prob = c(0.40,0.60))
wc.x	<- rbinom(K,m,wc.p)
aa    <- comp.hBeta.CDF(wc.x,n.vec,hBeta.levels = 8,a.0 = 1)


plot(aa[[2]],aa[[1]][2,],col=1,type = "l",pch = 1, lwd = 3, ylab = "CDF",xlab = "Success probability")
#lines(aa[[2]],aa[[1]][1,],col=1)
#lines(aa[[2]],aa[[1]][3,],col=1)

segments(c(0.668),c(0.4),c(0.668),c(1),col = 1, lwd  = 0.5,lty = 1)
#abline(v = 0.668,lty = 1,lwd = 0.5)
lines(ecdf(wc.x / m),xlim = c(0,1),lwd = 2,col=4,ylab = "CDF",xlab = "Success probability")
abline(h = 0.40, lty = 1, col = 1,lwd = 0.5)
segments(c(0,0.668),c(0.4,1),c(0.668,1),c(0.4,1),col = 2, lwd  = 3,lty = 2)

legend(0.2,0.2,c(expression(paste(tilde(pi)^"min","(p;0.4,0.668) CDF")),  
                 expression(paste(hat(P)," emp. CDF")),"hBayes CDF est."),lty = c(2,1,1),pch = c(NA,19, NA),col= c(2,4,1),lwd = 2,cex = 0.7)


# dev.off()


aa[[2]][146]
aa[[1]][,146]

# 2. Assess significance of null hypothesis with q_0 = 0.40 and p_0 = 0.668
# This part computes the test statistics and P-values for the part of example 3 starting with the words "with observed test statistic value"
wc.stat.smp <- array(dim = c(1000,257))

set.seed(0)
for(i in 1:1000)
{
  print(i)
  wc.p	<- sample(c(0,0.668),K,replace = T,prob = c(0.40,0.60))
  wc.x	<- rbinom(K,m,wc.p)
  wc.stat.smp[i,] <- comp.hBeta.CDF(wc.x,n.vec,hBeta.levels = 8,a.0 = 1)[[1]][2,]
}


# Assess p-value for rho = 0 -- we evaluate test stat at a_{146} = 0.669

logit(0.668)
aa[[2]][146]
logit(0.668) - logit(aa[[2]][146])

aa1[[1]][,146]

summary(wc.stat.smp[,146])
sum(aa1[[1]][2,146] <  wc.stat.smp[,146])


# Assess p-value for rho \approx  0.50 -- we evaluate test stat at a_{146} = 0.669

logit(0.668) - 0.50

133*10/256 - 5

aa[[2]][134]
logit(0.668) - logit(aa[[2]][134])

aa1[[1]][,134]

summary(wc.stat.smp[,134])
sum(aa1[[1]][2,134] <  wc.stat.smp[,134])





# 3. Use mcleod package to construct left-tailed CI for the 0.40 quantile
# see description in the manuscript, under Example 3.1, starting with the words "The results of the previous paragraph suggest..."

result_list = list()
K<- 80
m=20
theta_vec = seq(-5,5,10/256)
rho_vec = c(0,0.1,0.2,0.5,NA)
rho_label = c('rho = 0','rho = 0.1','rho = 0.2','rho = 0.5','data adaptive rho')
nr_cores = parallel::detectCores(logical = T)
for(i in 1:length(rho_vec)){
  print(rho_label[i])
  start = Sys.time()
  set.seed(0)
  CI.res = mcleod.estimate.CI.single.q(X = X.smp, N = rep(m,K),
                                       q = 0.4,
                                       CI_param = mcleod.CI.estimation.parameters(theta_vec = theta_vec,
                                                                                  alpha.CI = 0.9,rho.set.value = rho_vec[i],
                                                                                  prior_parameters = mcleod.prior.parameters(Beta.Heirarchical.Levels = 8),
                                                                                  comp_parameters = mcleod.computational.parameters(nr.gibbs = 1500,nr.gibbs.burnin = 500),
                                                                                  nr.cores = nr_cores),
                                       verbose = T)
  end = Sys.time()
  print(end-start)
  result_list[[i]] = inv.logit(CI.res)
}
names(result_list) = rho_label
result_list



