library(mvtnorm)
library(MASS)
library(EMC)

###### data ######
load("geno_gp_info.RData")


######### load bgl function ########
# BGL func #
# from BGL method folder
source("bgl_model.R")

# change EMC functions #
myISObj <- function (statVals, lWeights, verboseLevel = 0, kern = kernelBartlett, 
                     lagCapProp = 0.9, eps = 0, useAdjustedWeight = FALSE, isMonotone = FALSE) 
{
  nn <- length(statVals)
  lWeights <- lWeights-max(lWeights)
  weights <- exp(lWeights)
  weights <- weights/sum(weights)
  CC <- mean(weights)
  vals <- statVals * weights
  CVSqWeights <- var(weights)/CC^2
  cat("myIS=",mean(vals)/CC,nn/(1 + CVSqWeights),EMC:::MCObj(vals)$var/CC^2,"\n")
  list(est = mean(vals)/CC, var = EMC:::MCObj(vals)$var/CC^2, ESS = nn/(1 + CVSqWeights), CVSqWeights = CVSqWeights)
}
assignInNamespace("ISObj", myISObj, ns="EMC")

# calculate the correlation matrix of the prior of theta #
r <- 1
w <- 0.01
lambda_2 <- rgamma(1e4,r,w)
m <- (gp_info$mg+1)/2
tau_2 <- NULL
for(j in 1:length(m)){
  tau_2 <- cbind(tau_2,rgamma(lambda_2, m[j], m[j]*lambda_2))
  theta <- log(tau_2)
}
theta_cor <- cor(theta)

G <- nrow(gp_info)
pos <- 1:(2*G)
pos <- pos[c(T,F)]

maxt <- 10
########## Final Templadder #########
placeTemp <- with(BGLfunb_n(response=phenodata, designM=genodata_centered, 
                            n=1000, p=3630, G=G, groupinfo=gp_info, 
                            priors=c(2,0.001,1,0.01,1e-3,1e-3), 
                            flipprob=0.05, theta_sigma_s=0.1,theta_rho_mat=theta_cor),
                  placeTempers(nIters = 20000,
                               acceptRatioLimits = c(0.3,0.6),
                               ladderLenMax = 30,
                               temperLimits = c(1,maxt),
                               ladderLen = 15,
                               scheme = 'exponential',
                               schemeParam = 1.5, 
                               startingVals = rep(0,2*G),
                               logTarDensFunc = logTarDensFunc,
                               MHPropNewFunc = MHPropNewFunc,
                               MHBlocks = list(pos,pos+1),
                               MHBlockNTimes = c(1,5),
                               levelsSaveSampFor = seq_len(15),
                               verboseLevel = 1))

save(placeTemp,file="placetl.RData")

