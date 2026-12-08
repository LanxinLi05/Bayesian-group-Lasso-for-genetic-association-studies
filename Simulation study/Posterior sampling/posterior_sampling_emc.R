library(mvtnorm)
library(MASS)
library(EMC)

# load geno data and tl #
load("geno_gp_info.RData")
load("tl_gamma0.RData")

######### load bgl function ########
# BGL func #
# from BGL method folder
source("bgl_model.R")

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

iters <- 20000
L <- length(templadder)

# for the 1st replication
ii <- 1
set.seed(1700+ii)
# starting value #
sta1 <- rep(0,2*G)

BGL <- with(BGLfunb_n(response = phenodata, designM = genodata_centered,
                      n = 1000, p = 3630, G = G, groupinfo = gp_info,
                      priors=c(2,1e-3,1,0.01,0.001,0.001), 
                      flipprob=0.01, theta_sigma_s=0.05,theta_rho_mat=theta_cor),
            evolMonteCarlo(nIters = iters,
                           temperLadder = templadder,
                           startingVals = sta1,
                           logTarDensFunc = logTarDensFunc,
                           MHPropNewFunc = MHPropNewFunc,
                           MHBlocks = list(pos,pos+1),
                           MHBlockNTimes = c(1,5),
                           moveProbsList = list(MH=0.4,RC=0.6),
                           moveNTimesList = list(MH=1,RC=floor(L/2),RE=L),
                           levelsSaveSampFor = seq_len(L),
                           saveFitness = T,
                           verboseLevel = 1))

lt_draws <- BGL$draws[,,L]


assign("BGL_sta1",BGL)
assign("lt_draws_sta1",lt_draws)


# GPIPs; burn-in=1:2000
gpips <- apply(lt_draws_sta1[2001:20000,pos],2,mean)

save(genodata_centered, gp_info, phenodata, lt_draws_sta1, file="pos_infer_info.RData")

