library(mvtnorm)
library(MASS)
library(EMC)

ii <- 1 # for the 1st replication
set.seed(1232+ii)

# load data #
load("pos_infer_info.RData")

######### load the mc function ########
# from BGL method folder
source("mc_beta_and_others.R")

G <- nrow(gp_info)

pos <- 1:(G*2)
pos_gamma <- pos[c(T,F)]
pos_theta <- pos[c(F,T)]

p_snps <- ncol(genodata_centered)

iters <- 20000

pos_sigma <- NULL
pos_beta <- matrix(Inf,ncol=p_snps,nrow=iters)
pos_lambda <- NULL
pos_pi <- matrix(2,ncol=G,nrow=iters)
for(i in 1:iters){
  pos <- pos_infer_func(response = phenodata, designM = genodata_centered,
                        n = 1000, p = p_snps, G = G, 
                        groupinfo = gp_info,
                        priors=c(2,1e-3,1,0.01,0.001,0.001),
                        draw=lt_draws_sta1[i,])
  pos_sigma <- c(pos_sigma,pos$pos_sigma_square)
  pos_beta[i,] <- pos$pos_beta_fin
  pos_lambda <- c(pos_lambda,pos$pos_lam_square)
  pos_pi[i,] <- pos$pos_pi_g
}



