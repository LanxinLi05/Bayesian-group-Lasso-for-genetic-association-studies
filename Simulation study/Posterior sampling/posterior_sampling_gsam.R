library(mvtnorm)
library(MASS)
library(EMC)


# load geno data and tl #
load("geno_gp_info.RData")
load("tl_gamma0.RData")

######### load functions ########
# from BGL method folder
source("bgl_model.R")
source("gsam_split_function.R")


iters <- 20000
L <- length(templadder)
ii <- 1 # 1st replication

# data split into 60 #
nu_0 <- 1e-3
n_spilt <- 60
geno_splits <- snp_split(3630,gp_info,n_spilt)

lt_draws_comb <- NULL
for(k in 1:n_spilt){
  # genodata #
  sub_cols <- geno_splits$snp_start[k]:geno_splits$snp_end[k]
  genodata_used <- genodata_centered[,sub_cols]
  
  # gp_info
  sub_g <- geno_splits$group_start[k]:geno_splits$group_end[k]
  gp_info_used <- data.frame(cbind(1:geno_splits$n_groups[k],
                                   gp_info$mg[sub_g]))
  colnames(gp_info_used) <- c("gp_index","mg")
  gp_info_used$"col_start" <- c(1,cumsum(gp_info_used$mg)[-geno_splits$n_groups[k]]+1)
  gp_info_used$"col_end" <- cumsum(gp_info_used$mg)
  
  assign(paste("genodata_sub",k,sep=""),genodata_used)
  assign(paste("gp_info_sub",k,sep=""),gp_info_used)
  
  #################

  set.seed(1410+(ii*k))
  # EMC #
  # calculate the correlation matrix of the prior of theta #
  r <- 1
  w <- 0.01
  lambda_2 <- rgamma(1e4,r,w)
  m <- (gp_info_used$mg+1)/2
  tau_2 <- NULL
  for(j in 1:length(m)){
    tau_2 <- cbind(tau_2,rgamma(lambda_2, m[j], m[j]*lambda_2))
    theta <- log(tau_2)
  }
  theta_cor <- cor(theta)
  
  G <- nrow(gp_info_used)
  pos <- 1:(2*G)
  pos <- pos[c(T,F)]
  
  
  # sta 1 #
  sta1 <- rep(0,2*G)
  
  BGL <- with(BGLfunb_n(response = phenodata, designM = genodata_used,
                        n = 1000, p = ncol(genodata_used), G = G, groupinfo = gp_info_used,
                        priors=c(2,nu_0,1,0.01,0.001,0.001), 
                        flipprob=0.3, theta_sigma_s=0.5,theta_rho_mat=theta_cor),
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
  
  lt_draws_comb <- cbind(lt_draws_comb,lt_draws[,-(2*G+1)])
  
  assign(paste("BGL_sta1_sub",k,sep=""),BGL)
  assign(paste("lt_draws_sta1_sub",k,sep=""),lt_draws)
  
  rm(BGL,lt_draws)
}

assign(paste("lt_draws_comb_sta",1,sep=""),lt_draws_comb)

# GPIPs; burn-in=1:2000
G <- nrow(gp_info)
pos_comb <- 1:(2*G)
pos_comb <- pos[c(T,F)]
gpips <- apply(lt_draws_comb_sta1[2001:20000,pos_comb],2,mean)



