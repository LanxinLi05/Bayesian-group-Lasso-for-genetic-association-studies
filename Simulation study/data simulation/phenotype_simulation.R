load("snps_simulation.RData")

###################### set association #############################
# select associated groups #
set.seed(3721)
asso_gp <- sort(sample(1:60,6))

# number of associated SNPs in each group #
n_snps_ingps <- rep(1,6)+rmultinom(1,6,gp_info$mg[asso_gp]/sum(gp_info$mg[asso_gp]))

# identify associated SNPs in each associated groups #
allelefrequncy <- function(data){apply(data,2,sum)/(dim(data)[1]*2) }
asso_snps_inreps <- matrix(0,ncol=10,nrow=12)
for (k in 1:10) { # for 10 replications
  asso_snps <- NULL
  for(i in 1:6){
    gp <- asso_gp[i]
    snps_index <- gp_info$col_start[gp]:gp_info$col_end[gp]
    # associated SNPs selection condition: MAF>0.2
    af <- allelefrequncy(genodata[,snps_index])
    snps_index_filter <- snps_index[-which(af<0.2|af>0.8)]
    asso_snps <- c(asso_snps,
                   sample(snps_index_filter,n_snps_ingps[i]))
  }
  asso_snps_inreps[,k] <- asso_snps
}


############## phenotype simulation, ef=3 ##############
# ii \in [1,...,10] for 10 replications
ii <- 1
set.seed(5501+ii)
asso_snps <- asso_snps_inreps[,ii]
# phenodata #
beta_simu <- 3
phenodata <- genodata_centered[,asso_snps]%*%rep(beta_simu,length(asso_snps))+rnorm(1e3)
phenodata <- scale(phenodata)
####################

save(phenodata,genodata,genodata_centered,gp_info,asso_snps_inreps,file="geno_gp_info.RData")


