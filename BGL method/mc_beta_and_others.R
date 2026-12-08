pos_infer_func <- function (response, designM, n, p, G, groupinfo, priors, draw){
  library(invgamma)
  library(mvtnorm)
  mg <- groupinfo$mg
  col_start <- groupinfo$col_start
  col_end <- groupinfo$col_end
  pi_a <- priors[1] 
  nu_1 <- priors[2]
  pi_g <- 1-(1-nu_1)^mg
  h_mg <- (1-pi_g)/pi_g
  h_mg_min <- min(h_mg)
  if (h_mg_min < 1e-5 ){
    stop(paste("the value of nu_1 is to large, please try a smaller one."))
  }
  r <- priors[3] 
  omega <- priors[4] 
  alpha <- priors[5] 
  eta <- priors[6]
  indvar <- draw[c(TRUE,FALSE)]
  theta <- draw[c(FALSE,TRUE)]
  if (sum(indvar) == 0) {
    # beta and sigma posteriors
    alpha_up <- alpha+n/2
    eta_up <- eta+(t(response) %*% response)/2
    pos_sigma_square <- rinvgamma(1,alpha_up,eta_up)
    pos_beta_fin <- numeric(p)
  }else{
    z <- NULL
    designMz <- NULL
    z <- which(indvar == 1)
    col_start_z <- col_start[z]
    col_end_z <- col_end[z]
    col_info <- NULL
    n_z <- length(z)
    for(i in 1:n_z){
      col_info <- c(col_info,col_start_z[i]:col_end_z[i])
    }
    designMz <- designM[,col_info]
    mz <- mg[z]
    thetaz <- theta[z]
    dz <- NULL
    for (i in 1:n_z) {
      dz <- c(dz, rep(exp(thetaz[i]), mz[i]))
    }
    dz <- as.numeric(dz)
    #Dz <- dz * diag(length(dz))
    inver_dz <- 1/dz
    inverDz <- inver_dz * diag(length(dz))
    inver_Sigmaz <- t(designMz) %*% designMz + inverDz
    chol_inver_Sigmaz <- chol(inver_Sigmaz)
    Sigmaz <- chol2inv(chol_inver_Sigmaz)
    Muz <- Sigmaz %*% t(designMz) %*% response
    # beta and sigma posteriors #
    alpha_up <- alpha+n/2
    eta_up <- eta+(t(response) %*% response - t(Muz) %*% inver_Sigmaz %*% Muz)/2
    pos_sigma_square <- rinvgamma(1,alpha_up,eta_up)
    pos_beta <- rmvnorm(1,mean=Muz,sigma=(pos_sigma_square*Sigmaz))
    pos_beta_fin <- numeric(p)
    pos_beta_fin[col_info] <- pos_beta
  }
  pos_lam_square <- rgamma(1,shape = ((p+G)/2+r),rate = (sum((mg+1)*exp(theta))/2+omega))
  pos_pi_g <- numeric(G)
  for(i in 1:G){pos_pi_g[i] <- rbeta(1,shape1 = (pi_a+indvar[i]),
                                     shape2 = (pi_a*h_mg[i]-indvar[i]+1))}
  list("pos_sigma_square" = pos_sigma_square,"pos_beta_fin" = pos_beta_fin,
       "pos_lam_square" = pos_lam_square, "pos_pi_g" = pos_pi_g)
}
