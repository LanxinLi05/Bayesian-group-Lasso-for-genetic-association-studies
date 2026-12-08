# BGL func #
BGLfunb_n <- function (response, designM, n, p, G, groupinfo, priors, flipprob, theta_sigma_s,theta_rho_mat) 
{
  mg <- groupinfo$mg
  col_start <- groupinfo$col_start
  col_end <- groupinfo$col_end
  pi_a <- priors[1] 
  nu_1 <- priors[2]
  pi_g <- 1-(1-nu_1)^mg
  h_mg <- (1-pi_g)/pi_g
  h_mg_min <- min(h_mg)
  #if (h_mg_min < 1e-5 ){
  #  stop(paste("the value of nu_1 is to large, please try a smaller one."))
  #}
  r <- priors[3] 
  omega <- priors[4] 
  alpha <- priors[5] 
  eta <- priors[6] 
  logTarDensFunc <- function(draw, ...) {
    indvar <- draw[c(TRUE,FALSE)]
    theta <- draw[c(FALSE,TRUE)]
    if (sum(indvar) == 0) {
      cal1 <- sum(theta)
      cal2 <- G*lgamma(pi_a) + sum(lgamma(pi_a*h_mg+1))
      cal3 <- -((p + G)/2 + r) * log(omega + sum((mg+1)*exp(theta))/2)
      cal4 <- sum((mg - 1)/2 * theta)
      cal5 <- -(alpha + n/2) * log(eta + 0.5 * (t(response) %*% response))
      logdens <- cal1 + cal2 + cal3 + cal4 + cal5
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
      cal1 <- sum(theta)
      cal2 <- sum(lgamma(pi_a+indvar))+sum(lgamma(pi_a*h_mg+1-indvar))
      cal3 <- -((p + G)/2 + r) * log(omega + sum((mg+1)*exp(theta))/2)
      cal4 <- sum((mg - 1)/2 * theta) - sum(mz/2 * thetaz)
      t_designMz <- t(designMz)
      inver_Sigmaz <- t_designMz %*% designMz + inverDz
      #save(indvar,theta,file="error_trace.RData")
      chol_inver_Sigmaz <- chol(inver_Sigmaz)
      Sigmaz <- chol2inv(chol_inver_Sigmaz)
      Muz <- Sigmaz %*% t_designMz %*% response
      cal <- 0.5 * (t(response) %*% response - t(Muz) %*% t_designMz %*% response)
      diag_chol_inver_Sigmaz <- diag(chol_inver_Sigmaz)
      if(any(diag_chol_inver_Sigmaz <= 0)){
        save(indvar,theta,inver_Sigmaz,Sigmaz,diag_chol_inver_Sigmaz,eta,cal,
             file="error_diag_chol_inver_Sigmaz.RData")
        stop(paste("Diagonal elements in chol_inver_Sigmaz are not all positive"))
      }
      if(cal < 0){
        save(indvar,theta,inver_Sigmaz,Sigmaz,diag_chol_inver_Sigmaz,eta,cal,
             file="cal_less_0.RData")
        cal <- 0
        #print(paste("Warning: (t(Y)Y-t(mu_gamma)t(X_gamma)Y) is negative"))
        warning("(t(Y)Y-t(mu_gamma)t(X_gamma)Y) is negative")
      } # numerical issue as cal cannot be negative theoretically
      cal5 <- -sum(log(diag_chol_inver_Sigmaz)) - (alpha + n/2) * log(eta + cal)
      logdens <- cal1 + cal2 + cal3 + cal4 + cal5
    }
    logdens
  }
  MHPropNewFunc <- function(temperature, block, currentDraw, 
                            ...) {
    Newprop <- currentDraw
    pos <- 1:(2*G)
    pos_b1 <- pos[c(TRUE,FALSE)]
    pos_b2 <- pos[c(FALSE,TRUE)]
    if (block == 1) {
      flipprob <- flipprob * (temperature^(1/3))
      for (i in pos_b1) {
        if (currentDraw[i] == 0) {
          Newprop[i] <- rbinom(1, 1, flipprob)
        }else{
          Newprop[i] <- rbinom(1, 1, 1 - flipprob)
        }
      }
    }
    if (block == 2) {
      sigma_s = theta_sigma_s * temperature
      if(G>1){
        nor_cov = sigma_s*theta_rho_mat
        library(mvtnorm)
        Newprop[pos_b2] <- rmvnorm(1,mean = currentDraw[pos_b2], sigma = nor_cov)
      }else{
        Newprop[pos_b2] <- rnorm(1,mean = currentDraw[pos_b2], sd=sqrt(sigma_s))
      }
    }
    Newprop
  }
  list(logTarDensFunc = logTarDensFunc, MHPropNewFunc = MHPropNewFunc)
}


