#' @description
#' `factor_rescale_mean_unit_variance()` rescales the mean factor variances across groups to 1
#' 
#' INPUT
#' @param lambda The initial loading matrix 
#' @param phi The initial factor covariance matrix 
#' @param beta The initial structural relation matrix 
#' 
#' OUTPUT 
#' @returns `factor_rescale_mean_unit_variance()` returns a list of rescaled matrices: 
#'  * `$lambda`: The rescaled loading matrix  
#'  * `$phi`: The rescaled factor covariance matrix 
#'  * `$beta`: The rescaled structural relation matrix 

factor_rescale_mean_unit_variance <- function(lambda, phi, beta){
  
  G <- dim(lambda)[3]              # number of groups 
  Q <- ncol(lambda)                # number of factors 
  P <- nrow(lambda)                # number of items 
  ov.ind.names <- rownames(lambda) # names of the indicators
  lv.names <- colnames(lambda)     # names of the latent variables  
  
  # ---------------------------------------------------------------------------------
  # 1. Rescale the factor covariance matrix so that the mean factor variances are  1 
  # ---------------------------------------------------------------------------------
  
  # define the rescaling constant 'c_q' per factor as the mean factor standard deviation over groups  
  mean.phi <- apply(phi, c(1,2), mean)
  c_q <- sqrt(diag(mean.phi))
  
  # create a diagonal matrix C with 'c_q' on the diagonal 
  C <- diag(c_q)
  
  # rescale factor (co)variances using 'C'
  phi.rescaled <- array(0, dim = c(Q,Q,G))
  for(g in 1:G){
    phi.rescaled[,,g] <- solve(C) %*% phi[,,g] %*% solve(C)
  }
  
  # ----------------------------------------------------------------------------
  # 2. Adjust the loadings  
  # ----------------------------------------------------------------------------
  
  lambda.rescaled <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names, lv.names))
  for(g in 1:G){
    lambda.rescaled[,,g] <- lambda[,,g] %*% C
  }
  
  # ----------------------------------------------------------------
  # 3. Adjust the structural relations 
  # ----------------------------------------------------------------
  
  beta.rescaled <- array(0, dim = c(Q,Q,G))
  for(g in 1:G){
    beta.rescaled[,,g] <- solve(C) %*% beta[,,g] %*% C
  }
  
  return(list(lambda = lambda.rescaled, phi = phi.rescaled, beta = beta.rescaled))
}




