#' @description
#' `factor_rescale_marker_variable()` rescales the MG-EFA (and MG-CFA) solution by fixing the marker variable loadings to one
#' 
#' INPUT
#' @param lambda.true The true loading matrix
#' @param lambda.est The estimated loading matrix 
#' @param phi.est The estimated factor covariance matrix 
#' @param beta.est The estimated structural relation matrix 
#' 
#' OUTPUT 
#' @returns `factor_rescale_marker_variable()` returns a list of rescaled matrices: 
#'  * `$lambda`: The rescaled loading matrix  
#'  * `$phi`: The rescaled factor covariance matrix 
#'  * `$beta`: The rescaled structural relation matrix 

factor_rescale_marker_variable <- function(lambda.true, lambda.est, phi.est, beta.est){
  
  G <- dim(lambda.true)[3]               # number of groups 
  Q <- ncol(lambda.true)                 # number of factors
  P <- nrow(lambda.true)                 # number of items
  ov.ind.names <- rownames(lambda.true)  # names of items 
  lv.names <- colnames(lambda.true)      # names of latent variables
  
  # ----------------------------------------------------------------------------
  # 1. Rescale estimated loadings until the marker variable loadings are 1 
  # ----------------------------------------------------------------------------
  
  # for each factor and group, identify the position of the marker variable 
  marker.idx <- array(0, dim = c(Q,G))
  for(g in 1:G){
    for(q in 1:Q){
      marker.idx[q,g] <- which(lambda.true[,q,g] == 1)
    }
  }
  
  # per group, create a diagonal matrix D with the inverse estimated marker variable loadings as rescaling constants on the diagonal
  scale <- array(0, dim = c(Q,G))
  D <- array(0, dim = c(Q,Q,G)) 
  for(g in 1:G){
    for(q in 1:Q){
      scale[q, g] <- lambda.est[marker.idx[q,g],q,g]
    }
    diag(D[,,g]) <- 1/scale[,g]
  }
  
  # rescale loadings 
  lambda.rescaled <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names, lv.names))
  for(g in 1:G){
    lambda.rescaled[,,g] <- lambda.est[,,g] %*% D[,,g]
  }

  # ----------------------------------------------------------------
  # 2. Adjust the estimated factor (co-)variances 
  # ----------------------------------------------------------------
  
  phi.rescaled <- array(0, dim = c(Q,Q,G), dimnames = list(lv.names, lv.names))
  for (g in 1:G) {
    phi.rescaled[,,g] <- solve(D[,,g]) %*% phi.est[,,g] %*% solve(D[,,g])
  }
  
  # ----------------------------------------------------------------
  # 3. Adjust the estimated structural relations 
  # ----------------------------------------------------------------
  
  beta.rescaled <- array(0, dim = c(Q,Q,G))
  for(g in 1:G){
    beta.rescaled[,,g] <- solve(D[,,g]) %*% beta.est[,,g] %*% D[,,g]
  }
  
  return(list(lambda = lambda.rescaled, phi = phi.rescaled, beta = beta.rescaled))
}




