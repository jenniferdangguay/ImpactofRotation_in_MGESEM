#' @description
#' `factor_reorder()` reorders the factors of the MG-EFA-based methods using the permutation with the best recovery of loadings
#' 
#' INPUT
#' @param lambda.true The true loading matrix 
#' @param lambda.est The estimated loading matrix 
#' @param phi.est The estimated factor covariance matrix 
#' @param noninv.lambda The non-invariant loading matrix based on hypothesis testing for loading differences, with elements `"noninv` for non-invariant loadings and 0 otherwise. Note that this is only relevant for MG-A and MG-FR. 
#'
#' OUPUT
#' @returns `factor_reorder()` returns a list of rescaled parameters:
#'    *`$factor.reordered`: TRUE indicates that the factors have been reordered
#'    *`$lambda`: The rescaled loading matrix
#'    *`$phi`: The rescaled factor covariance matrix
#'    *`$noninv.lambda`: The rescaled non-invariant matrix. Note that this is only printed for MG-A and MG-FR. 

library(gtools) # version 3.9.5, for generating all permutations of the factors 

factor_reorder <- function(lambda.true, lambda.est, phi.est, noninv.lambda = NULL){
  
  G <- dim(lambda.est)[3] # number of groups 
  Q <- ncol(lambda.est)   # number of factors 
  P <- nrow(lambda.est)   # number of items 
  lv.names <- colnames(lambda.est) # names of latent variables 
  ov.ind.names <- rownames(lambda.est) # names of items 
  
  # generate all factor permutations  
  col.permutations <- gtools::permutations(n = length(lv.names), r = length(lv.names), v = lv.names, repeats = FALSE)
  
  # find the most optimal permutation per group: 
  # - for each permutation, reorder the lambda matrix in lambda.permuted 
  # - calculate the root-mean-square-error (RMSE) for each permuted lambda matrix 
  # - choose the permutation based on the lambda.permuted that produced the lowest RMSE 
  
  lambda.reordered <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names,lv.names))
  phi.reordered <- array(0, dim= c(Q,Q,G), dimnames = list(lv.names,lv.names))
  noninv.lambda.reordered <- array(0, dim= c(P,Q,G), dimnames = list(ov.ind.names,lv.names))
  
  for(g in 1:G){
    
    # RMSE for each permuted lambda matrix 
    lambda.permuted <- list()
    rmse.lambda.permuted <- list()
    for(i in 1:nrow(col.permutations)){
      lambda.permuted[[i]] <- lambda.est[, col.permutations[i, ],g]
      rmse.lambda.permuted[[i]] <- sqrt(sum((lambda.permuted[[i]] - lambda.true[,,g])^2)/(P*Q))
    }
    
    # the 'best' permutation with the lowest RMSE
    best.permutation.idx <- which.min(unlist(rmse.lambda.permuted))
    
    # per group, reorder the loadings and factor covariance matrix according to the best permutation 
    lambda.reordered[,,g] <- lambda.est[,col.permutations[best.permutation.idx,],g] 
    phi.reordered[,,g] <- phi.est[col.permutations[best.permutation.idx,],col.permutations[best.permutation.idx,],g] 
  }
  
  # reorder the non-invariant loading matrix for MG-A and MG-FR 
  if(!is.null(noninv.lambda)){
    noninv.lambda.reordered <- noninv.lambda[,col.permutations[best.permutation.idx,]]
    colnames(noninv.lambda.reordered) <- lv.names
  }
  
  # save whether the factors have been reordered 
  factor.reordered <- FALSE
  if(!all(lambda.reordered == lambda.est)){
    # check if all reordered loadings match the estimated loadings. If FALSE, then the factors have been reordered. 
    factor.reordered <- TRUE
  }
  
  # export results 
  if(is.null(noninv.lambda)){
    return(list(factor.reordered = factor.reordered, lambda = lambda.reordered, phi =  phi.reordered))
  }
  if(!is.null(noninv.lambda)){
    return(list(factor.reordered = factor.reordered, lambda = lambda.reordered, phi =  phi.reordered, noninv.lambda = noninv.lambda.reordered))
  }
}



