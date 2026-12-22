## This script contains the functions for the recovery measures (of the loadings,
## non-invariant loadings, factor (co-)variances, and structural relations)

# -----------------------------------------------------------------------------
# function to print recovery measures of the measurement model
# -----------------------------------------------------------------------------

print_mm_recovery <- function(lambda.true, lambda.est, phi.true, phi.est, lambda.diff.bin){
  
  G <- dim(lambda.true)[3] # number of groups 
  Q <- ncol(lambda.true)   # number of factors 
  P <- nrow(lambda.true)   # number of items 
  
  # rmse and bias of the loadings across groups 
  rmse.lambda <- sqrt(sum((lambda.est - lambda.true)^2)/(G*P*Q))
  bias.lambda <- sum(lambda.est - lambda.true)/(G*P*Q)
  
  # mean absolute difference (MAD) of non-invariant loadings 
  # - note "lambda.diff.bin" is a binary matrix of non-invariant loadings 
  lambda.diff.bin.g <- array(0, dim = c(P, Q, G))
  lambda.diff.bin.g[,,] <- lambda.diff.bin
  mad.lambda.diff <- sum(lambda.diff.bin.g*abs(lambda.true - lambda.est))/(G*sum(lambda.diff.bin))
  
  # rmse and bias of the factor variances and covariances across groups
  # - only get the values from the lower triangles + diagonal elements 
  # - if using the full phi matrix, the factor covariances will get more weight (i.e., they will be counted twice) in the recovery measures 
  phi.lowmat.est <- array(0, dim = c(((Q*(Q+1))/2),G))
  phi.lowmat.true <- array(0, dim = c(((Q*(Q+1))/2),G))
  for(g in 1:G){
    phi.lowmat.est[,g] <- phi.est[,,g][lower.tri(phi.est[,,g], diag = T)]
    phi.lowmat.true[,g] <- phi.true[,,g][lower.tri(phi.true[,,g], diag = T)]
  }
  
  rmse.phi <- sqrt(sum((phi.lowmat.est - phi.lowmat.true)^2)/(G*((Q*(Q+1))/2)))
  bias.phi <- sum(phi.lowmat.est - phi.lowmat.true)/(G*((Q*(Q+1))/2))
  
  rmse <- list(lambda = rmse.lambda, phi = rmse.phi)
  bias <- list(lambda = bias.lambda, phi = bias.phi)
  
  return(list(rmse = rmse, bias = bias, mad.load.diff = mad.lambda.diff))
}

# ------------------------------------------------------------------------------
# function to print recovery measures of the structural model 
# ------------------------------------------------------------------------------

print_sm_recovery <- function(beta.true, beta.est){

  G <- dim(beta.true)[3] # number of groups 
  Q <- ncol(beta.true)   # number of factors 
  
  # number and names of structural relations 
  if(Q == 4){
    nbeta <- 4
    beta.names <- c("B1", "B2", "B3", "B4")
  } else if (Q == 2){
    nbeta <- 1
    beta.names <- "B1"
  }
  
  # rmse and bias of the structural relations across groups 
  bias.beta <- sum(beta.est - beta.true)/(G*nbeta)
  rmse.beta <- sqrt(sum((beta.est - beta.true)^2)/(G*nbeta))
  
  return(list(rmse = rmse.beta, bias = bias.beta))
}


