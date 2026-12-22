#' @description
#' `simData()` is used to generate the simulated data under various conditions.
#' 
#' INPUT: 
#' @param ngroups The number of groups 
#' @param N_g The number of observations per group 
#' @param nfactors The number of factors
#' @param nindicators The number of indicators per factor  
#' @param loadings The magnitude of the main loadings 
#' @param mu_beta The average regression parameters  
#' @param loading.diff A list of arguments about the loading differences: 
#'   * `type`: the type of loading differences: `"PLS"` (the default) for primary loading shifts, `"CL"` for crossloadings, or `"PLD"` for primary loading decreases.
#'   * `size`: the size of loading differences. Default is NULL. Only applies to `"CL"` and `"PLD"`, so if loading differences are`"PLS"`, then `size` by default is NULL.
#' @param inv_cl the presence of invariant crossloadings of 0.3 (yes or no). By default it is `"no"`.    
#'
#' OUTPUT: 
#' @returns `simData()` returns a list of arrays and vectors. 
#'  * `$data`: Simulated data with `"xp"` = {x1, ..., xp, ..., xP} as the item variables and `"group"` as the group variable 
#'  * `$ngroups`: The number groups 
#'  * `$nobs`: The number of observations per group 
#'  * `$nfactors`: The number of factors 
#'  * `$nindicators`: The number of indicators per factor 
#'  * `$nitems`: The number of items 
#'  * `$nbeta`": The number of structural relations
#'  * `$loadings`: The magnitude of the main loadings 
#'  * `$lv.names`: The latent variable names 
#'  * `$ov.ind.names`: The indicator names 
#'  * `$loading.diff`: List of type and size of loading differences 
#'  * `$loading.diff.bin`: Binary matrix of loading differences
#'  * `$multicollinearity.detection` : A matrix showing at which (re)sampling multicollinearity occurred, with 1 if the (re)sampling led to possible multicollinearity and 0 otherwise.
#'  * `$multicollinearity.warning` : TRUE if the dataset is at risk of multicollinearity and FALSE otherwise 
#'  * `$lambda`: Matrix of loadings 
#'  * `$theta`: Matrix of unique item variances 
#'  * `$psi`: Matrix of residual factor (co-)variances 
#'  * `$phi`: Matrix of factor (co-)variances 
#'  * `$phi.cor`: Matrix of factor correlations 
#'  * `$beta`: Matrix of (unstandardized) regression parameters (i.e., structural relations)


# load required libraries 
library(randomizr)  # version 1.0.0; for random assignment of the different loading matrices to each group 
library(matrixcalc) # version 1.0-6; for checking whether a matrix is positive definite 
library(MASS)       # version 7.3-64; for drawing samples from a multivariate normal distribution 

simData <- function(ngroups, N_g, nfactors, nindicators = 5, loadings = sqrt(0.6), mu_beta, loading.diff = list(type = "PLS", size = NULL), inv_CL = "no"){
  
  # add defaults 
  if(is.null(loadings)){loadings <- sqrt(0.6)}
  if(is.null(nindicators)){nindicators <- 5}
  if(is.null(loading.diff$type)){loading.diff$type <- "PLS"}
  if(is.null(loading.diff$size)){loading.diff$size <- "NULL"}
  if(loading.diff$type == "PLS"){loading.diff$size <- NULL}
  if(is.null(inv_CL)){inv_CL <- "no"}
  
  G <- ngroups         # number of groups    
  Q <- nfactors        # number of factors 
  P <- Q*nindicators   # number of items 
  
  if(N_g == "unequal"){ # if the sample size is unequal, one random half of the groups is assigned the size 100, and the other random half is assigned the size 500.
    if(G == 2){N_g <- sample(x = c(100, 500), size = 2)}
    else if(G == 4){N_g <- sample(x = c(100, 100, 500, 500), size = 4)}
    else if(G == 6){N_g <- sample(x = c(100, 100, 100, 500, 500, 500), size = 6)}
  }else if(N_g != "unequal"){ # otherwise, assign the same sample size to each group 
    N_g <- as.numeric(rep(N_g, G))
  }
  
  # number of structural relations
  if(Q == 4){nbeta <- 4} else if (Q == 2){nbeta <- 1}
  
  #--------------------------------------------
  # 1. Naming variables  
  #--------------------------------------------
  
  # names of latent factors and items 
  lv.names <- paste("F",1:Q, sep = "")
  ov.ind.names <- paste("x",1:P, sep = "")
  
  # types of latent variables (exogenous or endogenous)
  if(Q == 4) {
    exo <- lv.names[1:2]
    endo <- lv.names[3:4]
  } else if (Q == 2) {
    exo <- lv.names[1]
    endo <- lv.names[2]
  }
  
  #--------------------------------------------
  # 2. Generate the structural parameters
  #--------------------------------------------
  
  I <- diag(Q) 
  B <- array(0, dim=c(Q,Q,G), dimnames = list(lv.names, lv.names))
  phi <- array(0, dim=c(Q,Q,G), dimnames = list(lv.names, lv.names))
  psi <- array(0, dim=c(Q,Q,G), dimnames = list(lv.names, lv.names))
  phi.cor <- array(0, dim=c(Q,Q,G), dimnames = list(lv.names, lv.names))
  exo.var <- array(0, dim = length(exo))
  endo.resvar <- array(0, dim = length(endo))
  endo.var <- array(0, dim = length(endo))
  
  brange <- 0.15 # range of the uniform distribution for the regression parameters 
  
  max.iter <- 6  # maximum number of times to sample  (resamples = max.iter - 1)
  multicollinearity.detection <- array(NA, dim = c(max.iter,G))
  rownames(multicollinearity.detection) <- paste0("t", 1:max.iter) # t1,t2,t3 corresponds to the 1st, 2nd and 3rd sampling etc. 
  warning.message <- vector("list", length = G)
  
  for(g in 1:G){
    multicollinearity <- TRUE
    iter.count <- 0
    while(multicollinearity & iter.count < max.iter) {
      test.positiveness <- FALSE 
      iter.count <- iter.count + 1
      while(test.positiveness == FALSE){
        if(Q == 4){
          ## 2.1 Regression coefficients
          # draw from a uniform distribution the regression parameters 
          
          # split the range in two and draw B1 and B3 from the higher range and B2 and B4 from the lower range
          B[3,1,g] <- runif(1, mu_beta, mu_beta + brange) #B1
          B[4,2,g] <- runif(1, mu_beta, mu_beta + brange) #B3
          B[3,2,g] <- runif(1, mu_beta - brange, mu_beta) #B2
          B[4,3,g] <- runif(1, mu_beta - brange, mu_beta) #B4
          
          ## 2.2 Residual factor (co)variances 
          # draw from a uniform distribution the total factor variances of the exogenous factors
          exo.var[1] <- runif(1, 0.85, 1.15) # Var F1
          exo.var[2] <- runif(1, 0.85, 1.15) # Var F2
          
          # draw from a uniform distribution the total factor variances of the endogenous factors 
          endo.var[1] <- runif(1, 0.85, 1.15) # Var F3
          endo.var[2] <- runif(1, 0.85, 1.15) # Var F4
          
          # covariances between the exogenous factors 
          covF1F2 <- runif(1, -0.30, 0.30) 
          
          # calculate the residual variance of the endogenous factors 
          endo.resvar[1] <- endo.var[1] - ((B[3,1,g]^2*exo.var[1]) + (B[3,2,g]^2*exo.var[2]) + (2*B[3,1,g]*B[3,2,g]*covF1F2))
          endo.resvar[2] <- endo.var[2] - ((B[4,2,g]^2*exo.var[2]) + (B[4,3,g]^2*endo.var[1]) + (2*B[4,3,g]*B[4,2,g]*((B[3,2,g]*exo.var[2]) + (B[3,1,g]*covF1F2))))
          
          
          # residual factor variance-covariance matrix 
          psi[,,g] <- matrix(c(exo.var[1],covF1F2,0,0,
                               covF1F2,exo.var[2],0,0,
                               0,0,endo.resvar[1],0,
                               0,0,0,endo.resvar[2]), ncol=Q, nrow=Q)
        }
        
        else if(Q == 2){
          ## 2.1 Regression coefficients
          # draw from a uniform distribution the regression parameter
          B[2,1,g] <- runif(1, mu_beta - brange, mu_beta + brange) #B1
          
          ## 2.2 Residual factor (co)variances 
          # draw from a uniform distribution the total factor variance of the exogenous factor
          exo.var <- runif(length(exo), 0.85, 1.15)
          
          # draw from a uniform distribution the total factor variance of the endogenous factor
          endo.var <- runif(length(endo), 0.85, 1.15)
          
          # calculate the residual variance of the endogenous factor 
          endo.resvar <- endo.var - (B[2,1,g]^2*exo.var) 
          
          # residual factor variance-covariance matrix
          psi[,,g] <- matrix(c(exo.var,0,
                               0,endo.resvar), ncol=Q, nrow=Q)
        }
        
        ## 2.3 Factor (co)variances 
        phi[,,g] <- solve((I-B[,,g])) %*% psi[,,g] %*% t(solve((I-B[,,g])))
        
        ## Check if the factor variance-covariance matrix is positive definite, otherwise draw the values again  
        test.positiveness <- matrixcalc::is.positive.definite(round(phi[,,g], 12))
      }
      
      # convert factor covariances into correlations using the standard deviations of the factors 
      D <- diag(1/sqrt(diag(phi[,,g])))
      phi.cor[,,g] <- D %*% phi[,,g] %*% D
      
      ## Check multicollinearity issues by inspecting the factor correlations 
      
      # factor correlations equal to (+)/(-) 0.65 can lead to multicollinearity issues (see https://app.myeducator.com/reader/web/1421a/7/fq1ga/)
      if(all(phi.cor[,,g][lower.tri(phi.cor[,,g])] < 0.650) & all(phi.cor[,,g][lower.tri(phi.cor[,,g])] > -0.650)){
        # no multicollinearity if all the correlations are within ]-0.65; 0.65[ (excluding both -0.65 and 0.65).
        multicollinearity <- FALSE
      }
      
      # detect whether the cutoff of (+)/(-) 0.65 was exceeded for each sampling 
      if(multicollinearity){
        multicollinearity.detection[iter.count, g] <- 1
      }else{
        multicollinearity.detection[iter.count, g] <- 0
      }
      
    }
    if(iter.count >= max.iter){
      warning.message[[g]] <- paste("Reached maximum resampling for solving multicollinearity in group", g)
    }
  }
  
  
  # Print and save multicollinearity warning message 
  warning.vec <- array(0, dim = G)
  for(g in 1:length(warning.message)){
    if(!is.null(warning.message[[g]])){
      if(grepl("Reached maximum resampling for solving multicollinearity", warning.message[[g]])){
        warning(paste(warning.message[[g]], ". The dataset may have multicollinearity issues."))
        warning.vec[g] <- 1
      }
    }
  }
  
  multicollinearity.warning <- FALSE
  if(any(warning.vec == 1)){
    multicollinearity.warning <- TRUE
  }
  
  #-----------------------------------------------
  # 3. Generate the measurement model parameters
  #-----------------------------------------------
  
  ## 3.1 Lambda 
  
  # base loading matrix
  # NOTE: the 1st indicator of each factor is fixed to 1 as the marker variable for that factor 
  
  baselambda <- matrix(rep(c(1,rep(loadings,nindicators-1), rep(0,P)), times= Q)[1:(Q*P)],nrow = P, ncol = Q)
  
  # add loading non-invariances 
  # create two different loading matrices (LM1 and LM2) with non-invariant loadings 
  # depending on the type and size of loading differences 
  
  if(Q == 4){
    LM1 <- baselambda
    LM2 <- baselambda
    
    if(loading.diff$type == "PLS"){ 
      PLS.LM1.idx <- c(which(LM1[,1] != 0 & LM1[,1] != 1)[1], which(LM1[,3] != 0 & LM1[,3] != 1)[1])
      PLS.LM2.idx <- c(which(LM2[,2] != 0 & LM2[,2] != 1)[3], which(LM2[,4] != 0 & LM2[,4] != 1)[3])
      
      LM1[PLS.LM1.idx[1],2] <- LM1[PLS.LM1.idx[1],1]
      LM1[PLS.LM1.idx[1],1] <- 0
      LM1[PLS.LM1.idx[2],4] <- LM1[PLS.LM1.idx[2],3]
      LM1[PLS.LM1.idx[2],3] <- 0
      
      LM2[PLS.LM2.idx[1],1] <- LM2[PLS.LM2.idx[1],2]
      LM2[PLS.LM2.idx[1],2] <- 0
      LM2[PLS.LM2.idx[2],3] <- LM2[PLS.LM2.idx[2],4]
      LM2[PLS.LM2.idx[2],4] <- 0
    }
    else if(loading.diff$type == "CL"){
      CL <- loading.diff$size
      
      CL.LM1.idx <- c(which(LM1[,1] != 0 &  LM1[,1] != 1)[1], which(LM1[,2] != 0 & LM1[,2] != 1)[1], which(LM1[,3] != 0 & LM1[,3] != 1)[1], which(LM1[,4] != 0 & LM1[,4] != 1)[1])
      CL.LM2.idx <- c(which(LM2[,1] != 0 &  LM2[,1] != 1)[3], which(LM2[,2] != 0 & LM2[,2] != 1)[3], which(LM2[,3] != 0 & LM2[,3] != 1)[3], which(LM2[,4] != 0 & LM2[,4] != 1)[3])
      
      LM1[CL.LM1.idx[1],2] <- CL
      LM1[CL.LM1.idx[2],1] <- CL
      LM2[CL.LM2.idx[1],2] <- CL
      LM2[CL.LM2.idx[2],1] <- CL
      
      LM1[CL.LM1.idx[3],4] <- CL
      LM1[CL.LM1.idx[4],3] <- CL
      LM2[CL.LM2.idx[3],4] <- CL
      LM2[CL.LM2.idx[4],3] <- CL
      
    }
    else if(loading.diff$type == "PLD"){
      PLD <- loading.diff$size
      
      PLD.LM1.idx <- c(which(LM1[,1] != 0 &  LM1[,1] != 1)[1], which(LM1[,2] != 0 & LM1[,2] != 1)[1], which(LM1[,3] != 0 & LM1[,3] != 1)[1], which(LM1[,4] != 0 & LM1[,4] != 1)[1])
      PLD.LM2.idx <- c(which(LM2[,1] != 0 &  LM2[,1] != 1)[3], which(LM2[,2] != 0 & LM2[,2] != 1)[3], which(LM2[,3] != 0 & LM2[,3] != 1)[3], which(LM2[,4] != 0 & LM2[,4] != 1)[3])
      
      LM1[PLD.LM1.idx[1],1] <- LM1[PLD.LM1.idx[1],1] - PLD
      LM1[PLD.LM1.idx[2],2] <- LM1[PLD.LM1.idx[2],2] - PLD
      LM2[PLD.LM2.idx[1],1] <- LM2[PLD.LM2.idx[1],1] - PLD
      LM2[PLD.LM2.idx[2],2] <- LM2[PLD.LM2.idx[2],2] - PLD
      
      LM1[PLD.LM1.idx[3],3] <- LM1[PLD.LM1.idx[3],3] - PLD
      LM1[PLD.LM1.idx[4],4] <- LM1[PLD.LM1.idx[4],4] - PLD
      LM2[PLD.LM2.idx[3],3] <- LM2[PLD.LM2.idx[3],3] - PLD
      LM2[PLD.LM2.idx[4],4] <- LM2[PLD.LM2.idx[4],4] - PLD
    }
  } else if(Q == 2){
    LM1 <- baselambda
    LM2 <- baselambda
    
    if(loading.diff$type == "PLS"){
      PLS.LM1.idx <- c(which(LM1[,1] != 0 & LM1[,1] != 1)[1])
      PLS.LM2.idx <- c(which(LM2[,2] != 0 & LM2[,2] != 1)[3])
      
      LM1[PLS.LM1.idx[1],2] <- LM1[PLS.LM1.idx,1]
      LM1[PLS.LM1.idx[1],1] <- 0
      LM2[PLS.LM2.idx[1],1] <- LM2[PLS.LM2.idx,2]
      LM2[PLS.LM2.idx[1],2] <- 0
    }
    else if(loading.diff$type == "CL"){
      CL <- loading.diff$size
      
      CL.LM1.idx <- c(which(LM1[,1] != 0 & LM1[,1] != 1)[1], which(LM1[,2] != 0 & LM1[,2] != 1)[1])
      CL.LM2.idx <- c(which(LM2[,1] != 0 & LM2[,1] != 1)[3], which(LM2[,2] != 0 & LM2[,2] != 1)[3])
      
      LM1[CL.LM1.idx[1],2] <- CL
      LM1[CL.LM1.idx[2],1] <- CL
      LM2[CL.LM2.idx[1],2] <- CL
      LM2[CL.LM2.idx[2],1] <- CL
    }
    else if(loading.diff$type == "PLD"){
      PLD <- loading.diff$size
      
      PLD.LM1.idx <- c(which(LM1[,1] != 0 & LM1[,1] != 1)[1], which(LM1[,2] != 0 & LM1[,2] != 1)[1])
      PLD.LM2.idx <- c(which(LM2[,1] != 0 & LM2[,1] != 1)[3], which(LM2[,2] != 0 & LM2[,2] != 1)[3])
      
      LM1[PLD.LM1.idx[1],1] <- LM1[PLD.LM1.idx[1],1] - PLD
      LM1[PLD.LM1.idx[2],2] <- LM1[PLD.LM1.idx[2],2] - PLD
      LM2[PLD.LM2.idx[1],1] <- LM2[PLD.LM2.idx[1],1] - PLD
      LM2[PLD.LM2.idx[2],2] <- LM2[PLD.LM2.idx[2],2] - PLD
    }
  }
  
  # create a 'binary' matrix of non-invariant loadings  
  load.diff.bin <- matrix(0, nrow = P, ncol = Q)
  load.diff.bin[abs(LM1-LM2) > 0] <- 1
  
  # add one invariant CL of .3 per factor 
  if(inv_CL == "yes"){
    LM1[3,2] <- .3 
    LM2[3,2] <- .3
    LM1[8,1] <- .3 
    LM2[8,1] <- .3
    
    if(Q == 4){
      LM1[18,3] <- .3 
      LM2[18,3] <- .3
      LM1[13,4] <- .3 
      LM2[13,4] <- .3 
    } 
  }
  
  # randomly assign the groups to each LM (half getting LM1 and the other half LM2)
  
  lambda <-  array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names,lv.names))
  LM.conditions <- c("LM1", "LM2")
  balance <- FALSE
  
  while(balance == FALSE){
    random.assignments <- randomizr::complete_ra(N = G, conditions = LM.conditions)
    LM.assignments <- table(random.assignments)
    if (all(LM.assignments == G/length(LM.conditions))) {
      balance <- TRUE}
  }
  
  for (g in 1:G) {
    if (random.assignments[g] == "LM1") {
      lambda[, , g] <- LM1
    } else {
      lambda[, , g] <- LM2
    }
  }
  
  ## 3.2 Thetas 
  
  theta <- array(data = 0, dim = c(P, P, G))
  for (g in 1:G){
    theta[, , g] <- diag(runif(n = P, min = ((1-(loadings^2)) - .1), max = ((1-(loadings^2)) + .1)))
  }
  
  ## 3.3 Sigma
  
  # covariance matrix of the items per group
  sigma <- array(data = 0, dim = c(P, P, G))
  
  for(g in 1:G){
    sigma[, , g] <- (lambda[,,g] %*% phi[,,g] %*% t(lambda[,,g])) + theta[,,g]
  }
  
  #---------------------------------------------
  # 4. Generate data 
  #---------------------------------------------
  
  # assume response (y_ig) comes from a multivariate normal distribution with mean = mu_g and variance = sigma_g
  # mu_g is 0 as we are only interested in the structural relations
  
  simdata <- c()
  for(g in 1:G){
    tmp <- MASS::mvrnorm(n = N_g[g], mu = rep(0, P), Sigma = sigma[, , g], empirical = F)
    simdata <- rbind(simdata, tmp)
  }
  
  # add group variable and final names to the columns 
  group <- rep(1:G, N_g) 
  simdata <- cbind(simdata, group)
  colnames(simdata) <- c(ov.ind.names, "group")
  
  #----------------------------------------
  # 5. Export data 
  #----------------------------------------
  
  return(list(data = data.frame(simdata),
              ngroups = G,
              nobs = N_g,
              nfactors = Q,
              nindicators = nindicators,
              nitems = P,
              nbeta = nbeta, 
              loadings = loadings, 
              lv.names = lv.names,
              ov.ind.names = ov.ind.names,
              loading.diff = list(type = loading.diff$type, size = loading.diff$size),
              loading.diff.bin = load.diff.bin, 
              multicollinearity.detection = multicollinearity.detection,
              multicollinearity.warning = multicollinearity.warning, 
              # measurement parameters 
              lambda = lambda,
              theta = theta,
              psi = psi,
              phi = phi,
              phi.cor = phi.cor,
              # structural parameters
              beta = B))
}



