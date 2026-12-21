# Helper functions used for the empirical example 

# 1) Function to extract the parameter estimates of MG-FR from the saved files  
summary_mgfr <- function(group.names, factor.names, item.names, param.file, results.file){
  
  P <- length(item.names) # number of items 
  G <- length(group.names)  # number of groups 
  Q <- length(factor.names) # number of factors
  
  # per group, calculate the number of estimated parameters:
  # P intercepts + P unique variance + 1 residual covariances + P*Q factor loadings + ((Q*(Q+1))/2) factor variances and covariances 
  npar.g <- P + P + 1 + (P*Q) + ((Q*(Q+1))/2) 
  
  ## 1. Extract Wald test results 
  
  # read the results file containing the fit statistics, SEs and Wald statistics 
  res <- suppressWarnings(readr::read_delim(results.file, delim = ";", show_col_types = FALSE, progress = FALSE))
  
  # extract random seed and best start seed 
  fit.measures <- strsplit(res$OutputName[2], ";")[[1]]
  rseed <- as.numeric(fit.measures[5])
  best.seed <- as.numeric(fit.measures[6])
  
  # read all Wald test statistics and split them up in "waldstatistics.zero" and "waldstatistics.equal"
  # "waldstatistics.zero" refers to the Wald statistic for significant non-zero loadings across groups
  # "waldstatistics.equal" refers to the Wald statistic for significant loading differences across groups
  waldstatistics <- res$OutputName[4]
  waldstatistics <- strsplit(waldstatistics, ";")[[1]]
  waldstatistics <- waldstatistics[c(2:length(waldstatistics))]
  waldstatistics <- as.numeric(gsub(",", ".", waldstatistics))
  
  # Extract the Wald test statistics for non-zero parameters and keep only those for the loadings 
  waldstatistics.zero.intercept.load.lv.cov <- waldstatistics[1:(((Q*(Q+1))/2) + P + (P*Q))] # Wald statistics for non-zero intercepts, loadings, and factor (co-)variances 
  waldstatistics.zero.intercept.load <- waldstatistics.zero.intercept.load.lv.cov[-c(1:((Q*(Q+1))/2))] # remove tests for factor (co-)variances 
  intercept.idx <- seq(from = 1, to = length(waldstatistics.zero.intercept.load), by = Q + 1) # remove tests for intercepts
  waldstatistics.zero.load <- waldstatistics.zero.intercept.load[-intercept.idx]
  
  # Extract the Wald test statistics for invariant parameters and keep only those for the loadings 
  waldstatistics.equal.intercept.load.lv.cov <- waldstatistics[((((Q*(Q+1))/2) + P + (P*Q)) + 1 + P + 3):(length(waldstatistics)-(P+1))] # Wald statistics for equal intercepts, loadings, and factor (co-)variances
  waldstatistics.equal.intercept.load <- waldstatistics.equal.intercept.load.lv.cov[-c(1:((Q*(Q+1))/2))] # remove tests for factor (co-)variances
  intercept.idx <- seq(from = 1, to = length(waldstatistics.equal.intercept.load), by = Q + 1) # remove tests for intercepts
  waldstatistics.equal.load <- waldstatistics.equal.intercept.load[-intercept.idx]

  # waldstatistics.equal.all.values <- waldstatistics[((((Q*(Q+1))/2) + P + (P*Q)) + 1 + P + 3):length(waldstatistics)]
  # waldstatistics.equal.intercept.load.resid <- waldstatistics.equal.all.values[-c(1:((Q*(Q+1))/2))] # remove tests for factor (co-)variances 
  # waldstatistics.equal.intercept.load <- waldstatistics.equal.intercept.load.resid[-length(waldstatistics.equal.intercept.load.resid)] # remove tests for residual covariances
  # intercept.idx <- seq(from = 1, to = length(waldstatistics.equal.intercept.load), by = Q + 1) 
  # waldstatistics.equal.load <- waldstatistics.equal.intercept.load[-intercept.idx] # remove tests for intercepts
   
  # Wald statistics for significant non-zero loading across groups 
  waldstatistics.zero <- matrix(waldstatistics.zero.load, nrow = P, ncol = Q, byrow = T)
  # Wald statistics for significant loading differences across groups
  waldstatistics.equal <- matrix(waldstatistics.equal.load, nrow = P, ncol = Q, byrow = T)
  
  # p-value for the Wald tests 
  waldstatistics.zero.p <- pchisq(waldstatistics.zero, G, lower.tail = FALSE) 
  waldstatistics.equal.p <- pchisq(waldstatistics.equal, G-1, lower.tail = FALSE)  
  
  # name the rows and columns of the matrices above
  rownames(waldstatistics.zero) <- rownames(waldstatistics.equal) <- rownames(waldstatistics.zero.p) <- rownames(waldstatistics.equal.p) <- item.names
  colnames(waldstatistics.zero) <- colnames(waldstatistics.equal) <- colnames(waldstatistics.zero.p) <- colnames(waldstatistics.equal.p) <- factor.names
  
  # if(length(waldstatistics) ==  2*npar.g){ # if all Wald tests are performed 
  #   
  #   waldstatistics.all <- matrix(waldstatistics, nrow = npar.g, ncol = 2, byrow=F)
  #   waldstatistics.regparam <- waldstatistics.all[c(((Q*(Q+1))/2)+1:(P + (P*Q))),] # Wald statistics for intercepts and loadings 
  #   intercept.idx <- seq(from = 1, to = nrow(waldstatistics.regparam), by = Q + 1)
  #   waldstatistics.lambda <- waldstatistics.regparam[-intercept.idx,] # Wald statistics for loadings only 
  #   
  #   # Wald statistics for significant non-zero loadings across groups 
  #   waldstatistics.zero <- matrix(waldstatistics.lambda[,1], nrow = P, ncol = Q, byrow = T)
  #   # Wald statistics for significant loading differences across groups 
  #   waldstatistics.equal <- matrix(waldstatistics.lambda[,2], nrow = P, ncol = Q, byrow = T)
  #   
  #   # p-value for the Wald tests 
  #   waldstatistics.zero.p <- array(0, dim = c(P, Q))
  #   waldstatistics.equal.p <- array(0, dim = c(P, Q))
  #   waldstatistics.zero.p <- pchisq(waldstatistics.zero, G, lower.tail = FALSE) 
  #   waldstatistics.equal.p <- pchisq(waldstatistics.equal, G-1, lower.tail = FALSE)  
  #   
  #   # name the rows and columns of the matrices above
  #   rownames(waldstatistics.zero) <- rownames(waldstatistics.equal) <- rownames(waldstatistics.zero.p) <- rownames(waldstatistics.equal.p) <- item.names
  #   colnames(waldstatistics.zero) <- colnames(waldstatistics.equal) <- colnames(waldstatistics.zero.p) <- colnames(waldstatistics.equal.p) <- factor.names
  #   
  # } else{
  #   waldstatistics.zero <- waldstatistics.equal <- waldstatistics.zero.p <- waldstatistics.equal.p <- NULL
  # }
  
  ## 2. Extract the parameter estimates 
  
  # read the file where the parameter estimates are saved 
  param.all <- suppressWarnings(readr::read_table(param.file, col_names = F, show_col_types = FALSE))
  param.all <- as.numeric(gsub(",", ".", param.all$X1)) # all parameters
  
  # remove the intercept estimates and extract the loadings and factor (co-)variances and residual (co-)variances 
  param.subset <- param.all[-c(1:(P*G))]
  
  # lambda
  param.subset.g <- matrix(param.subset, nrow = (npar.g - P), ncol = G, byrow = F) 
  #param.lambda.g <- param.subset.g[(P+1):(P+(P*Q)),] 
  param.lambda.g <- param.subset.g[(P+2):(P+1+(P*Q)),] 
  lambda.est <- array(0, dim = c(P,Q,G), dimnames = list(item.names, factor.names, group.names)) 
  for(g in 1:G){
    lambda.est[,,g] <- matrix(param.lambda.g[,g], nrow = P, ncol = Q, byrow = F)
  } 
  
  # phi 
  #param.phi.g <- param.subset.g[c((P+(P*Q)+1):(npar.g - P)),] 
  param.phi.g <- param.subset.g[c((P+2+(P*Q)):(npar.g - P)),] 
  phi.est <- array(0, dim = c(Q,Q,G), dimnames = list(factor.names, factor.names, group.names))
  for(g in 1:G){
    gdata::lowerTriangle(phi.est[,,g], diag = TRUE, byrow = FALSE) <- param.phi.g[,g]
    gdata::upperTriangle(phi.est[,,g], diag = FALSE, byrow = TRUE)  <- gdata::lowerTriangle(phi.est[,,g])
  }
  
  # theta
  # theta.coef.g <- param.subset.g[1:P,]
  theta.coef.g <- param.subset.g[1:(P+1),]
  theta.est <- array(0, dim = c(P,P,G), dimnames = list(item.names, item.names, group.names))
  for(g in 1:G){
    diag(theta.est[,,g]) <- theta.coef.g[1:P,g]
  }
  theta.est[4,9,1] <- theta.est[9,4,1] <- theta.coef.g[P+1,1]
  theta.est[3,7,2] <- theta.est[7,3,2] <- theta.coef.g[P+1,2]
  theta.est[7,10,3] <- theta.est[10,7,3] <- theta.coef.g[P+1,3]
  theta.est[7,10,4] <- theta.est[10,7,4] <- theta.coef.g[P+1,4]
  
  ## 3. P-values of loadings 
  
  # extract the standard errors of all parameters 
  SEparameter <- strsplit(res$OutputName[7], ";")[[1]]
  SEparameter <- SEparameter[c(2:length(SEparameter))]
  SEparameter <- as.numeric(gsub(",", ".", SEparameter))
  # note in the results file the SEs for the item intercepts are arranged by item
  # and the SEs for the factor loadings, factor (co)variances and residual (co-)variances are arranged by group
  SE.param.g <- matrix(SEparameter[-c(1:(P*G))], nrow = (npar.g - P), ncol = G, byrow = F) # only SEs for loadings, factor (co)variances and residual (co-)variances 
  
  # store standard errors of the loadings in 'lambda.SE' 
  #SE.lambda.g <- SE.param.g[(P+1):(P+(P*Q)),] 
  SE.lambda.g <- SE.param.g[(P+2):(P+1+(P*Q)),] 
  lambda.SE <- array(0, dim = c(P,Q,G), dimnames = list(item.names, factor.names, group.names)) 
  for(g in 1:G){
    lambda.SE[,,g] <- matrix(SE.lambda.g[,g], nrow = P, ncol = Q, byrow = F)
  } 
  
  # calculate the p-values of the loadings based on the z-tests 
  lambda.z <-lambda.est/lambda.SE
  lambda.p <- 2*pnorm(abs(lambda.z),lower.tail = F) 
  
  ## 4. Export results
  wald <- list(waldstatistics.zero = waldstatistics.zero, 
               waldstatistics.zero.p = waldstatistics.zero.p, 
               waldstatistics.equal = waldstatistics.equal, 
               waldstatistics.equal.p = waldstatistics.equal.p)
  param <- list(lambda = lambda.est, 
                lambda.p = lambda.p, 
                phi = phi.est, 
                theta = theta.est)
  return(list(param = param, wald = wald))
}

# 2) Function to extract the parameter estimates of MG-A from the saved files 
summary_alignment <- function(group.names, factor.names, item.names, results.file){
  
  # read results  
  alignment.fit <- MplusAutomation::readModels(results.file)
  
  # extract the parameter estimates 
  param.table <- alignment.fit$parameters$unstandardized
  P <- alignment.fit$summaries$NDependentVars        # number of items 
  G <- alignment.fit$summaries$NGroups               # number of groups 
  Q <- alignment.fit$summaries$NContinuousLatentVars # number of latent variables
  
  # lambda 
  lambda.est <- array(0, dim = c(P,Q,G), dimnames = list(item.names, factor.names, group.names))
  lambda.rows <- param.table[param.table$paramHeader %in%  paste0("F", 1:Q, ".BY"),]
  for(g in 1:G){
    lambda.rows.g <- lambda.rows[lambda.rows$Group == group.names[g],]
    for(q in 1:Q){
      lambda.rows.qg <- lambda.rows.g[lambda.rows.g$paramHeader == paste0("F", q, ".BY"),]
      lambda.est[tolower(lambda.rows.qg$param), q, g] <- lambda.rows.qg$est
    }
  }
  # phi
  phi.est <- array(0, dim = c(Q,Q,G), dimnames = list(factor.names, factor.names, group.names))
  lv.var.rows <- param.table[param.table$paramHeader == "Variances",]
  lv.cov.rows <- param.table[param.table$paramHeader %in%  paste0("F", 1:Q, ".WITH"),]
  for(g in 1:G){
    lv.var.rows.g <- lv.var.rows[lv.var.rows$Group == group.names[g],]
    lv.cov.rows.g <- lv.cov.rows[lv.cov.rows$Group == group.names[g],]
    diag(phi.est[,,g]) <- lv.var.rows.g$est
    gdata::lowerTriangle(phi.est[,,g], diag = FALSE, byrow  = TRUE) <-  lv.cov.rows.g$est
    gdata::upperTriangle(phi.est[,,g], diag = FALSE, byrow  = FALSE) <- lv.cov.rows.g$est
  }
  
  # theta 
  theta.est <- array(0, dim = c(P,P,G), dimnames = list(item.names, item.names, group.names))
  resid.var.rows <- param.table[param.table$paramHeader == "Residual.Variances",]
  resid.cov.rows <- param.table[param.table$paramHeader %in%  paste0("X", 1:P, ".WITH"),]
  for(g in 1:G){
    diag(theta.est[,,g]) <- resid.var.rows[resid.var.rows$Group == group.names[g],]$est
    param1 <- resid.cov.rows[resid.cov.rows$Group == group.names[g],]$paramHeader
    param1 <- gsub(".WITH", "",param1)
    param2 <- resid.cov.rows[resid.cov.rows$Group == group.names[g],]$param
    theta.est.g <- theta.est[,,g]
    theta.est.g[cbind(tolower(param1), tolower(param2))] <- resid.cov.rows[resid.cov.rows$Group == group.names[g],]$est
    gdata::lowerTriangle(theta.est.g, diag = FALSE, byrow  = TRUE) <- gdata::upperTriangle(theta.est.g, diag = FALSE, byrow  = FALSE)
    theta.est[,,g] <- theta.est.g
  }
  
  return(list(lambda = lambda.est, phi = phi.est, theta = theta.est))
}

# 3) Function to rescale the measurement models so that the mean factor variances are one 
factor_rescale_mean_unit_variance <- function(lambda, phi){
  
  G <- dim(lambda)[3]
  Q <- ncol(lambda)
  P <- nrow(lambda)
  ov.ind.names <- rownames(lambda)
  lv.names <- colnames(lambda)
  
  # 1. Rescale the factor covariance matrix so that the mean factor variances are  1 

  # define the rescaling constant 'c_q' per factor as the mean factor standard deviation over groups 
  mean.phi <- apply(phi, c(1,2), mean)
  c_q <- sqrt(diag(mean.phi))
  
  # create a diagonal matrix C with 'c_q' on the diagonal 
  C <- diag(c_q)
  
  # rescale factor (co)variances using 'C'
  phi.rescaled <- array(0, dim = c(Q,Q,G), dimnames = list(lv.names, lv.names))
  for(g in 1:G){
    phi.rescaled[,,g] <- solve(C) %*% phi[,,g] %*% solve(C)
  }
  
  # 2. Adjust the loadings  

  lambda.rescaled <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names, lv.names))
  for(g in 1:G){
    lambda.rescaled[,,g] <- lambda[,,g] %*% C
  }
  
  return(list(lambda = lambda.rescaled, phi = phi.rescaled))
}


# 4) Function to compute per group the model-implied factor covariance matrix of the measurement model step of MG-(E)SAM
compute_PHI <- function(lambda, theta, biased.sample.cov){
  
  # compute the mapping matrix for each group 
  group.names <- names(lambda)
  ngroups <- length(lambda)
  M <- list()
  for(g in 1:ngroups){
    theta.inv.g <- solve(theta[[g]])
    M[[g]] <- solve(t(lambda[[g]]) %*% theta.inv.g %*%  lambda[[g]]) %*% t(lambda[[g]]) %*% theta.inv.g
  }
  
  # compute the model-implied factor (co-)variances (PHI) for each group
  PHI <- list()
  for(g in 1:ngroups){
    PHI[[g]] <- M[[g]] %*% (biased.sample.cov[[g]] - theta[[g]]) %*% t(M[[g]]) 
  }
  names(PHI) <- group.names
  
  return(PHI)
}

# 5) Function to standardize the parameters
standardizedParam <- function(lambda.est, phi.est, theta.est){
  
  P <- nrow(lambda.est)
  Q <- ncol(lambda.est)
  G <- dim(lambda.est)[3]
  
  lv.names <- colnames(lambda.est)
  ov.ind.names <- rownames(lambda.est)
  
  # model-implied covariance matrix
  sigma <- array(0, dim = c(P,P,G), dimnames = list(ov.ind.names, ov.ind.names))
  for(g in 1:G){
    sigma[,,g] <- lambda.est[,,g] %*% phi.est[,,g] %*% t(lambda.est[,,g]) + theta.est[,,g]
  }
  
  # standardized factor (co)variances
  D <- array(0, dim = c(Q,Q,G))
  for(g in 1:G){
    diag(D[,,g]) <- sqrt(diag(phi.est[,,g]))
  }
  
  phi.z <- array(0, dim = c(Q,Q,G), dimnames = list(lv.names, lv.names))
  for (g in 1:G) {
    phi.z[,,g] <- solve(D[,,g]) %*% phi.est[,,g] %*% solve(D[,,g])
  }
  
  # standardized loadings
  # - standardize the loadings based on the standard deviations of the latent variables and the observed variables
  # - NOTE that with maximum likelihood the observed variances and model-implied variances of the items are the same. 
  lambda.temp <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names, lv.names))
  lambda.z <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names, lv.names))
  
  for(g in 1:G){
    lambda.temp[,,g] <- lambda.est[,,g] %*% D[,,g]
    lambda.z[,,g] <- lambda.temp[,,g]/sqrt(diag(sigma[,,g]))
  }
  
  # note: this is just multiplying the loadings with the ratio of the standard deviations of the latent variables and observed variables  
  #lambda.est[1,1,1] * (sqrt(phi.est[1,1,1])/sqrt(sigma[1,1,1]))
  #lambda.est[1,2,1] * (sqrt(phi.est[2,2,1])/sqrt(sigma[1,1,1]))
  
  return(list(lambda = lambda.z, phi = phi.z))
}

# 6) Function to convert a list to a matrix 
list2mat <- function(list){
  G <- length(list)
  col.length <- ncol(list[[1]])
  row.length <- nrow(list[[1]])
  col.names <- colnames(list[[1]])
  row.names <- rownames(list[[1]])
  
  mat <- array(0,dim=c(row.length,col.length,G), dimnames = list(row.names,col.names))
  for(i in 1:G){
    mat[,,i] <- list[[i]]
  }
  return(mat)
}

