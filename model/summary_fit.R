#' @description
#' `summary_fit()` creates the summary of each MG-EFA-based method. 
#' 
#' INPUT
#' @param fit The model fit of MG-EFA, MG-A or MG-FR 
#' @param ngroups The number of groups  
#' @param nfactors The number of factors
#' @param nitems The number of items
#' @param software The type of software used to estimate the MG-EFA-based method. It can be `"lavaan"`, `"mplus"`, or `"lg"` for Latent Gold.
#' @param param.file The path file indicating where the estimated parameters are saved as "`.csv`" format. Default is \emph{NULL}, because this is only relevant for MG-A and MG-FR.
#' @param results.file The path file indicating where the model statistics and Wald statistics are saved as "`.csv`" format. Default is \emph{NULL}. because this is only relevant for MG-FR.
#' 
#' OUPUT
#' @returns `summary.fit()` returns a list:
#'    *`$names$indicators`: Names of the indicators 
#'    *`$names$factors`: Names of the factors 
#'    *`$seeds$random.seed`: The random starting seed (only relevant for MG-FR)
#'    *`$seeds$best.seed`: The best starting seed (only relevant for MG-FR)
#'    *`$LL`: The log-likelihood 
#'    *`$param$lambda`: Estimated loading (lambda) matrix
#'    *`$param$phi`: Estimated factor (co)variance (Phi) matrix 
#'    *`$param$theta`: Estimated unique variances (Theta) matrix 
#'    *`inv_test`: The non-invariant loading matrix based on hypothesis testing for significant loading differences, with elements `"noninv` for non-invariant loadings and 0 otherwise. This is only relevant for MG-A and MG-FR.

library(gdata) # version 3.0.1 for copying lower triangle into upper triangle to make the matrix symmetrical 
library(readr) # version 2.1.5 for reading the estimated parameters in .csv file 
library(lavaan) # version 0.6-19 for extracting the parameters from lavaan 

# summary fit function 

summary_fit <- function(fit, ngroups, nfactors, nitems, software, results.file = NULL, param.file = NULL){
  
  # add defaults 
  if(!software %in% c("lavaan", "lg", "mplus")) {stop("model software must be specified either as 'lavaan', 'lg' or 'mplus'.")}
  if(software %in% c("lavaan")) {param.file <- NULL}
  if(software %in% c("lavaan", "mplus")) {results.file <- NULL}
  
  G <- ngroups    # number of groups 
  Q <- nfactors   # number of factors 
  P <- nitems     # number of items 
  
  # names of factor covariances
  if (Q == 4) {
    cov.names <- c("F1F2", "F1F3", "F1F4", "F2F3", "F2F4", "F3F4")
  } else if (Q == 2) {
    cov.names <- c("F1F2")
  }
  
  #----------------#
  # 1. Lavaan fit  #              
  #----------------#
  
  if(software == "lavaan"){
    
    ## Extract parameter estimates
    out.fit <- lavaan::summary(fit)
    PE <- out.fit$pe 
    
    # names of items and latent variables 
    ov.ind.names <- lavaan::lavNames(PE, "ov.ind")  
    lv.names <- lavaan::lavNames(PE, "lv.regular") 
    
    # Log-likelihood
    LL <- fit@loglik$loglik
    
    # Lambda 
    lambda.est <- array(0, dim=c(P,Q,G),dimnames = list(ov.ind.names,lv.names))
    for(g in 1:G){
      lambda.est[,,g] <- matrix(PE[which(PE$op == "=~" & PE$group == as.character(g)),]$est, nrow=P, ncol=Q, dimnames = list(ov.ind.names,lv.names))
    }
    
    # Phi 
    phi.est <- array(0, dim=c(Q,Q,G),dimnames = list(lv.names,lv.names))
    phi <- lapply(lavaan::lavInspect(fit, "est"), "[[", "psi")
    for(g in 1:G){
      phi.est[,,g] <- matrix(unlist(phi[[g]]), ncol=Q, nrow=Q, dimnames = list(lv.names,lv.names))
    }
    
    # Thetas 
    theta.est <- array(0, dim=c(P,P,G),dimnames = list(ov.ind.names,ov.ind.names))
    for(g in 1:G){
      diag(theta.est[,,g]) <- PE[which(PE$op == "~~" & PE$lhs %in% ov.ind.names & PE$rhs %in% ov.ind.names & PE$group == as.character(g)),]$est
    }
  }
  
  #----------------#
  # 2. Mplus fit   #              
  #----------------#
  
  if(software == "mplus"){
    
    ## Extract parameter estimates 
    
    # read results 
    alignment_results <- suppressWarnings(readr::read_table(param.file, col_names = FALSE, show_col_types = FALSE))
    m.res <- apply(alignment_results, 1, unlist)
    m.res <- m.res[!is.na(m.res)]
    
    # names of items and latent variables 
    PE.loading <- paramExtract(fit$results$parameters$unstandardized,"loading")
    ov.ind.names  <- fit$usevariables[1:P]
    lv.names <- unique(PE.loading$paramHeader) 
    lv.names <- gsub("\\.BY", "", lv.names)
    
    # Log-likelihood 
    npar.g <- P + (P*Q) + P + Q + (Q + length(cov.names))
    LL <- m.res[(2*G*npar.g + 1):(length(m.res))][2]
    
    # Lambda
    coef <- m.res[1:(G*npar.g)]
    coef <- matrix(coef, nrow = npar.g, ncol = G, byrow=F)
    lambda.coef.g <- coef[(P+1):(P+(P*Q)),]
    lambda.est <- array(0, dim = c(P,Q,G), dimnames = list(ov.ind.names,lv.names)) 
    for(g in 1:G){
      lambda.est[,,g] <- matrix(lambda.coef.g[,g], nrow = P, ncol = Q, byrow = T)
    } 
    
    # Phi 
    if(Q == 4){
      phi.var.g <- coef[(P + (P*Q) + P + Q + 1):npar.g,][c(1,3,6,10),]
      phi.cov.g <- coef[(P + (P*Q) + P + Q + 1):npar.g,][-c(1,3,6,10),]
      
      phi.est <- array(0, dim=c(Q,Q,G), dimnames = list(lv.names,lv.names))
      for(g in 1:G){
        diag(phi.est[,,g]) <- phi.var.g[,g]
        phi.est[,,g][upper.tri(phi.est[,,g])] <- phi.cov.g[,g]
        phi.cov.g[,g] <- phi.cov.g[c(1,2,4,3,5:6),g] # reorder the factor covariances
        phi.est[,,g][lower.tri(phi.est[,,g])] <- phi.cov.g[,g]
      }
    } else if(Q == 2){
      phi.var.g <- coef[(P + (P*Q) + P + Q + 1):npar.g,][c(1,3),]
      phi.cov.g <- coef[(P + (P*Q) + P + Q + 1):npar.g,][-c(1,3),]
      
      phi.est <- array(0, dim=c(Q,Q,G), dimnames = list(lv.names,lv.names))
      for(g in 1:G){
        diag(phi.est[,,g]) <- phi.var.g[,g]
        phi.est[,,g][lower.tri(phi.est[,,g])] <- phi.cov.g[g]
        phi.est[,,g][upper.tri(phi.est[,,g])] <- phi.cov.g[g]
      }
    }
    
    # Thetas 
    theta.coef.g <- theta.coef.g <- coef[((P+(P*Q)) + 1):((P+(P*Q)) + P),]
    theta.est <- array(0, dim = c(P,P,G), dimnames = list(ov.ind.names,ov.ind.names))
    for(g in 1:G){
      diag(theta.est[,,g]) <- theta.coef.g[,g]
    }
    
    ## Mplus test for significant loading differences 
    start.approxinv.idx <- grep("APPROXIMATE MEASUREMENT INVARIANCE \\(NONINVARIANCE\\) FOR GROUPS", fit$results$output)
    approxinv.idx <- grep("Loadings for F\\d",  fit$results$output[start.approxinv.idx:length(fit$results$output)]) + start.approxinv.idx
    
    # create a matrix with the non-invariant loadings identified by Mplus
    # "noninv" for noninvariant loadings, and 0 otherwise
    noninv.lambda <- array(0, dim = c(P,Q), dimnames = list(ov.ind.names,lv.names))
    for (q in 1:Q) {
      i <- approxinv.idx[q]
      p <- 1
      while (i < (approxinv.idx[q] + P) & p <= P) {
        if (grepl("\\(",fit$results$output[[i]]))  {
          noninv.lambda[p, q] <- "noninv"
        }
        i <- i + 1
        p <- p + 1 
      } 
    }
  }
  
  #--------------------------#
  # 3. Latent Gold (LG) fit  #              
  #--------------------------# 
  
  if(software == "lg"){
    
    ## Extract parameter estimates 
    
    # read the results 
    res <- suppressWarnings(readr::read_delim(results.file, delim = ";", show_col_types = FALSE, progress = FALSE))
    param <- suppressWarnings(readr::read_table(param.file, col_names = F, show_col_types = FALSE))
    param <- as.numeric(gsub(",", ".", param$X1))

    # random seed and best start seed 
    fit.measures <- strsplit(res$OutputName[2], ";")[[1]]
    rseed <- as.numeric(gsub(",", ".", fit.measures[5]))
    best.seed <- as.numeric(gsub(",", ".", fit.measures[6]))
    
    # Log-likelihood
    LL <- as.numeric(gsub(",", ".", fit.measures[2]))
    
    # Lambda 
    npar.g <- P + (P*Q) + (Q + length(cov.names))
    coef <- param[-c(1:(P*G))]  
    coef <- matrix(coef, nrow = npar.g, ncol = G, byrow=F)
    lambda.coef.g <- coef[(P+1):(P+(P*Q)),]
    lambda.est <- array(0, dim = c(P,Q,G)) 
    for(g in 1:G){
      lambda.est[,,g] <- matrix(lambda.coef.g[,g], nrow = P, ncol = Q, byrow = F)
    } 
    
    # Phi 
    phi.coef.g <- coef[c((P+(P*Q)+1):npar.g),]
    if(Q == 4){
      phi.var.g <- phi.coef.g[c(1,5,8,10),]
      phi.cov.g <- phi.coef.g[-c(1,5,8,10),]
      
      phi.est <- array(0, dim=c(Q,Q,G))
      for(g in 1:G){
        diag(phi.est[,,g]) <- phi.var.g[,g]
        phi.est[,,g][lower.tri(phi.est[,,g])] <- phi.cov.g[,g]
        gdata::upperTriangle(phi.est[,,g]) <- gdata::lowerTriangle(phi.est[,,g], byrow=TRUE)
      }
    } else if (Q == 2){
      phi.var.g <- phi.coef.g[c(1,3),]
      phi.cov.g <- phi.coef.g[-c(1,3),]
      
      phi.est <- array(0, dim=c(Q,Q,G))
      for(g in 1:G){
        diag(phi.est[,,g]) <- phi.var.g[,g]
        phi.est[,,g][lower.tri(phi.est[,,g])] <- phi.cov.g[g]
        phi.est[,,g][upper.tri(phi.est[,,g])] <- phi.cov.g[g]
      }
    }
    
    # Thetas
    theta.coef.g <- coef[1:P,]
    theta.est <- array(0, dim = c(P,P,G))
    for(g in 1:G){
      diag(theta.est[,,g]) <- theta.coef.g[,g]
    }
    
    ## Extract the associated p-value and Wald test statistics 
    lambda.startidx <- grep("^Regression Parameters", fit[,1])
    lambda.endidx <- grep("^Variances$", fit[,1]) - 2
    lambda <- fit[c(lambda.startidx:lambda.endidx),-c(16:17)]
    colnames(lambda) <- c("lhs", "ops","rhs", "condition", "group", "coef", "s.e.", "z-value", "p-value.1", "Wald(0)", "df", "p-value.2", " Wald(=)", "df" , "p-value.3")
    
    # names of indicators, factors and groups  
    ov.ind.names  <- unique(lambda$lhs) 
    ov.ind.idx <- grep("^x", ov.ind.names) 
    ov.ind.names <- ov.ind.names[ov.ind.idx]
    
    lv.names <- unique(lambda$rhs)
    lv.names.idx <- grep("^F", lv.names)
    lv.names <- lv.names[lv.names.idx]
    
    lambda.idx <- which(lambda$lhs %in% ov.ind.names & lambda$rhs %in% lv.names)
    lambda <- lambda[ lambda.idx,]
    group.names  <- unique(lambda$group)
    
    # naming the column and rows of the matrices above
    rownames(lambda.est) <- rownames(theta.est) <- colnames(theta.est) <- ov.ind.names
    colnames(lambda.est) <- rownames(phi.est) <- colnames(phi.est) <- lv.names
    
    # extract the results of the Wald test for significant loading differences across groups (Wald(=))
    
    wald <- lambda[lambda$group == paste(group.names[1]),c(1:3,13:15)] # Wald statistics
    wald.p <- matrix(as.numeric(gsub(",", ".", wald$`p-value.3`)),nrow=P, ncol=Q, byrow=T) # p-values for the Wald tests
    
    # Bonferroni correction for multiple testing
    alpha <- 0.01/(P*Q) 
    
    # create a matrix with the non-invariant loadings identified based on the Wald tests
    # with elements "noninv" for noninvariant loadings, and 0 otherwise
    noninv.lambda <- array(0, dim = c(P,Q), dimnames = list(ov.ind.names,lv.names))
    for(q in 1:Q){
      for(p in 1:P){
        # a loading is significantly different across groups if it is below alpha 
        if(wald.p[p,q] < alpha){
          noninv.lambda[p,q] <- "noninv"
        }
      }
    }
  }
  
  #-----------------------------------------------------------------------------
  # 4. Export results   
  #-----------------------------------------------------------------------------
  
  if(software == "lavaan"){
    names <- list(indicators = ov.ind.names, factors = lv.names)
    param <- list(lambda = lambda.est, phi = phi.est, theta = theta.est)
    return(list(names = names, LL = round(LL,2), param = param))
  }
  else if(software == "mplus"){
    names <- list(indicators = ov.ind.names, factors = lv.names)
    param <- list(lambda = lambda.est, phi = phi.est, theta = theta.est)
    return(list(names = names, LL = round(LL,2), param = param, inv_test = noninv.lambda))
  }
  else if(software == "lg"){
    names <- list(indicators = ov.ind.names, factors = lv.names)
    param <- list(lambda = lambda.est, phi = phi.est, theta = theta.est)
    seeds <- list(random.seed = rseed, best.seed = best.seed)
    return(list(names = names, seeds = seeds, LL = round(LL,2), param = param, inv_test = noninv.lambda))
  }
}

