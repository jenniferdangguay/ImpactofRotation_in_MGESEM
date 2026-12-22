# This script contains the functions used to export the results of the models 

# ------------------------------------------------------------------------------
# function to export the output and measurement parameter estimates of MG-EFA
# and MG-CFA
# ------------------------------------------------------------------------------

export_lavaan_mdl <- function(fit, lambda, phi, theta, output.file, param.file){
  
  P <- nrow(lambda)     # number of items 
  Q <- ncol(lambda)     # number of factors 
  G <- dim(lambda)[3]   # number of groups 
  
  # export summary output (containing fit measures)
  if(!file.exists(output.file)){
    summary.text <- capture.output(lavaan::summary(fit, fit.measures = T))
    writeLines(summary.text, con = output.file) 
  }
  
  # export parameter estimates into a file 
  # the estimates are arranged per group
  # e.g., estimated loadings, factor covariances, factor variances, unique variances and regression parameters appear for group 1, then group 2, etc. 
  lambda.est <- lapply(seq(dim(lambda)[3]), function(x) lambda[ , , x])
  lv.cov.est <- lapply(seq(dim(phi)[3]), function(x) phi[ , , x][lower.tri(phi[ , , x], diag = FALSE)])
  lv.var.est <- lapply(seq(dim(phi)[3]), function(x) diag(phi[ , , x]))
  theta.list <- lapply(seq(dim(theta)[3]), function(x) theta[ , , x])
  theta.est <- lapply(theta.list, function(x) diag(x))
  
  param.est <- vector("list", length = G)
  for(g in 1:G){
    param.est[[g]] <- unlist(c(lambda.est[[g]],lv.cov.est[[g]], lv.var.est[[g]], theta.est[[g]]))
  }
  param.est <- unlist(param.est)
  
  write.table(param.est, file = param.file,  sep = "\t", quote = F, col.names = F, row.names = F)
}

# ------------------------------------------------------------------------------
# function to export the structural relation estimates for each method 
# ------------------------------------------------------------------------------

export_beta <- function(beta, param.file){
  
  Q <- ncol(beta)               # number of factors 
  G <- dim(beta)[3]             # number of groups 

  # export the estimated regression parameters into a file 
  # the estimates are arranged per group
  # e.g., B1,B2,B3,B4 appears for group 1, then group 2 etc. 
  beta.mat.list <- lapply(seq(dim(beta)[3]), function(x) beta[ , , x])
  beta.est.list <- lapply(beta.mat.list, function(x) x[x != 0])
  beta.est <- unlist(beta.est.list)
  
  write.table(beta.est, file = param.file,  sep = "\t", quote = F, col.names = F, row.names = F)
}

