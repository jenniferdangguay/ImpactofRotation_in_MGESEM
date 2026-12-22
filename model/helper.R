# helper functions used for the simulation studies 

# ------------------------------------------------------------
# function to transform a character matrix into numeric 
# ------------------------------------------------------------
to_numeric <- function(char.matrix, ngroups) {
  num.matrix <- lapply(1:dim(char.matrix)[3], function(x) {
    matrix(as.numeric(char.matrix[, , x]), nrow = dim(char.matrix)[1])
  })
  num.array <- array(unlist(num.matrix), dim = c(dim(char.matrix)[1:2], ngroups))
  return(num.array)
}

# --------------------------------------------------------------------
# function to print lambda as a matrix from the model fit of lavaan 
# --------------------------------------------------------------------
lambda_as_matrix <- function(fit, ngroups, nfactors, nitems, ov.ind.names, lv.names){
  lambda.list <- lapply(lavInspect(fit, "est"), "[[", "lambda")
  lambda.list <- lapply(lambda.list, function(x) x[ov.ind.names,])
  lambda.mat <- array(0,dim=c(nitems, nfactors, ngroups), dimnames = list(ov.ind.names, lv.names))
    for(i in 1:length(lambda.list)){
      lambda.mat[,,i] <- lambda.list[[i]]
    }
  return(lambda.mat)
}

# ----------------------------------------------------------
# function to convert phi from a list to a matrix 
# ----------------------------------------------------------
phi_list2mat <- function(phi.list){
  G <- length(phi.list)
  Q <- ncol(phi.list[[1]])
  lv.names <- colnames(phi.list[[1]])
  
  phi.mat <- array(0,dim=c(Q,Q,G), dimnames = list(lv.names,lv.names))
  for(i in 1:length(phi.list)){
    phi.mat[,,i] <- phi.list[[i]]
  }
  return(phi.mat)
}

# ----------------------------------------------------------
# function to convert phi from a matrix to a list 
# ----------------------------------------------------------
phi_mat2list <- function(phi.mat){
  phi.list <- lapply(seq(dim(phi.mat)[3]), function(x) phi.mat[,,x])
  for(i in 1:length(phi.list)){
    names(phi.list)[i] <- paste(i)
  }
  return(phi.list)
}

# ----------------------------------------------------------
# function to convert theta from a matrix to a list 
# ----------------------------------------------------------
theta_mat2list <- function(theta.mat){
  theta.list <- lapply(seq(dim(theta.mat)[3]), function(x) theta.mat[,,x])
  return(theta.list)
}

# ----------------------------------------------------------
# function to convert theta from a list to a matrix 
# ----------------------------------------------------------
theta_list2mat <- function(theta.list){
  G <- length(theta.list)
  P <- ncol(theta.list[[1]])
  ov.names <- colnames(theta.list[[1]])
  
  theta.mat <- array(0,dim=c(P,P,G), dimnames = list(ov.names,ov.names))
  for(i in 1:length(theta.list)){
    theta.mat[,,i] <- theta.list[[i]]
  }
  return(theta.mat)
}

# ------------------------------------------------------------------
# function to create empty lists of all the models 
# ------------------------------------------------------------------
init_list <- function(model.names) {
  list <- vector("list", length = length(model.names))
  names(list) <- model.names
  return(list)
}

#--------------------------------------------------------------------
# function to create a (partially specified) target matrix 
#--------------------------------------------------------------------

# target matrix with elements: 
# NA for non-zero loadings 
# 0  for zero loadings 

target_mat <- function(lambda, rotation = "target"){
  
  G <- dim(lambda)[3]
  Q <- ncol(lambda)
  P <- nrow(lambda)
  
  # add default 
  if(is.null(rotation)){rotation <- "target"} 
  
  if(rotation == "target"){
    # target rotation with one overall target matrix for all groups
    target.mat <- array(0, dim = c(P,Q))
    for(g in 1:G){
      for(q in 1:Q){
        for(p in 1:P){
          if(lambda[p,q,g] != 0){
            target.mat[p,q] <- NA
          }
        }
      }
    }
  } else if(rotation %in% c("refined-target", "refinedtarget")){
    # refined target rotation with group-specific target matrices 
    target.mat <- array(0, dim = c(P,Q,G))
    for(g in 1:G){
      for(q in 1:Q){
        for(p in 1:P){
          if(lambda[p,q,g] != 0){
            target.mat[p,q,g] <- NA
          }
        }
      }
    }
  }
  return(target.mat = target.mat)
}



