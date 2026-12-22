#' @description
#' `do_efa()` is a wrapper function to estimate MG-EFA with rotation per group using lavaan in R
#' 
#' INPUT
#' @param data The simulated data 
#' @param lambda The true loading matrix 
#' @param ngroups The number of groups 
#' @param nfactors The number of factors 
#' @param nitems The number of items 
#' @param rotation The oblique simple structure rotation criterion. It can be `"geomin"`, `"oblimin"`, `"target"`, or `"refinedtarget"`/`"refined-target"` for refined target rotation. 
#' @param rotation.args The list of arguments for the rotation
#'   * `geomin.epsilon`: The small value added in geomin to help minimize the criterion and reduce the number of local minima. Default is 0.001. 
#'   * `rstarts`: The number of random starts. Default is 30. 
#' 
#' OUTPUT 
#' @returns `do_efa()` returns the model fit 

library(lavaan)          # version 0.7-3

do_efa <- function(data, lambda, ngroups, nfactors, nitems, rotation, rotation.args = list(geomin.epsilon = 0.001, rstarts = 30)){
  
  G <- ngroups   # number of groups 
  Q <- nfactors  # number of factors              
  P <- nitems    # number of items 
  
  # add defaults 
  if(is.null(rotation.args$rstarts)){rotation.args$rstarts <- 30}
  if(rotation == "geomin"){
    if(is.null(rotation.args$geomin.epsilon)){rotation.args$geomin.epsilon <- 0.001}}  
  
  # print model syntax
  efa.mdl <- print_model(lambda = lambda, ngroups = ngroups, nfactors = nfactors, nitems = nitems, nindicators = NULL, model = list(software = "lavaan", method ="EFA", misspecified = F), rotation = rotation)
  
  # MG-EFA with rotation per group
  if(rotation == "oblimin"){
    # oblimin rotation 
    efa.fit <- lavaan::sem(efa.mdl$syntax, data = data, rotation = rotation, group = "group", rotation.args = list(order.lv.by = "none", rstarts = rotation.args$rstarts))
    
  } else if(rotation == "geomin"){
    # geomin rotation
    efa.fit <- lavaan::sem(efa.mdl$syntax, data = data, rotation = rotation, group = "group", rotation.args = list(order.lv.by = "none", geomin.epsilon = rotation.args$geomin.epsilon, rstarts = rotation.args$rstarts))
    
  } else if(rotation == "target"){
    # target rotation 
    efa.fit <- lavaan::sem(efa.mdl$syntax, data = data, rotation = "target", group = "group", rotation.args = list(order.lv.by = "none", target = efa.mdl$target.mat, rstarts = rotation.args$rstarts))
    
  } else if(rotation %in% c("refined-target", "refinedtarget")){
    # refined target rotation 
    # - to conduct a refined target rotation, we only need to specify the group-specific target matrices in a list  
    target.mat.list <- lapply(seq(dim(efa.mdl$target.mat)[3]), function(x) efa.mdl$target.mat[,,x]) 
    efa.fit <- lavaan::sem(efa.mdl$syntax, data = data, rotation = "target", group = "group", rotation.args = list(order.lv.by = "none", target = target.mat.list, rstarts = rotation.args$rstarts))
  }
  
  return(fit = efa.fit)
}


