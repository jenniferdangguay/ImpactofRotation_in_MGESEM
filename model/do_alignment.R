#' @description
#' `do_alignment()` is a wrapper function to estimate the multigroup alignment (MG-A) from Mplus in R using the Mplus Automation package.
#' 
#' INPUT  
#' @param data The simulated data 
#' @param lambda The true loading matrix 
#' @param ngroups The number of groups 
#' @param nfactors The number of factors 
#' @param nitems The number of items 
#' @param rotation The oblique simple structure rotation criterion. It can be `"geomin"`, `"oblimin"`, `"target"`, or `"refinedtarget"`/`"refined-target"` for refined target rotation. 
#' @param rotation.args The list of arguments for the rotation
#'   * `geomin.epsilon`: The small value added in geomin to help minimize the criterion and reduce the number of local minima. Note that we use the default of lavaan, which is 0.001. 
#'   * `astarts`: The number of random starts for the alignment (and rotation) optimization. Default is 30. 
#' @param output The list of output files:
#'   * `model.file`: The path file indicating where the model syntax/input will be saved as `".inp"`
#'   * `param.file`: The path file indicating where the estimated parameters will be saved as `".csv"`.
#' 
#' OUTPUT 
#' @returns `do_alignment()` returns the model fit

library(MplusAutomation) # version 1.2 (downloaded from https://michaelhallquist/MplusAutomation@821011d451728da4f49bc539cad8cf685e723b8c)

do_alignment <- function(data, lambda, ngroups, nfactors, nitems, rotation, rotation.args = list(geomin.epsilon = 0.001, astarts = 30), output = list(model.file, param.file)){
  
  # add defaults 
  if(is.null(rotation.args$astarts)){rotation.args$astarts <- 30}
  if(rotation == "geomin"){
    if(is.null(rotation.args$geomin.epsilon)){rotation.args$geomin.epsilon <- 0.001}}  
  
  # print model syntax 
  m.mdl <- print_model(lambda = lambda, ngroups = ngroups, nfactors = nfactors, nitems = nitems, nindicators = NULL, model = list(software = "mplus", method ="alignment", misspecified = F), rotation = rotation)
  
  # prepare syntax for MG-A
  if(rotation == "oblimin"){
    # MG-A + oblimin rotation
    alignment.mdl <- MplusAutomation::mplusObject(
      TITLE =     paste0("Run alignment with ", rotation, " rotation;"),
      VARIABLE =  paste(m.mdl$variable.statement),
      MODEL= paste(m.mdl$syntax),
      ANALYSIS =  paste0("ROTATION = ", rotation, "; ALIGNMENT = fixed; ", "ASTARTS = ", rotation.args$astarts, ";"),
      OUTPUT = "align;",
      SAVEDATA =  paste0("RESULTS ARE ", output$param.file, ";"),
      rdata = data
    )
  } else if(rotation == "geomin"){
    # MG-A + geomin rotation
    alignment.mdl <- MplusAutomation::mplusObject(
      TITLE =     paste0("Run alignment with ", rotation, " rotation;"),
      VARIABLE =  paste(m.mdl$variable.statement),
      MODEL= paste(m.mdl$syntax),
      ANALYSIS = paste0("ROTATION = ", rotation, " (", rotation.args$geomin.epsilon, ") ", "; ALIGNMENT = fixed; ", "ASTARTS = ", rotation.args$astarts, ";"),
      OUTPUT = "align;",
      SAVEDATA =  paste0("RESULTS ARE ", output$param.file, ";"),
      rdata = data
    )
  }
    else if(rotation %in% c("target", "refinedtarget", "refined-target")){    
      # MG-A + target or refined target rotation
      # note that a different syntax (in the MODEL statement) is used for target and refined target rotation (with the same target values for all groups or group-specific targets, respectively)
      alignment.mdl <- MplusAutomation::mplusObject(
        TITLE =     paste0("Run alignment with ", rotation, " rotation;"),
        VARIABLE =  paste(m.mdl$variable.statement),
        MODEL= paste(m.mdl$syntax),
        ANALYSIS =  paste0("ROTATION = ", "target", "; ALIGNMENT = fixed; ", "ASTARTS = ", rotation.args$astarts, ";"),
        OUTPUT = "align;",
        SAVEDATA =  paste0("RESULTS ARE ", output$param.file, ";"),
        rdata = data
      )
  }
  
  # run model in Mplus and save results in R 
  alignment.fit <- MplusAutomation::mplusModeler(alignment.mdl, modelout = output$model.file, run=T)
  
  return(fit = alignment.fit) 
}



