#' @description
#' `print_mgfr()` prints the model syntax for MG-FR in Latent Gold according to a template syntax.
#' 
#' INPUT  
#' @param nfactors The number of factors 
#' @param nitems The number of items 
#' @param A.weight The weight for the agreement criterion. NOTE we use the Generalized Procustes as the agreement criterion. 
#' @param rotation The oblique simple structure rotation criterion. It can be `"geomin"`, `"oblimin"`, `"target"`, or `"refinedtarget"`/`"refined-target"` for refined target rotation.
#' @param rotation.args The list of arguments for the rotation
#'   * `geomin.epsilon`: The small value added in geomin to help minimize the criterion and reduce the number of local minima. Note that we use the default of lavaan, which is 0.001. 
#'   * `rstarts`: The number of random starts. Note that we use the default of Mplus and lavaan, which is 30. 
#'   * `max.iter`: The number of maximum iterations used for the rotation. Default is 25 in Latent Gold.
#' @param seed The random seed for generating random starts. Default is 0. 
#' @param data.file The path file indicating where the data will be saved as a `".txt"` file 
#' @param target.file The path file indicating where the target matrix will be saved as a `".txt"` file . Default is \emph{NULL}. NOTE this is only relevant for `"target"`, or `"refinedtarget"` rotation. 
#' @param syntax.file The path file indicating where the model syntax will be saved as a `".lgs"` file. 
#' @param results.file The path file indicating where the model statistics will be saved as a`".csv"` file.
#' @param param.file The path file indicating where the estimated parameters will be saved as a`".csv"` file.
#' @param save The argument that indicates whether to export the model syntax. Default is \emph{FALSE}.
#' 
#' OUTPUT 
#' @returns `print_mgfr()` returns the model syntax 


print_mgfr <- function(nfactors, nitems, A.weight, rotation, rotation.args = list(geomin.epsilon = 0.001, rstarts = 30, max.iter = 25), seed = 0, data.file, target.file = NULL, syntax.file, results.file, param.file, save = FALSE){
  
  # add defaults 
  if(is.null(save)){save <- FALSE}
  if(is.null(rotation.args$rstarts)){rotation.args$rstarts <- 30}
  if(is.null(rotation.args$max.iter)){rotation.args$max.iter <- 25}
  if(is.null(seed)){seed <- 0}
  if(rotation %in% c("target", "refinedtarget", "refined-target")) {if (is.null(target.file)) {stop("target file must be specified")}}
  if(rotation == "geomin"){if(is.null(rotation.args$geomin.epsilon)){rotation.args$geomin.epsilon <- 0.001}}  
  
  if(rotation %in% c("target", "refinedtarget", "refined-target")){
    
    # --------------------------------------
    # Target or Refined target rotation
    # --------------------------------------
    
    # read mgfr template syntax for target or refined target rotation 
    if(nfactors == 4 & nitems == 20) {
      model.syntax <- readLines("model/mgfr_template_syntax/mgfr_template_Q4_P20_target_procrustes.lgs")
    } else if(nfactors == 2 & nitems == 10){
      model.syntax <- readLines("model/mgfr_template_syntax/mgfr_template_Q2_P10_target_procrustes.lgs") 
    }
    
    # add user defined elements
    model.syntax <- gsub(pattern = "\\{\\{seed\\}\\}", replacement = seed, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{weight\\}\\}", replacement = A.weight, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{rotation\\}\\}", replacement = "target", x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{max.iter\\}\\}", replacement = rotation.args$max.iter, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{rstarts\\}\\}", replacement = rotation.args$rstarts, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{delta\\}\\}", replacement = "", x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{data.file\\}\\}", replacement = data.file, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{target.file\\}\\}", replacement = target.file, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{results.file\\}\\}", replacement = results.file, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{param.file\\}\\}", replacement = param.file, x = model.syntax)
    
  } else if(rotation %in% c("oblimin", "geomin")){
    
    # --------------------------------------------
    # Other rotations (i.e., oblimin and geomin)
    # --------------------------------------------
    
    # read mgfr template syntax for all other rotations
    if(nfactors == 4 & nitems == 20) {
      model.syntax <- readLines("model/mgfr_template_syntax/mgfr_template_Q4_P20_procrustes.lgs")
    } else if(nfactors == 2 & nitems == 10){
      model.syntax <- readLines("model/mgfr_template_syntax/mgfr_template_Q2_P10_procrustes.lgs")
    }
    
    # add user defined elements 
    model.syntax <- gsub(pattern = "\\{\\{seed\\}\\}", replacement = seed, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{weight\\}\\}", replacement = A.weight, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{rotation\\}\\}", replacement = rotation, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{max.iter\\}\\}", replacement = rotation.args$max.iter, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{rstarts\\}\\}", replacement = rotation.args$rstarts, x = model.syntax)
    
    # if rotation is geomin, then specify the small value for the geomin criterion (i.e., geomin epsilon)
    if(rotation == "geomin" & !is.null(rotation.args$geomin.epsilon)){
      model.syntax <- gsub(pattern = "\\{\\{delta\\}\\}", replacement = paste0("delta=", rotation.args$geomin.epsilon), x = model.syntax)
    }else{
      model.syntax <- gsub(pattern = "\\{\\{delta\\}\\}", replacement = "", x = model.syntax)
    }
    
    model.syntax  <- gsub(pattern = "\\{\\{data.file\\}\\}", replacement = data.file, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{results.file\\}\\}", replacement = results.file, x = model.syntax)
    model.syntax <- gsub(pattern = "\\{\\{param.file\\}\\}", replacement = param.file, x = model.syntax)
    
  }
  
  # --------------------------------------
  # Export results 
  # --------------------------------------
  
  if(save){
    write.table(model.syntax, file = syntax.file, sep =" " ,append = F, row.names = F, col.names = F, quote = F)
  }
  
  return(model.syntax)
}




