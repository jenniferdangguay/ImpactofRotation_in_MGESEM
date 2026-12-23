#' @description
#' `do_mgfr()` is a wrapper function to estimate MG-FR in Latent Gold (LG).
#' 
#' INPUT
#' @param data The simulated data 
#' @param lambda The true loading matrix 
#' @param ngroups The number of groups 
#' @param nfactors The number of factors
#' @param nitems The number of items
#' @param A.weight The weight for the agreement criterion. NOTE we use the Generalized Procustes as the agreement criterion. 
#' @param rotation The oblique simple structure rotation criterion. It can be `"geomin"`, `"oblimin"`, `"target"`, or `"refinedtarget"`/`"refined-target"` for refined target rotation.
#' @param rotation.args The list of arguments for the rotation
#'   * `geomin.epsilon`: The small value added in geomin to help minimize the criterion and reduce the number of local minima. Note that we use the default of lavaan, which is 0.001. 
#'   * `rstarts`: The number of random starts. Note that we use the default of lavaan and Mplus, which is 30. 
#'   * `max.iter`: The number of maximum iterations used for the rotation. Default is 25 in Latent Gold
#' @param seed The random seed for generating random starts. Default is 0. 
#' @param data.file The path file indicating where the data should be saved as a `".txt"` file 
#' @param output: List of output files: 
#' * `syntax.file` The path file indicating where the model syntax will be saved as a `".lgs"` file. 
#' * `target.file` The path file indicating where the target matrix (with `"."` for unspecified elements and `"0"` for zero target values) will be saved as a `".txt"` file . Default is \emph{NULL}. NOTE this is only relevant for `"target"` or `"refinedtarget"` rotation.
#' * `model.file`  The path file indicating where the output will be saved as a `".txt"` file. 
#' * `results.file` The path file indicating where the model statistics will be be saved as a`".csv"` file.
#' * `param.file` The path file indicating where the estimated parameters will be be saved as a`".csv"` file.

#' OUPUT
#' @returns `do_mgfr()` returns the model fit.

do_mgfr <- function(data, lambda, ngroups, nfactors, nitems, A.weight, rotation, rotation.args = list(geomin.epsilon = 0.001, rstarts = 30, max.iter = 25), seed = 0, data.file, output = list(syntax.file, target.file = NULL, model.file, results.file, param.file)){
  
  G <- ngroups  # number of groups 
  Q <- nfactors # number of factors 
  P <- nitems   # number of items 
  
  # add defaults 
  if(is.null(rotation.args$rstarts)){rotation.args$rstarts <- 30}
  if(is.null(rotation.args$max.iter)){rotation.args$max.iter <- 25}
  if(is.null(seed)){seed <- 0}
  if(rotation %in% c("target", "refinedtarget", "refined-target")) {if (is.null(output$target.file)) {stop("target file must be specified")}}
  if(rotation == "geomin"){if(is.null(rotation.args$geomin.epsilon)){rotation.args$geomin.epsilon <- 0.001}}  
  
  # if data file does not yet exist, create a data file 
  if(!file.exists(data.file)){
    write.table(data, file = data.file, sep ="," ,row.names = F, col.names = T)
  }
  
  # create model syntax 
  print_mgfr(nfactors = Q,
             nitems = P,
             rotation = rotation, 
             A.weight = A.weight, 
             rotation.args = rotation.args,
             seed = seed,
             data.file =  gsub("temp_mgfr/", "", data.file),
             target.file = gsub("temp_mgfr/", "", output$target.file),
             syntax.file = output$syntax.file,
             results.file = gsub("temp_mgfr/", "", output$results.file),
             param.file = gsub("temp_mgfr/", "", output$param.file),
             save = TRUE)
  
  # generate target matrix 
  if(rotation == "target"){
    
    # one target matrix for ALL groups
    target.mat <- target_mat(lambda, rotation = "target")
    target.mat[is.na(target.mat)] <- "."
    write.table(target.mat,file = output$target.file, sep =" " ,row.names = F, col.names = F, quote = F)
    
  } else if (rotation %in% c("refinedtarget", "refined-target")){
    
    # group-specific target matrices 
    target.mat <- target_mat(lambda, rotation = "refinedtarget")
    target.mat[is.na(target.mat)] <- "."
    write.table(target.mat[,,1],file = output$target.file, sep =" " ,row.names = F, col.names = F, quote = F)
    for(g in 2:G){
      target.mat2 <- NULL
      blank.line <- matrix("", nrow = 1, ncol = Q)
      target.mat2 <- rbind(blank.line,target.mat[,,g])
      write.table(target.mat2,file = output$target.file, sep =" " ,append = T, row.names = F, col.names = F, quote = F)
    }
    
  }
  
  # paths 
  exe <- "C:/Program Files/LatentGOLD6.1/lg61.exe" # LG software location 
  inp <- output$syntax.file # MG-FR input syntax for LG
  out <- output$model.file # output file that stores the results 
  
  exe <- normalizePath(exe, winslash = "/")
  inp <- normalizePath(inp, winslash = "/")
  out <- normalizePath(out, mustWork = FALSE, winslash = "/")
  
  command <- paste0(
    '"', exe, '"',
    ' "', inp, '"',
    " /b ", " /o ", '"', out, '"'
  )
  
  # call on LG to estimate the model and export output 
  system(command, wait = TRUE)
  
  # check that the output file exist 
  #file.exists(out)
  
  # return the results from output file 
  mgfr.fit <- read.delim(output$model.file, header = F, fill = T, col.names = 1:17)
  return(fit = mgfr.fit)
}




