#' @description
#' `print_model()` prints the model syntax for MG-CFA and MG-EFA in lavaan, and for multigroup alignment (MG-A) in Mplus. 
#' 
#' INPUT 
#' @param lambda The true loading matrix 
#' @param ngroups The number of groups 
#' @param nfactors The number of factors
#' @param nitems The number of items
#' @param nindicators The number of indicators per factor, which is only used for MG-CFA. Default is NULL.
#' @param model A list of arguments about the model:
#'    * `software` The software used to estimate the models: `"lavaan"` for MG-CFA and MG-EFA or `"mplus"` for MG-A.
#'    * `method` The model type: `"CFA"`, `"EFA"`, or `"alignment"`.
#'    * `misspecified` Specifies whether the model should be misspecified, which is only relevant for MG-CFA. Default is \emph{FALSE}.
#' @param rotation Simple structure rotation criterion, which is only relevant for MG-EFA and MG-A. Default is NULL. 
#'
#' OUPUT
#' @returns `print_model()` returns the model syntax. For MG-EFA with target rotation, it also prints the target matrix. For MG-A, it also returns a variable statement needed for Mplus.


print_model <- function(lambda, ngroups, nfactors, nitems, nindicators = NULL, model = list(software, method, misspecified = FALSE), rotation = NULL){
  
  # check arguments and add defaults
  if(!model$software %in% c("lavaan", "mplus")) {stop("model software must be specified either as 'lavaan' or 'mplus'")}
  if(model$method %in% c("EFA", "alignment") & is.null(rotation)) {stop("rotation must be specified either as 'oblimin', 'geomin', 'target', 'refined-target' or 'refinedtarget'")}
  if(model$method == "CFA" & is.null(nindicators)){stop("number of indicators needs to be specified for CFA in the nindicators argument")}
  if(is.null(model$misspecified)){misspecified <- FALSE}
  if(model$method %in% c("EFA", "alignment")){model$misspecified <- FALSE}
  if(model$method %in% c("EFA", "alignment")){nindicators <- NULL}
  if(model$method == "CFA"){rotation <- NULL}
  
  # ---------------------------------------------------
  # 1. Extract parameters  
  # ---------------------------------------------------
  
  P <- nitems                      # number of items 
  Q <- nfactors                    # number of factors 
  G <- ngroups                     # number of groups 
  ov.ind.names <- rownames(lambda) # names of items 
  lv.names <- colnames(lambda)     # names of factors 
  
  # binary matrix of relevant loadings across groups 
  binary.lambda <- array(0, dim = c(P,Q), dimnames = list(ov.ind.names,lv.names))
  for(g in 1:G){
    for(q in 1:Q){
      for(p in 1:P){
        if(lambda[p,q,g] != 0){
          binary.lambda[p,q] <- 1
        }
      }
    }
  }
  
  # binary matrix of relevant loadings for each group  
  binary.lambda.g <- array(0, dim = c(P,Q, G), dimnames = list(ov.ind.names,lv.names))
  for(g in 1:G){
    for(q in 1:Q){
      for(p in 1:P){
        if(lambda[p,q,g] != 0){
          binary.lambda.g[p,q,g] <- 1
        }
      }
    }
  }
  
  #------------------------------------------------
  # 2. Generate model syntax
  # ------------------------------------------------
  
  # ----------
  # Lavaan    
  # ----------
  
  if(model$software == "lavaan" & model$method == "CFA"){
    
    if(model$misspecified){
      
      # 2.1  misspecified MG-CFA 
      
      # binary matrix without any loading differences, which is used to construct the misspecified MG-CFA
      baselambda <- matrix(rep(c(rep(1,nindicators), rep(0,P)), times= Q)[1:(Q*P)],nrow = P, ncol = Q, dimnames = list(ov.ind.names,lv.names))
      
      cfa.mdl <- ""
      cfa.mdl <- paste(cfa.mdl, "\n", sep = "")
      for(q in 1:Q){
        formula_string <- c()
        for(p in 1:P){
          if (baselambda[p,q] == 1){
            formula_string <-  c(formula_string,paste(rownames(binary.lambda)[p], sep = " "))
          }
        }
        cfa.mdl <- paste(cfa.mdl,paste(lv.names[q], "=~", paste(formula_string, collapse= " + ")), "\n", sep = "")
      }
    }
    else{
      
      # 2.2 correctly specified MG-CFA 
      
      # cfa.mdl <- character(G)
      # for(g in 1:G){
      #   cfa.mdl[g] <- paste("\ngroup: ", g, "\n", sep = "")
      #   for(q in 1:Q){
      #     # marker variable loading ("1" in lambda) 
      #     marker <- paste0("1", "*", ov.ind.names[lambda[, q,g] == "1"])
      #     # free loadings (anything that is not "1" or "0" in lambda) 
      #     free.param <- ov.ind.names[lambda[, q,g] != "0"  & lambda[,q,g] != "1"]
      #     # fixed-to-zero loadings
      #     fixed.param <- paste0("0*",ov.ind.names[lambda[, q,g] == "0"])
      #     cfa.mdl[g] <- paste(cfa.mdl[g], lv.names[q], "=~", paste(c(marker,free.param, fixed.param), collapse = " + "), "\n", sep = "")
      #   }
      # }
      # cfa.mdl <- paste(cfa.mdl, collapse = "")
      
      cfa.mdl <- character(G)
      for(g in 1:G){
        cfa.mdl[g] <- paste("\ngroup: ", g, "\n", sep = "")
        for(q in 1:Q){
          # free loadings (anything that is not "0" in lambda) 
          free.param <- ov.ind.names[lambda[, q,g] != "0"]
          # fixed-to-zero loadings
          fixed.param <- paste0("0*",ov.ind.names[lambda[, q,g] == "0"])
          cfa.mdl[g] <- paste(cfa.mdl[g], lv.names[q], "=~", paste(c(free.param, fixed.param), collapse = " + "), "\n", sep = "")
        }
      }
    }
  }
  
  # 2.3 MG-EFA
  
  if(model$software == "lavaan" & model$method == "EFA"){
    
    efa.mdl <- ""
    efa.mdl <- paste(efa.mdl, "\n ", sep = "")
    formula_string <- c()
    for(q in 1:Q){
      formula_string <- c(formula_string,paste0("efa(\"set1\")*", lv.names[q]))
    }
    paste(formula_string, collapse =" + ")
    efa.mdl <- paste(efa.mdl,paste(paste(formula_string, collapse =" + "), "=~", paste(ov.ind.names, collapse= " + ")), "\n", sep = "")
    
    # target matrix (with zero target values for the zero loadings)
    if(rotation %in% c("target", "refined-target", "refinedtarget")){
      TARGET.mat <- target_mat(lambda = lambda, rotation = rotation)
    } 
  }
  
  # ----------
  # Mplus 
  # ----------
  
  # 2.5 Alignment model (MG-A)
  
  if(model$software == "mplus" & model$method == "alignment"){
    
    # number of factors and items specified in the typical way of Mplus 
    mplus.items <- paste0(ov.ind.names[1], "-", ov.ind.names[length(ov.ind.names)])
    mplus.factors <- paste0(lv.names[1], "-", lv.names[length(lv.names)])
    
    # group labels 
    group.names <- paste0("G", 1:G)
    group.values <- seq(1,G)
    mplus.group.labels <- c()
    for(g in 1:G){
      mplus.group.labels <- paste(mplus.group.labels, paste0(group.values[g], "=", group.names[g]))
    }
    mplus.group.labels <- sub("^ ", "", mplus.group.labels)
    
    # variable statement 
    mplus.variable <- paste("USEVARIABLES = group", paste0(mplus.items, ";"), "GROUPING = ", paste0("group(",mplus.group.labels, ");"))
    
    # alignment syntax 
    
    if(rotation %in% c("oblimin","geomin")){
      
      mplus.mdl <- paste(mplus.factors, "BY", paste0(mplus.items, "(*1);"))
      
    }else if(rotation == "target"){
      mplus.mdl <- c()
      for(q in 1:Q){
        char <- 0 
        formula_string <- c()
        for(p in 1:P){
          if(char > 60){
            formula_string <- c(formula_string, "\n")
            char <- 0
          }
          if(binary.lambda[p,q] == 1){
            formula_string <-  c(formula_string, paste(rownames(binary.lambda)[p], sep = " "))
            char <- char+3
          }
          else if(binary.lambda[p,q] == 0){
            formula_string <-  c(formula_string, paste0(rownames(binary.lambda)[p], "~0"))
            char <- char+5
          }
        }
        mplus.mdl <- paste(mplus.mdl,paste(lv.names[q], "BY", paste(formula_string, collapse= " ")), "(*1);", "\n", sep = "")
      }
      mplus.mdl <- substring(mplus.mdl, 1, nchar(mplus.mdl) - 1)
    } else if(rotation %in% c("refinedtarget", "refined-target")){
      
      mplus.mdl.g <- vector("list", length = G)
      for(g in 1:G){
        for(q in 1:Q){
          char <- 0 
          formula_string <- c()
          for(p in 1:P){
            if(char > 60){
              formula_string <- c(formula_string, "\n")
              char <- 0
            }
            if(binary.lambda.g[p,q,g] == 1){
              formula_string <-  c(formula_string, paste(rownames(binary.lambda.g)[p], sep = " "))
              char <- char+3
            }
            else if(binary.lambda.g[p,q,g] == 0){
              formula_string <-  c(formula_string, paste0(rownames(binary.lambda.g)[p], "~0"))
              char <- char+5
            }
          }
          mplus.mdl.g[[g]] <- paste(mplus.mdl.g[[g]],paste(lv.names[q], "BY", paste(formula_string, collapse= " ")), "(*1);", "\n", sep = "")
        }
        mplus.mdl.g[[g]] <- substring(mplus.mdl.g[[g]], 1, nchar(mplus.mdl.g[[g]]) - 1)
      }
      
      mplus.mdl <- c()
      for(g in 1:G){
        if(g == 1){
          mplus.mdl <- mplus.mdl.g[[g]]
        }
        else if(g > 1){
          mplus.mdl <- paste0(mplus.mdl, "\nMODEL ", group.names[g], ": ",  mplus.mdl.g[[g]])
        }
      }
    }
  }
  
  # ---------------------------------
  # 3. Export model syntax 
  # ---------------------------------
  
  if(model$software == "lavaan" & model$method == "CFA") {
    return(list(syntax = cfa.mdl))
  }
  if(model$software == "lavaan" & model$method == "EFA") {
    if(rotation %in% c("oblimin", "geomin")) {
      return(list(syntax = efa.mdl))
    }
    else if(rotation %in% c("target", "refined-target", "refinedtarget")) {
      return(list(syntax = efa.mdl, target.mat = TARGET.mat))
    }
  }
  if(model$software == "mplus" & model$method == "alignment") {
    return(list(variable.statement = mplus.variable, syntax = mplus.mdl))
  }
}







