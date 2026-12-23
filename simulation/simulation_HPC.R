# This script is used to conduct the simulation studies for MG-CFA, MG-EFA and
# MG-A (based on equal and unequal group sizes).

# Note that for these methods it was possible to run the simulation on a
# high performance computer (HPC) but not for MG-FR. A separate script was used
# for MG-FR.

# Mplus version 8.11 was used to estimate MG-A.

# Args <- commandArgs(TRUE)
# d_min <- as.integer(Args[1])
# d_max <- as.integer(Args[2])

library(lavaan)          # version 0.7-3
library(MplusAutomation) # version 1.2 (downloaded from https://michaelhallquist/MplusAutomation@821011d451728da4f49bc539cad8cf685e723b8c)
library(matrixcalc)      # version 1.0-6; used for checking whether a matrix is positive definite 
library(utils)           # version 4.5.1; used for storing the results of lavaan 

#setwd("/lustre1/scratch/372/vsc37254/ImpactofRotation_in_MGESEM/")

# call on functions 
source("model/do_efa.R")                                    # wrapper function for MG-EFA with rotation per group
source("model/do_alignment.R")                              # wrapper function for Multigroup alignment (MG-A)
source("model/summary_fit.R")                               # prints the estimated parameters of MG-A/MG-EFA in a uniform way
source("model/factor_rescale_marker_variable.R")            # rescales MG-EFA (and MG-CFA) using the marker variable loadings    
source("model/factor_rescale_mean_unit_variance.R")         # rescales the true and estimated parameters so that the mean factor variances are 1
source("model/factor_reorder.R")                            # reorders the factors according to the best factor permutation per group
source("model/helper.R")                                    # helper functions 
source("model/print_model.R")                               # prints syntax for MG-CFA, MG-EFA and MG-A
source('simulation/simData.R')                              # generates the simulated data 
source("simulation/recovery_funcs.R")                       # prints the recovery measures (e.g., rmse and MAD)
source('simulation/export_param.R')                         # exports the model output and estimated parameters  

# generate conditions 
# conds <- expand.grid(replication = c(1:100),              # number of replications
#                     ngroups = c(2,4,6),                   # number of groups
#                     N_g = c(100,300,500, "unequal"),      # sample size per group
#                     nfactors = c(2,4),                    # number of factors
#                     mu_beta = c(0.2, 0.4),                # average regression parameters
#                     loading.diff = c("PLS", "CL .4", "PLD .4", "CL .2", "PLD .2"), # type and size of loading differences
#                     inv_CL = c("yes","no"))               # presence of invariant crossloadings of .3
# 
# # add columns for type of loading differences, and for size of loading differences
# conds$loading.diff.type <- ifelse(conds$loading.diff == "CL .4" | conds$loading.diff == "CL .2", "CL",
#                                  ifelse(conds$loading.diff == "PLD .4" | conds$loading.diff == "PLD .2", "PLD", "PLS"))
# conds$loading.diff.size <- ifelse(conds$loading.diff == "CL .4" | conds$loading.diff == "PLD .4", 0.4,
#                                  ifelse(conds$loading.diff == "CL .2" | conds$loading.diff == "PLD .2", 0.2, NA))
# 
# # add seeds and dataset number
# conds$dataset <- seq(1,nrow(conds),1)
# conds$seed <- sample(1:nrow(conds), size = nrow(conds), replace = FALSE)
# conds <- conds[,c(10, 1, 11, 2:6, 8:9, 7)]
# 

# change the seed for dataset 3606 because the data generation failed 
# Error in matrixcalc::is.positive.definite(round(phi[, , g], 12)) : 
# argument x is not a symmetric matrix
# the original seeds go from 1 to 48000, so we can use 48001 as the new seed for dataset 3606
# conds$seed[conds$dataset == 3606] <- 48001
# write.csv(conds,file = "~/R code/ImpactofRotation_in_MGESEM/simulation/conds.csv",row.names = F, col.names = T)

# read the conditions 
conds <- read.csv("simulation/conds.csv")

# define the variables we want to keep
variables.to.keep <- ls()

# create files to store output
dir.create("result")
dir.create("result/HPC/")
dir.create("temp_cfa")
dir.create("temp_efa")
dir.create("temp_alignment")


for(d in 1:nrow(conds)){ #d_min:d_max){
  try({
    print(paste("Dataset:", d))
    
    # -----------------------------------------
    # 1. Simulate data 
    # -----------------------------------------
    
    set.seed(conds$seed[d])
    simout <- simData(
      ngroups = conds$ngroups[d],
      N_g = conds$N_g[d],
      nfactors = conds$nfactors[d],
      nindicators = 5,
      loadings =  sqrt(0.6),
      mu_beta = conds$mu_beta[d],
      loading.diff = list(type = conds$loading.diff.type[d], size = conds$loading.diff.size[d]),
      inv_CL= conds$inv_CL[d])
    
    # load the simulated data that have been saved in the folder "simulation/simulated_datasets" into a separate environment
    # env2 <- new.env()
    # load(paste0("simulation/simulated_datasets/", d , ".RData"), envir = env2)
    # simout <- env2$simout
    
    # detect potential multicollinearity issues (1 = Yes; 0 = No)
    multicollinearity <- NULL
    if(simout$multicollinearity.warning){multicollinearity <- 1} else {multicollinearity <- 0}
    
    # -----------------------------------------
    # 2. Estimate the measurement models 
    # -----------------------------------------
    
    # model names  
    models <- c("CFA.mis", "CFA.correct", "EFA.o", "EFA.g", "EFA.t", "EFA.rt", "alignment.o", "alignment.g", "alignment.t", "alignment.rt")
    
    # create empty list to fill 
    # mm = measurement model
    # sm = structural model 
    fit.mm <- fit.sm <- init_list(model.names = models)                                         # model fit 
    lambda <- phi <- theta <- beta <- init_list(model.names = models)                           # estimated parameters 
    exe.time <- init_list(model.names = models)                                                 # computation time 
    rmse.lambda <- rmse.phi <- mad.load.diff <- rmse.beta <- init_list(model.names = models)    # recovery measures                      
    inadmissable.res.mm <- inadmissable.res.sm <- init_list(model.names = models)               # inadmissible parameters (1 = Yes; 0 = No)
    conv.mm <- conv.sm <- init_list(model.names = models)                                       # convergence (1 = Yes; 0 = No) 
    LL <- init_list(model.names = models[3:10])                                                 # log-likelihood of the MG-EFA based models 
    factor.reordered <- init_list(model.names = models[3:10])                                   # were the factors reordered for the MG-EFA-based models? (1 = Yes; 0 = No)
    
    # empty list to store the scale-corrected recovery measures where both the true and estimated parameters have mean factor variances of 1 
    method.rescaled <- rmse.lambda.rescaled <- rmse.phi.rescaled <- mad.load.diff.rescaled <- rmse.beta.rescaled <- init_list(model.names = models)                
    
    # empty list to store the recovery measures of the marker-rescaled MG-CFA 
    CFA.rescaled.marker <- rmse.lambda.CFA.rescaled.marker <- rmse.phi.CFA.rescaled.marker <- rmse.beta.CFA.rescaled.marker <- mad.load.diff.CFA.rescaled.marker <- init_list(model.names = models[1:2])
    
    # empty list to store the recovery measures of the marker-rescaled MG-EFA 
    EFA.rescaled.marker <- rmse.lambda.EFA.rescaled.marker <- rmse.phi.EFA.rescaled.marker <- rmse.beta.EFA.rescaled.marker <- mad.load.diff.EFA.rescaled.marker <- init_list(model.names = models[3:6])
    
    # -------------------------------------
    # 2.1 MG-CFA models
    # -------------------------------------
    
    # misspecified MG-CFA
    try({
      CFA.mis.mdl <- print_model(lambda = simout$lambda, ngroups = simout$ngroups, nfactors = simout$nfactors, nitems = simout$nitems, nindicators = simout$nindicators, model = list(software = "lavaan", method = "CFA", misspecified = TRUE), rotation = NULL)
      t1.CFA.mis <- Sys.time()
      fit.mm$CFA.mis <- lavaan::cfa(CFA.mis.mdl$syntax, data = simout$data, group = "group", std_lv = TRUE)
      t2.CFA.mis <- Sys.time()
      exe.time$CFA.mis <- round(as.numeric(difftime(t2.CFA.mis, t1.CFA.mis, units = "secs")), 3)
      lambda$CFA.mis <- lambda_as_matrix(fit = fit.mm$CFA.mis, ngroups = simout$ngroups, nfactors = simout$nfactors, nitems = simout$nitems, ov.ind.names = simout$ov.ind.names, lv.names = simout$lv.names)
      phi$CFA.mis <- phi_list2mat(lapply(lavaan::lavInspect(fit.mm$CFA.mis, "est"), "[[", "psi"))
      theta$CFA.mis  <- theta_list2mat(lapply(lavaan::lavInspect(fit.mm$CFA.mis, "est"), "[[", "theta"))
    })
    
    # correctly specified MG-CFA
    try({
      CFA.correct.mdl <- print_model(lambda = simout$lambda, ngroups = simout$ngroups, nfactors = simout$nfactors, nitems = simout$nitems, nindicators = simout$nindicators, model = list(software = "lavaan", method = "CFA", misspecified = FALSE), rotation = NULL)
      t1.CFA.correct <- Sys.time()
      fit.mm$CFA.correct <- lavaan::cfa(CFA.correct.mdl$syntax,data = simout$data, group = "group", std_lv = TRUE)
      t2.CFA.correct <- Sys.time()
      exe.time$CFA.correct <- round(as.numeric(difftime(t2.CFA.correct, t1.CFA.correct, units = "secs")), 3)
      lambda$CFA.correct <- lambda_as_matrix(fit = fit.mm$CFA.correct, ngroups = simout$ngroups, nfactors = simout$nfactors, nitems = simout$nitems, ov.ind.names = simout$ov.ind.names, lv.names = simout$lv.names)
      phi$CFA.correct <- phi_list2mat(lapply(lavaan::lavInspect(fit.mm$CFA.correct, "est"), "[[", "psi"))
      theta$CFA.correct  <-  theta_list2mat(lapply(lavaan::lavInspect(fit.mm$CFA.correct, "est"), "[[", "theta"))
    })
    
    # -------------------------------------------
    # 2.2 MG-EFA models with rotation per group
    # -------------------------------------------
    
    # MG-EFA with oblimin rotation 
    try({
      t1.EFA.o <- Sys.time()
      fit.mm$EFA.o <- do_efa(data = simout$data,
                             lambda = simout$lambda,
                             ngroups = simout$ngroups,
                             nfactors = simout$nfactors,
                             nitems = simout$nitems,
                             rotation = "oblimin",
                             rotation.args = list(rstarts = 30))
      t2.EFA.o <- Sys.time()
      exe.time$EFA.o <- round(as.numeric(difftime(t2.EFA.o, t1.EFA.o, units = "secs")), 3)
      EFA.o.out <- summary_fit(fit = fit.mm$EFA.o, 
                               ngroups = simout$ngroups, 
                               nfactors = simout$nfactors, 
                               nitems = simout$nitems, 
                               software = "lavaan", 
                               param.file = NULL)
      EFA.o.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                      lambda.est= EFA.o.out$param$lambda,
                                      phi.est = EFA.o.out$param$phi)
      factor.reordered$EFA.o <- ifelse(EFA.o.reorder$factor.reordered, 1, 0)
      LL$EFA.o <- EFA.o.out$LL
      lambda$EFA.o <- EFA.o.reorder$lambda
      phi$EFA.o <- EFA.o.reorder$phi
      theta$EFA.o <- EFA.o.out$param$theta
    })
    
    # MG-EFA with geomin rotation 
    try({
      t1.EFA.g <- Sys.time()
      fit.mm$EFA.g <- do_efa(data = simout$data,
                             lambda = simout$lambda,
                             ngroups = simout$ngroups,
                             nfactors = simout$nfactors,
                             nitems = simout$nitems,
                             rotation = "geomin",
                             rotation.args = list(geomin.epsilon = 0.001, rstarts = 30))
      t2.EFA.g <- Sys.time()
      exe.time$EFA.g <- round(as.numeric(difftime(t2.EFA.g, t1.EFA.g, units = "secs")), 3)
      EFA.g.out <- summary_fit(fit = fit.mm$EFA.g,
                               ngroups = simout$ngroups, 
                               nfactors = simout$nfactors, 
                               nitems = simout$nitems, 
                               software = "lavaan", 
                               param.file = NULL)
      EFA.g.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                      lambda.est= EFA.g.out$param$lambda,
                                      phi.est = EFA.g.out$param$phi)
      factor.reordered$EFA.g <- ifelse(EFA.g.reorder$factor.reordered, 1, 0)
      LL$EFA.g <- EFA.g.out$LL
      lambda$EFA.g <- EFA.g.reorder$lambda
      phi$EFA.g <- EFA.g.reorder$phi
      theta$EFA.g <- EFA.g.out$param$theta
    })
    
    # MG-EFA with target rotation 
    try({
      t1.EFA.t <- Sys.time()
      fit.mm$EFA.t <- do_efa(data = simout$data,
                             lambda = simout$lambda,
                             ngroups = simout$ngroups,
                             nfactors = simout$nfactors,
                             nitems = simout$nitems,
                             rotation = "target",
                             rotation.args = list(rstarts = 30))
      t2.EFA.t <- Sys.time()
      exe.time$EFA.t <- round(as.numeric(difftime(t2.EFA.t, t1.EFA.t, units = "secs")), 3)
      EFA.t.out <- summary_fit(fit = fit.mm$EFA.t,
                               ngroups = simout$ngroups, 
                               nfactors = simout$nfactors, 
                               nitems = simout$nitems, 
                               software = "lavaan", 
                               param.file = NULL)
      EFA.t.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                      lambda.est= EFA.t.out$param$lambda,
                                      phi.est = EFA.t.out$param$phi)
      factor.reordered$EFA.t <- ifelse(EFA.t.reorder$factor.reordered, 1, 0)
      LL$EFA.t <- EFA.t.out$LL
      lambda$EFA.t <- EFA.t.reorder$lambda
      phi$EFA.t <- EFA.t.reorder$phi
      theta$EFA.t <- EFA.t.out$param$theta
    })
    
    # MG-EFA with refined target rotation 
    try({
      t1.EFA.rt <- Sys.time()
      fit.mm$EFA.rt <- do_efa(data = simout$data,
                              lambda = simout$lambda,
                              ngroups = simout$ngroups,
                              nfactors = simout$nfactors,
                              nitems = simout$nitems,
                              rotation = "refinedtarget",
                              rotation.args = list(rstarts = 30))
      t2.EFA.rt <- Sys.time()
      exe.time$EFA.rt <- round(as.numeric(difftime(t2.EFA.rt, t1.EFA.rt, units = "secs")), 3)
      EFA.rt.out <- summary_fit(fit = fit.mm$EFA.rt,
                                ngroups = simout$ngroups, 
                                nfactors = simout$nfactors, 
                                nitems = simout$nitems, 
                                software = "lavaan", 
                                param.file = NULL)
      EFA.rt.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                       lambda.est= EFA.rt.out$param$lambda,
                                       phi.est = EFA.rt.out$param$phi)
      factor.reordered$EFA.rt <- ifelse(EFA.rt.reorder$factor.reordered, 1, 0)
      LL$EFA.rt <- EFA.rt.out$LL
      lambda$EFA.rt <- EFA.rt.reorder$lambda
      phi$EFA.rt <- EFA.rt.reorder$phi
      theta$EFA.rt <- EFA.rt.out$param$theta
    })
    
    # ---------------------------------------
    # 2.3 MG-A models
    # ---------------------------------------
    
    # MG-A with oblimin rotation 
    try({
      t1.alignment.o <- Sys.time()
      fit.mm$alignment.o <- do_alignment(data = simout$data,
                                         lambda = simout$lambda,
                                         ngroups = simout$ngroups,
                                         nfactors = simout$nfactors,
                                         nitems = simout$nitems,
                                         rotation = "oblimin",
                                         rotation.args = list(astarts = 30),
                                         output = list(
                                           model.file = paste0("temp_alignment/alignment_oblimin_", d, ".inp"),
                                           param.file = paste0("alignment_oblimin_", d, ".csv")))
      t2.alignment.o <- Sys.time()
      exe.time$alignment.o <- round(as.numeric(difftime(t2.alignment.o, t1.alignment.o, units = "secs")), 3)
      alignment.o.out <- summary_fit(fit = fit.mm$alignment.o,
                                     ngroups = simout$ngroups,
                                     nfactors = simout$nfactors,
                                     nitems = simout$nitems,
                                     software = "mplus",
                                     param.file = paste0("temp_alignment/alignment_oblimin_", d, ".csv"))
      alignment.o.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                            lambda.est= alignment.o.out$param$lambda,
                                            phi.est = alignment.o.out$param$phi,
                                            noninv.lambda =  alignment.o.out$inv_test)
      factor.reordered$alignment.o <- ifelse(alignment.o.reorder$factor.reordered, 1, 0)
      LL$alignment.o <- alignment.o.out$LL
      lambda$alignment.o <- alignment.o.reorder$lambda
      phi$alignment.o <- alignment.o.reorder$phi
      theta$alignment.o <- alignment.o.out$param$theta
    })
    
    # MG-A with geomin rotation 
    try({
      t1.alignment.g <- Sys.time()
      fit.mm$alignment.g <- do_alignment(data = simout$data,
                                         lambda = simout$lambda,
                                         ngroups = simout$ngroups,
                                         nfactors = simout$nfactors,
                                         nitems = simout$nitems,
                                         rotation = "geomin",
                                         rotation.args = list(geomin.epsilon = 0.001, astarts = 30),
                                         output = list(
                                           model.file = paste0("temp_alignment/alignment_geomin_", d, ".inp"),
                                           param.file = paste0("alignment_geomin_", d, ".csv")))
      t2.alignment.g <- Sys.time()
      exe.time$alignment.g <- round(as.numeric(difftime(t2.alignment.g, t1.alignment.g, units = "secs")), 3)
      alignment.g.out <- summary_fit(fit = fit.mm$alignment.g,
                                     ngroups = simout$ngroups,
                                     nfactors = simout$nfactors,
                                     nitems = simout$nitems,
                                     software = "mplus",
                                     param.file = paste0("temp_alignment/alignment_geomin_", d, ".csv"))
      alignment.g.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                            lambda.est= alignment.g.out$param$lambda,
                                            phi.est = alignment.g.out$param$phi, 
                                            noninv.lambda =  alignment.g.out$inv_test)
      factor.reordered$alignment.g <- ifelse(alignment.g.reorder$factor.reordered, 1, 0)
      LL$alignment.g <- alignment.g.out$LL
      lambda$alignment.g <- alignment.g.reorder$lambda
      phi$alignment.g <- alignment.g.reorder$phi
      theta$alignment.g <- alignment.g.out$param$theta
    })
    
    # MG-A with target rotation 
    try({
      t1.alignment.t <- Sys.time()
      fit.mm$alignment.t <- do_alignment(data = simout$data,
                                         lambda = simout$lambda,
                                         ngroups = simout$ngroups,
                                         nfactors = simout$nfactors,
                                         nitems = simout$nitems,
                                         rotation = "target",
                                         rotation.args = list(astarts = 30),
                                         output = list(
                                           model.file = paste0("temp_alignment/alignment_target_", d, ".inp"),
                                           param.file = paste0("alignment_target_", d, ".csv")))
      t2.alignment.t <- Sys.time()
      exe.time$alignment.t <- round(as.numeric(difftime(t2.alignment.t, t1.alignment.t, units = "secs")), 3)
      alignment.t.out <- summary_fit(fit = fit.mm$alignment.t,
                                     ngroups = simout$ngroups,
                                     nfactors = simout$nfactors,
                                     nitems = simout$nitems,
                                     software = "mplus",
                                     param.file = paste0("temp_alignment/alignment_target_", d, ".csv"))
      alignment.t.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                            lambda.est= alignment.t.out$param$lambda,
                                            phi.est = alignment.t.out$param$phi, 
                                            noninv.lambda =  alignment.t.out$inv_test)
      factor.reordered$alignment.t <- ifelse(alignment.t.reorder$factor.reordered, 1, 0)
      LL$alignment.t <- alignment.t.out$LL
      lambda$alignment.t <- alignment.t.reorder$lambda
      phi$alignment.t <- alignment.t.reorder$phi
      theta$alignment.t <- alignment.t.out$param$theta
    })
    
    # MG-A with refined target rotation 
    try({
      t1.alignment.rt <- Sys.time()
      fit.mm$alignment.rt <- do_alignment(data = simout$data,
                                          lambda = simout$lambda,
                                          ngroups = simout$ngroups,
                                          nfactors = simout$nfactors,
                                          nitems = simout$nitems,
                                          rotation = "refinedtarget",
                                          rotation.args = list(astarts = 30),
                                          output = list(
                                            model.file = paste0("temp_alignment/alignment_refinedtarget_", d, ".inp"),
                                            param.file = paste0("alignment_refinedtarget_", d, ".csv")))
      t2.alignment.rt <- Sys.time()
      exe.time$alignment.rt <- round(as.numeric(difftime(t2.alignment.rt, t1.alignment.rt, units = "secs")), 3)
      alignment.rt.out <- summary_fit(fit = fit.mm$alignment.rt,
                                      ngroups = simout$ngroups,
                                      nfactors = simout$nfactors,
                                      nitems = simout$nitems,
                                      software = "mplus",
                                      param.file = paste0("temp_alignment/alignment_refinedtarget_", d, ".csv"))
      alignment.rt.reorder <- factor_reorder(lambda.true = simout$lambda, # if needed, reorder the factors 
                                             lambda.est= alignment.rt.out$param$lambda,
                                             phi.est = alignment.rt.out$param$phi, 
                                             noninv.lambda =  alignment.rt.out$inv_test)
      factor.reordered$alignment.rt <- ifelse(alignment.rt.reorder$factor.reordered, 1, 0)
      LL$alignment.rt <- alignment.rt.out$LL
      lambda$alignment.rt <- alignment.rt.reorder$lambda
      phi$alignment.rt <- alignment.rt.reorder$phi
      theta$alignment.rt <- alignment.rt.out$param$theta
    })
    
    # convergence 
    for(i in 1:length(models)) {
      if (models[i] %in% c("CFA.mis", "CFA.correct", "EFA.o", "EFA.g", "EFA.t", "EFA.rt")) {    
        # non-convergence if the model fit or estimated parameters are null 
        if (is.null(fit.mm[[i]]) | is.null(lambda[[i]]) | is.null(phi[[i]]) | is.null(theta[[i]])){
          conv.mm[[i]] <- 0
          # if the model fit and estimated parameters are not null 
        } else if (!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
          # check lavaan's output for convergence and whether there are no missing values 
          if(fit.mm[[i]]@optim$converged & sum(is.na(lambda[[i]])) == 0 & sum(is.na(phi[[i]])) == 0 & sum(is.na(theta[[i]])) == 0){
            conv.mm[[i]] <- 1
          } else {
            conv.mm[[i]] <- 0
          }
        }
      } else if (models[i] %in% c("alignment.o", "alignment.g", "alignment.t", "alignment.rt")) {    
        # non-convergence if the model fit or estimated parameters are null
        if (is.null(fit.mm[[i]]) | is.null(lambda[[i]]) | is.null(phi[[i]]) | is.null(theta[[i]])) {
          conv.mm[[i]] <- 0
          # if the model fit and estimated parameters are not null 
        } else if (!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])) {
          # check if there is an error message and if that error message indicates non-convergence
          if (length(fit.mm[[i]]$results$errors) != 0){
            if(sum(grepl("NO CONVERGENCE", fit.mm[[i]]$results$errors[[1]])) > 0) {
              conv.mm[[i]] <- 0 
            } else { # if there is an error message but it's not non-convergence, then it might be related to inadmissible parameters or something else than non-convergence 
              conv.mm[[i]] <- 1
            }
            # check for missing values 
          } else if (sum(is.na(lambda[[i]])) > 0 | sum(is.na(phi[[i]])) > 0 | sum(is.na(theta[[i]])) > 0) {
            conv.mm[[i]] <- 0
          } else {
            conv.mm[[i]] <- 1
          }
        }
      } 
    }
    
    # inadmissible parameters 
    for(i in 1:length(models)) {
      # if the models converged, check for inadmissible parameters 
      if (conv.mm[[i]] == 1) {
        if (models[i] %in% c("CFA.mis", "CFA.correct", "EFA.o", "EFA.g", "EFA.t", "EFA.rt")) {  
          admissable.param <- FALSE
          admissable.param <- lavaan:::lav_object_post_check(fit.mm[[i]]) # returns TRUE if the parameters are admissible (i.e., no negative unique variances, no negative factor variances and PHI matrix is positive definite)
          if (!admissable.param) {
            inadmissable.res.mm[[i]] <- 1
          }
          else {
            inadmissable.res.mm[[i]] <- 0
          }
        } else if (models[i] %in% c("alignment.o", "alignment.g", "alignment.t", "alignment.rt")) {   
          # check for errors of non-positive definite PHI matrix or model non-identification
          if (length(fit.mm[[i]]$results$errors) != 0) {
            if (sum(grepl("NON-POSITIVE DEFINITE", fit.mm[[i]]$results$errors[[1]])) > 0 | sum(grepl("MODEL NONIDENTIFICATION", fit.mm[[i]]$results$errors[[1]])) > 0) {
              inadmissable.res.mm[[i]] <- 1
            } 
          } else{ # if there are no errors
            # check for negative unique variances 
            neg.ov.var <- FALSE
            if(any(unlist(lapply(theta_mat2list(theta[[i]]), diag)) < 0.0)){ 
              neg.ov.var <- TRUE
            } 
            # check for negative factor variances 
            neg.lv.var <- FALSE
            if(any(unlist(lapply(phi_mat2list(phi[[i]]),diag)) < 0.0)){ 
              neg.lv.var <- TRUE
            }
            if(neg.ov.var| neg.lv.var) { 
              inadmissable.res.mm[[i]] <- 1
            } else {
              inadmissable.res.mm[[i]] <- 0
            }
          }
        } 
      }
      else{
        inadmissable.res.mm[[i]] <- 0
      }
    }
    
    # computation time 
    for(i in 1:length(models)) {
      if(is.null(exe.time[[i]]) & is.null(fit.mm[[i]])) {
        exe.time[[i]] <- NA
      }
    }
    
    # per model, if the log-likelihood or the factor reordering indication (1 = Yes; 0 = No) were not stored, save as NA 
    for(i in 1:length(models[3:10])){
      if(is.null(LL[[i]])){LL[[i]] <- NA}
      if(is.null(factor.reordered[[i]])){factor.reordered[[i]] <- NA}
    }
    
    # -------------------------------------------------------
    # 3. Estimate the structural relations using local SAM 
    # -------------------------------------------------------
    
    # structural model syntax  
    if(simout$nfactors == 2){
      smodel <- 'F2 ~ F1'
    } else if (simout$nfactors == 4){
      smodel <- 'F3 ~ F1 + F2 
    F4 ~ F2 + F3
    F1 ~~ F2'
    }
    
    # fit the structural model on the measurement models that converged 
    for(i in 1:length(models)){ 
      try({
        betaList <- NULL
        if(conv.mm[[i]] == 1){
          fit.sm[[i]] <- lavaan::sem(smodel, 
                                     sample.cov = phi_mat2list(phi[[i]]), # use the factor covariance matrix obtained from the measurement step 
                                     sample.nobs = simout$nobs)
          betaList <- lapply(lavInspect(fit.sm[[i]], "est"), "[[", "beta")
          betaList <- lapply(betaList, function(x) x[simout$lv.names,simout$lv.names])
          beta[[i]] <- phi_list2mat(betaList)}
      })
    }
    
    # convergence 
    for(i in 1:length(models)) {
      # no convergence when the model fit or estimated parameters are null 
      if (is.null(fit.sm[[i]]) | is.null(beta[[i]])) { 
        conv.sm[[i]] <- 0
        # if the model fit and estimated parameters are not null 
      } else if (!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        # check lavaan's output for convergence and if there are no missing values
        if(fit.sm[[i]]@optim$converged & sum(is.na(beta[[i]])) == 0){
          conv.sm[[i]] <- 1
        } else {
          conv.sm[[i]] <- 0
        }
      }
    }
    
    # inadmissible parameters 
    for(i in 1:length(models)) {
      # if the models converged, check for inadmissible parameters 
      if (conv.sm[[i]] == 1) {
        admissable.param <- FALSE
        admissable.param <- lavaan:::lav_object_post_check(fit.sm[[i]]) # returns TRUE if the parameters are admissible (i.e., no negative unique variance, no negative factor variance and PHI matrix is positive definite)
        if(!admissable.param) {
          inadmissable.res.sm[[i]] <- 1
        }
        else {
          inadmissable.res.sm[[i]] <- 0
        }
      }
      else{
        inadmissable.res.sm[[i]] <- 0
      }
    }
    
    # -----------------------------------------
    # 4. Results 
    # -----------------------------------------
    
    # recovery of the measurement parameters 
    for(i in 1:length(models)){
      if(conv.mm[[i]] != 0 & !is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
        res.mmodel <- print_mm_recovery(lambda.true = simout$lambda, lambda.est = lambda[[i]], phi.true = simout$phi, phi.est = phi[[i]], lambda.diff.bin = simout$loading.diff.bin)
        rmse.lambda[[i]] <- res.mmodel$rmse$lambda
        rmse.phi[[i]] <- res.mmodel$rmse$phi
        mad.load.diff[[i]] <- res.mmodel$mad.load.diff
      }
      else{
        rmse.lambda[[i]] <- rmse.phi[[i]] <- mad.load.diff[[i]] <- NA
      }
    }
    
    # recovery of the structural relations 
    for(i in 1:length(models)){ 
      if(conv.sm[[i]] != 0 & !is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        res.smodel <- print_sm_recovery(beta.true = simout$beta, beta.est = beta[[i]])
        rmse.beta[[i]] <- res.smodel$rmse
      }
      else{
        rmse.beta[[i]] <- NA
      }
    }
    
    # -----------------------------------------
    # 5. Rescaling 
    # -----------------------------------------
    
    # --------------------------------------------------------------------------
    # 5.1 Rescale the data-generating model and estimated solutions by fixing
    # the mean factor variances to 1
    # --------------------------------------------------------------------------
    
    # rescale the true parameters so that the mean factor variances are 1
    data.rescaled <- factor_rescale_mean_unit_variance(lambda = simout$lambda, phi = simout$phi, beta = simout$beta)
    
    # rescale the estimated parameters so that the mean factor variances are 1  
    for(i in 1:length(models)){
      if(conv.mm[[i]] != 0 & !is.null(fit.mm[[i]]) & conv.sm[[i]] != 0 & !is.null(fit.sm[[i]])){
        method.rescaled[[i]] <- factor_rescale_mean_unit_variance(lambda = lambda[[i]], phi = phi[[i]], beta = beta[[i]])
      }
    }
    
    # recovery of the measurement parameters based on the rescaled solutions 
    for(i in 1:length(models)){
      if(conv.mm[[i]] != 0 & !is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
        res.mmodel <- print_mm_recovery(lambda.true = data.rescaled$lambda, lambda.est = method.rescaled[[i]]$lambda, phi.true = data.rescaled$phi, phi.est = method.rescaled[[i]]$phi, lambda.diff.bin = simout$loading.diff.bin)
        rmse.lambda.rescaled[[i]] <- res.mmodel$rmse$lambda
        rmse.phi.rescaled[[i]] <- res.mmodel$rmse$phi
        mad.load.diff.rescaled[[i]] <- res.mmodel$mad.load.diff
      }
      else{
        rmse.lambda.rescaled[[i]] <- rmse.phi.rescaled[[i]] <- mad.load.diff.rescaled[[i]] <- NA
      }
    }
    
    # recovery of the structural relations based on the rescaled solutions 
    for(i in 1:length(models)){ 
      if(conv.sm[[i]] != 0 & !is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        res.smodel <- print_sm_recovery(beta.true = data.rescaled$beta, beta.est = method.rescaled[[i]]$beta)
        rmse.beta.rescaled[[i]] <- res.smodel$rmse
      }
      else{
        rmse.beta.rescaled[[i]] <- NA
      }
    }
    
    # --------------------------------------------------------------------------
    # 5.2 Rescale MG-CFA using the marker variable loadings  
    # --------------------------------------------------------------------------
    
    # rescale the MG-CFA solutions by fixing the marker variable loadings to 1 
    # - store the rescaled MG-CFA solution in "CFA.rescaled.marker"
    # - calculate the recovery measures on the marker-rescaled MG-CFA solution
    
    for(i in 1:2){
      if(conv.mm[[i]] != 0 & !is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]])){
        # rescaled parameters for the marker-rescaled MG-CFA
        CFA.rescaled.marker[[i]] <- factor_rescale_marker_variable(lambda.true = simout$lambda, lambda.est = lambda[[i]], phi.est = phi[[i]], beta.est = beta[[i]])
        # recovery of measurement parameters for the marker-rescaled MG-CFA 
        res.mmodel <- print_mm_recovery(lambda.true = simout$lambda, lambda.est = CFA.rescaled.marker[[i]]$lambda, phi.true = simout$phi, phi.est = CFA.rescaled.marker[[i]]$phi, lambda.diff.bin = simout$loading.diff.bin)
        rmse.lambda.CFA.rescaled.marker[[i]] <- res.mmodel$rmse$lambda
        rmse.phi.CFA.rescaled.marker[[i]] <- res.mmodel$rmse$phi
        mad.load.diff.CFA.rescaled.marker[[i]] <- res.mmodel$mad.load.diff
      } else{
        rmse.lambda.CFA.rescaled.marker[[i]] <- rmse.phi.CFA.rescaled.marker[[i]] <-  mad.load.diff.CFA.rescaled.marker[[i]] <- NA
      }
    }
    
    # recovery of structural relations for the marker-rescaled MG-CFA 
    for(i in 1:2){
      if(conv.sm[[i]] != 0  & !is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        res.smodel <- print_sm_recovery(beta.true = simout$beta, beta.est = CFA.rescaled.marker[[i]]$beta)
        rmse.beta.CFA.rescaled.marker[[i]] <- res.smodel$rmse
      }
      else{
        rmse.beta.CFA.rescaled.marker[[i]] <- NA
      }
    }
    
    # --------------------------------------------------------------------------
    # 5.3 Rescale MG-EFA using the marker variable loadings 
    # --------------------------------------------------------------------------
    
    # rescale the MG-EFA solutions by fixing the marker variable loadings to 1 
    # - store the rescaled MG-EFA solution in "EFA.rescaled.marker"
    # - calculate the recovery measures on the marker-rescaled MG-EFA solution
    
    for(i in 3:6){
      j <- i - 2
      if(conv.mm[[i]] != 0 & !is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]])){
        # rescaled parameters for the marker-rescaled MG-EFA
        EFA.rescaled.marker[[j]] <- factor_rescale_marker_variable(lambda.true = simout$lambda, lambda.est = lambda[[i]], phi.est = phi[[i]], beta.est = beta[[i]])
        # recovery of measurement parameters for the marker-rescaled MG-EFA 
        res.mmodel <- print_mm_recovery(lambda.true = simout$lambda, lambda.est = EFA.rescaled.marker[[j]]$lambda, phi.true = simout$phi, phi.est = EFA.rescaled.marker[[j]]$phi, lambda.diff.bin = simout$loading.diff.bin)
        rmse.lambda.EFA.rescaled.marker[[j]] <- res.mmodel$rmse$lambda
        rmse.phi.EFA.rescaled.marker[[j]] <- res.mmodel$rmse$phi
        mad.load.diff.EFA.rescaled.marker[[j]] <- res.mmodel$mad.load.diff
      } else{
        rmse.lambda.EFA.rescaled.marker[[j]] <- rmse.phi.EFA.rescaled.marker[[j]] <-  mad.load.diff.EFA.rescaled.marker[[j]] <- NA
      }
    }
    
    # recovery of structural relations for the marker-rescaled MG-EFA 
    for(i in 3:6){
      j <- i - 2
      if(conv.sm[[i]] != 0  & !is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        res.smodel <- print_sm_recovery(beta.true = simout$beta, beta.est = EFA.rescaled.marker[[j]]$beta)
        rmse.beta.EFA.rescaled.marker[[j]] <- res.smodel$rmse
      }
      else{
        rmse.beta.EFA.rescaled.marker[[j]] <- NA
      }
    }
    
    # -----------------------------------------
    # 6. Export results
    # -----------------------------------------
    
    # -------------------------------------------------
    # 6.1 Store model output and estimated parameters 
    # -------------------------------------------------
    
    ## store the estimated measurement model parameters per group, going from group 1, then group 2, etc.
    # MG-CFA
    cfa.mdl.names <- c("CFA_mis","CFA_correct")
    for(i in 1:2){
      if(!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
        export_lavaan_mdl(fit = fit.mm[[i]],
                          lambda = lambda[[i]],
                          phi = phi[[i]],
                          theta = theta[[i]],
                          output.file = paste0("temp_cfa/", cfa.mdl.names[i], "_output_", d, ".txt"),
                          param.file = paste0("temp_cfa/", cfa.mdl.names[i], "_measurement_parameters_", d, ".dat"))
      }
    }
    
    # MG-EFA with rotation per group (for the unrescaled and marker-rescaled solution)
    rotation.names <- c("oblimin","geomin", "target", "refinedtarget")
    for(i in 3:6){
      j <- i - 2
      if(!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
        # results of MG-EFA unrescaled
        # NOTE: we save the results after reordering the factors per group
        export_lavaan_mdl(fit = fit.mm[[i]],
                          lambda = lambda[[i]],
                          phi = phi[[i]],
                          theta = theta[[i]],
                          output.file = paste0("temp_efa/efa_", rotation.names[j], "_output_", d, ".txt"),
                          param.file = paste0("temp_efa/efa_", rotation.names[j], "_measurement_parameters_", d, ".dat"))
        # results of MG-EFA rescaled to the markers
        export_lavaan_mdl(
          fit = fit.mm[[i]],
          lambda = EFA.rescaled.marker[[j]]$lambda,
          phi = EFA.rescaled.marker[[j]]$phi,
          theta = theta[[i]],
          output.file = paste0("temp_efa/efa_", rotation.names[j], "_output_", d, ".txt"),
          param.file = paste0("temp_efa/efa_", rotation.names[j], "_marker_rescaled_measurement_parameters_", d, ".dat"))
      }
    }
    
    ## store the estimated structural relations
    # MG-CFA
    for(i in 1:2){
      if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        export_beta(beta = beta[[i]], param.file = paste0("temp_cfa/", cfa.mdl.names[i], "_beta", "_",d, ".dat"))
      }
    }
    
    # MG-EFA with rotation per group (for the unrescaled and marker-rescaled solution)
    for(i in 3:6){
      j <- i - 2
      if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        export_beta(beta = beta[[i]], param.file = paste0("temp_efa/", "efa_", rotation.names[j], "_beta_",d, ".dat"))
        export_beta(beta = EFA.rescaled.marker[[j]]$beta, param.file = paste0("temp_efa/", "efa_", rotation.names[j], "_marker_rescaled_beta_",d, ".dat"))
      }
    }
    
    # MG-A
    # note: for MG-A, we only store the estimated structural relations per group, since the measurement parameters were saved automatically by Mplus when estimating the models
    for(i in 7:10){
      j <- i - 6
      if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
        export_beta(beta = beta[[i]], param.file = paste0("temp_alignment/", "alignment_beta_", rotation.names[j], "_",d, ".dat"))
      }
    }
    
    # -------------------------------------------------
    # 6.2 Store results to analyse 
    # -------------------------------------------------
    
    # except for multicollinearity, the results are saved per model 
    # for instance, for the rmse.lambda.R file, the results are saved as: rmse for MG-CFA(mis), rmse for MG-CFA(cor), rmse for MG-EFA(oblimin) etc. 
    
    dir.create(paste0("result/HPC/", d))
    path <- paste0("result/HPC/", d, "/")
    
    write.table(x = c(conds[d,], multicollinearity), file = paste0(path,"multicollinearity.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], LL), file = paste0(path,"loglikelihood.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], factor.reordered), file = paste0(path, "factor_reordered.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], exe.time), file = paste0(path, "computation_time.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], conv.mm), file = paste0(path, "convergence_mm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], inadmissable.res.mm), file = paste0(path, "inadmissable_res_mm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], conv.sm), file = paste0(path, "convergence_sm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], inadmissable.res.sm), file = paste0(path, "inadmissable_res_sm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.lambda), file = paste0(path, "rmse_lambda.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.phi), file = paste0(path, "rmse_phi.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.beta), file = paste0(path, "rmse_beta.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], mad.load.diff), file = paste0(path, "mad_load_diff.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    
    write.table(x = c(conds[d,], rmse.lambda.rescaled), file = paste0(path, "rmse_lambda_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.phi.rescaled), file = paste0(path, "rmse_phi_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.beta.rescaled), file = paste0(path, "rmse_beta_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], mad.load.diff.rescaled), file = paste0(path, "mad_load_diff_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    
    write.table(x = c(conds[d,], rmse.lambda.CFA.rescaled.marker), file = paste0(path, "rmse_lambda_cfa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.phi.CFA.rescaled.marker), file = paste0(path, "rmse_phi_cfa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.beta.CFA.rescaled.marker), file = paste0(path, "rmse_beta_cfa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], mad.load.diff.CFA.rescaled.marker), file = paste0(path, "mad_load_diff_cfa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    
    write.table(x = c(conds[d,], rmse.lambda.EFA.rescaled.marker), file = paste0(path, "rmse_lambda_efa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.phi.EFA.rescaled.marker), file = paste0(path, "rmse_phi_efa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], rmse.beta.EFA.rescaled.marker), file = paste0(path, "rmse_beta_efa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    write.table(x = c(conds[d,], mad.load.diff.EFA.rescaled.marker), file = paste0(path, "mad_load_diff_efa_marker.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
    
    # remove variables except the functions and conditions dataset
    all.variables <- ls()
    variables.to.remove <- setdiff(all.variables, variables.to.keep)
    variables.to.remove <- variables.to.remove[variables.to.remove != "variables.to.keep"]
    rm(list = variables.to.remove)
    rm(list = c("all.variables","variables.to.remove"))
  })
}


