# This script is used to conduct the simulation studies for MG-FR (based on the
# equal and unequal group sizes).

# The simulation for MG-CFA, MG-EFA and MG-A was conducted separately on the
# high performance computer (HPC), because MG-FR could not be run on HPC.

# Latent Gold version 6.1 was used to estimate MG-FR.

# Args <- commandArgs(TRUE)
# d_min <- as.integer(Args[1])
# d_max <- as.integer(Args[2])
# d <- as.integer(Args[1])

library(lavaan)       # version 0.7-3
library(matrixcalc)   # version 1.0-6; used for checking whether a matrix is positive definite 

# call on functions 
source("model/do_mgfr.R")                           # performs MG-FR
source("model/summary_fit.R")                       # prints the MG-EFA-based measurement methods in a uniform way
source("model/factor_reorder.R")                    # reorders the factors according to the best factor permutation per group
source("model/helper.R")                            # helper functions 
source("model/print_mgfr.R")                        # prints syntax for MG-FR 
source("model/factor_rescale_mean_unit_variance.R") # rescales the true and estimated parameters so that the mean factor variances are 1
source('simulation/simData.R')                      # generates the simulated data 
source("simulation/recovery_funcs.R")               # prints the recovery measures (e.g., rmse and MAD) 
source('simulation/export_param.R')                 # exports the model output and estimated parameters  

# read the simulated data set 
conds <- read.csv("simulation/conds.csv")

# create files to store output 
dir.create("result")
dir.create("result/mgfr/")
dir.create("temp_mgfr")

# define the variables you want to keep
variables.to.keep <- ls()

for(d in 1:nrow(conds)){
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
  models <- c("MGFR.w0.5.o", "MGFR.w0.5.g", "MGFR.w0.5.t", "MGFR.w0.5.rt", 
              "MGFR.w0.1.o", "MGFR.w0.1.g", "MGFR.w0.1.t","MGFR.w0.1.rt", 
              "MGFR.w0.05.o", "MGFR.w0.05.g", "MGFR.w0.05.t")
  
  ## create empty list to fill 
  fit.mm <- fit.sm <- init_list(model.names = models)                                           # model fit 
  lambda <- phi <- theta <- beta <- init_list(model.names = models)                             # estimated parameters 
  exe.time <- init_list(model.names = models)                                                   # computation time 
  rmse.lambda <- rmse.phi <- rmse.beta <- mad.load.diff <- init_list(model.names = models)      # recovery measures                                      
  inadmissable.res.mm <- inadmissable.res.sm <- init_list(model.names = models)                 # inadmissible parameters (1 = Yes; 0 = No)
  conv.mm <- conv.sm <- init_list(model.names = models)                                         # convergence (1 = Yes; 0 = No) 
  LL <- init_list(model.names = models)                                                         # log-likelihood of the models 
  factor.reordered <- init_list(model.names = models)                                           # were the factors reordered? (1 = Yes; 0 = No)
  seeds <- init_list(model.names = models)                                                      # random seed and best seed 
  
  # empty list to store the scale-corrected recovery measures where both the true and estimated parameters have mean factor variances of 1 
  rmse.lambda.mgfr.rescaled <- rmse.phi.mgfr.rescaled <- rmse.beta.mgfr.rescaled <-  mad.load.diff.mgfr.rescaled <- init_list(model.names = models) 
  
  # -----------------------------------------
  # 2.1 MG-FR 
  # -----------------------------------------
  
  # -------------------------------------------------
  # 2.1.1 0.50 weight for the agreement criterion 
  # -------------------------------------------------
  
  # MG-FR with oblimin rotation + 0.50 weight for the agreement criterion 
  try({
    t1.MGFR.w0.5.o <- Sys.time()
    fit.mm$MGFR.w0.5.o <- do_mgfr(data = simout$data,
                                  lambda = simout$lambda,
                                  ngroups = simout$ngroups,
                                  nfactors = simout$nfactors,
                                  nitems  = simout$nitems,
                                  rotation = "oblimin",
                                  A.weight = 0.50,
                                  rotation.args = list(rstarts = 30, max.iter = 10000),
                                  seed = 0,
                                  data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                  output = list(
                                    syntax.file = paste0("temp_mgfr/mgfr_syntax_", "oblimin", "_procrustes_", 0.50, "_", d, ".lgs"),
                                    model.file = paste0("temp_mgfr/mgfr_output_", "oblimin", "_procrustes_", 0.50, "_", d, ".txt"),
                                    results.file = paste0("temp_mgfr/mgfr_results_", "oblimin", "_procrustes_", 0.50, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "oblimin", "_procrustes_", 0.50, "_", d, ".csv")))
    t2.MGFR.w0.5.o <- Sys.time()
    exe.time$MGFR.w0.5.o <- round(as.numeric(difftime(t2.MGFR.w0.5.o, t1.MGFR.w0.5.o, units = "secs")),3)
    MGFR.w0.5.o.out <- summary_fit(fit = fit.mm$MGFR.w0.5.o, 
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors, 
                                   nitems = simout$nitems, 
                                   software = "lg", 
                                   results.file = paste0("temp_mgfr/mgfr_results_", "oblimin", "_procrustes_", 0.50, "_", d, ".csv"),
                                   param.file = paste0("temp_mgfr/mgfr_parameters_", "oblimin", "_procrustes_", 0.50, "_", d, ".csv"))
    MGFR.w0.5.o.reordered <- factor_reorder(lambda.true = simout$lambda,                 
                                            lambda.est= MGFR.w0.5.o.out$param$lambda,
                                            phi.est = MGFR.w0.5.o.out$param$phi, 
                                            noninv.lambda =  MGFR.w0.5.o.out$inv_test)  # if needed, reorder the factors 
    factor.reordered$MGFR.w0.5.o <- ifelse(MGFR.w0.5.o.reordered$factor.reordered, 1, 0) 
    LL$MGFR.w0.5.o <- MGFR.w0.5.o.out$LL
    lambda$MGFR.w0.5.o <- MGFR.w0.5.o.reordered$lambda
    phi$MGFR.w0.5.o <- MGFR.w0.5.o.reordered$phi
    theta$MGFR.w0.5.o <- MGFR.w0.5.o.out$param$theta
  })
  
  # MG-FR with geomin rotation + 0.50 weight for the agreement criterion 
  try({
    t1.MGFR.w0.5.g <- Sys.time()
    fit.mm$MGFR.w0.5.g <- do_mgfr(data = simout$data,
                                  lambda = simout$lambda,
                                  ngroups = simout$ngroups,
                                  nfactors = simout$nfactors,
                                  nitems  = simout$nitems,
                                  rotation = "geomin",
                                  A.weight = 0.50,
                                  rotation.args = list(geomin.epsilon = 0.001, rstarts = 30, max.iter = 10000),
                                  seed = 0,
                                  data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                  output = list(
                                    syntax.file = paste0("temp_mgfr/mgfr_syntax_", "geomin", "_procrustes_", 0.50, "_", d, ".lgs"),
                                    model.file = paste0("temp_mgfr/mgfr_output_", "geomin", "_procrustes_", 0.50, "_", d, ".txt"),
                                    results.file = paste0("temp_mgfr/mgfr_results_", "geomin", "_procrustes_", 0.50, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "geomin", "_procrustes_", 0.50, "_", d, ".csv")))
    t2.MGFR.w0.5.g <- Sys.time()
    exe.time$MGFR.w0.5.g <- round(as.numeric(difftime(t2.MGFR.w0.5.g, t1.MGFR.w0.5.g, units = "secs")),3)
    MGFR.w0.5.g.out <- summary_fit(fit = fit.mm$MGFR.w0.5.g, 
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors, 
                                   nitems = simout$nitems, 
                                   software = "lg", 
                                   results.file = paste0("temp_mgfr/mgfr_results_", "geomin", "_procrustes_", 0.50, "_", d, ".csv"),
                                   param.file = paste0("temp_mgfr/mgfr_parameters_", "geomin", "_procrustes_", 0.50, "_", d, ".csv"))
    MGFR.w0.5.g.reordered <- factor_reorder(lambda.true = simout$lambda,                  
                                            lambda.est= MGFR.w0.5.g.out$param$lambda,
                                            phi.est = MGFR.w0.5.g.out$param$phi, 
                                            noninv.lambda =  MGFR.w0.5.g.out$inv_test)    # if needed, reorder the factors 
    factor.reordered$MGFR.w0.5.g <- ifelse(MGFR.w0.5.g.reordered$factor.reordered, 1, 0)   
    LL$MGFR.w0.5.g <- MGFR.w0.5.g.out$LL
    lambda$MGFR.w0.5.g <- MGFR.w0.5.g.reordered$lambda
    phi$MGFR.w0.5.g <- MGFR.w0.5.g.reordered$phi
    theta$MGFR.w0.5.g <- MGFR.w0.5.g.out$param$theta
  })
  
  # MG-FR with target rotation + 0.50 weight for the agreement criterion 
  try({
    t1.MGFR.w0.5.t <- Sys.time()
    fit.mm$MGFR.w0.5.t <- do_mgfr(data = simout$data,
                                  lambda = simout$lambda,
                                  ngroups = simout$ngroups,
                                  nfactors = simout$nfactors,
                                  nitems  = simout$nitems,
                                  rotation = "target",
                                  A.weight = 0.50,
                                  rotation.args = list(rstarts = 30, max.iter = 10000),
                                  seed = 0, 
                                  data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                  output = list(
                                    syntax.file = paste0("temp_mgfr/mgfr_syntax_", "target", "_procrustes_", 0.50, "_", d, ".lgs"),
                                    target.file = paste0("temp_mgfr/target_mat_", d,".txt"),
                                    model.file = paste0("temp_mgfr/mgfr_output_", "target", "_procrustes_", 0.50, "_", d, ".txt"),
                                    results.file = paste0("temp_mgfr/mgfr_results_", "target", "_procrustes_", 0.50, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "target", "_procrustes_", 0.50, "_", d, ".csv")))
    t2.MGFR.w0.5.t <- Sys.time()
    exe.time$MGFR.w0.5.t <- round(as.numeric(difftime(t2.MGFR.w0.5.t, t1.MGFR.w0.5.t, units = "secs")),3)
    MGFR.w0.5.t.out <- summary_fit(fit = fit.mm$MGFR.w0.5.t, 
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors, 
                                   nitems = simout$nitems, 
                                   software = "lg",
                                   results.file = paste0("temp_mgfr/mgfr_results_", "target", "_procrustes_", 0.50, "_", d, ".csv"),
                                   param.file = paste0("temp_mgfr/mgfr_parameters_", "target", "_procrustes_", 0.50, "_", d, ".csv"))
    MGFR.w0.5.t.reordered <- factor_reorder(lambda.true = simout$lambda,                 
                                            lambda.est= MGFR.w0.5.t.out$param$lambda,
                                            phi.est = MGFR.w0.5.t.out$param$phi,  
                                            noninv.lambda =  MGFR.w0.5.t.out$inv_test)     # if needed, reorder the factors 
    factor.reordered$MGFR.w0.5.t <- ifelse(MGFR.w0.5.t.reordered$factor.reordered, 1, 0) 
    LL$MGFR.w0.5.t <- MGFR.w0.5.t.out$LL
    lambda$MGFR.w0.5.t <- MGFR.w0.5.t.reordered$lambda
    phi$MGFR.w0.5.t <- MGFR.w0.5.t.reordered$phi
    theta$MGFR.w0.5.t <- MGFR.w0.5.t.out$param$theta
  })
  
  # MG-FR with refined target rotation + 0.50 weight for the agreement criterion 
  try({
    t1.MGFR.w0.5.rt <- Sys.time()
    fit.mm$MGFR.w0.5.rt <- do_mgfr(data = simout$data,
                                   lambda = simout$lambda,
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors,
                                   nitems  = simout$nitems,
                                   rotation = "refinedtarget",
                                   A.weight = 0.50,
                                   rotation.args = list(rstarts = 30, max.iter = 10000),
                                   seed = 0, 
                                   data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                   output = list(
                                     syntax.file = paste0("temp_mgfr/mgfr_syntax_", "refinedtarget", "_procrustes_", 0.50, "_", d, ".lgs"),
                                     target.file = paste0("temp_mgfr/refinedtarget_mat_", d,".txt"),
                                     model.file = paste0("temp_mgfr/mgfr_output_", "refinedtarget", "_procrustes_", 0.50, "_", d, ".txt"),
                                     results.file = paste0("temp_mgfr/mgfr_results_", "refinetarget", "_procrustes_", 0.50, "_", d, ".csv"),
                                     param.file = paste0("temp_mgfr/mgfr_parameters_", "refinedtarget", "_procrustes_", 0.50, "_", d, ".csv")))
    t2.MGFR.w0.5.rt <- Sys.time()
    exe.time$MGFR.w0.5.rt <- round(as.numeric(difftime(t2.MGFR.w0.5.rt, t1.MGFR.w0.5.rt, units = "secs")),3)
    MGFR.w0.5.rt.out <- summary_fit(fit = fit.mm$MGFR.w0.5.rt, 
                                    ngroups = simout$ngroups,
                                    nfactors = simout$nfactors, 
                                    nitems = simout$nitems, 
                                    software = "lg", 
                                    results.file = paste0("temp_mgfr/mgfr_results_", "refinetarget", "_procrustes_", 0.50, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "refinedtarget", "_procrustes_", 0.50, "_", d, ".csv"))
    MGFR.w0.5.rt.reordered <- factor_reorder(lambda.true = simout$lambda,                 
                                             lambda.est= MGFR.w0.5.rt.out$param$lambda,
                                             phi.est = MGFR.w0.5.rt.out$param$phi, 
                                             noninv.lambda =  MGFR.w0.5.rt.out$inv_test)   # if needed, reorder the factors 
    factor.reordered$MGFR.w0.5.rt <- ifelse(MGFR.w0.5.rt.reordered$factor.reordered, 1, 0) 
    LL$MGFR.w0.5.rt <- MGFR.w0.5.rt.out$LL
    lambda$MGFR.w0.5.rt <- MGFR.w0.5.rt.reordered$lambda
    phi$MGFR.w0.5.rt <- MGFR.w0.5.rt.reordered$phi
    theta$MGFR.w0.5.rt <- MGFR.w0.5.rt.out$param$theta
  })
  
  # --------------------------------------------------
  # 2.1.2 0.10 weight for the agreement criterion 
  # --------------------------------------------------
  
  # MG-FR with oblimin rotation + 0.10 weight for the agreement criterion 
  try({
    t1.MGFR.w0.1.o <- Sys.time()
    fit.mm$MGFR.w0.1.o <- do_mgfr(data = simout$data,
                                  lambda = simout$lambda,
                                  ngroups = simout$ngroups,
                                  nfactors = simout$nfactors,
                                  nitems  = simout$nitems,
                                  rotation = "oblimin",
                                  A.weight = 0.10,
                                  rotation.args = list(rstarts = 30, max.iter = 10000),
                                  seed = 0,
                                  data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                  output = list(
                                    syntax.file = paste0("temp_mgfr/mgfr_syntax_", "oblimin", "_procrustes_", 0.10, "_", d, ".lgs"),
                                    model.file = paste0("temp_mgfr/mgfr_ouput_", "oblimin", "_procrustes_", 0.10, "_", d, ".txt"),
                                    results.file = paste0("temp_mgfr/mgfr_results_", "oblimin", "_procrustes_", 0.10, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "oblimin", "_procrustes_", 0.10, "_", d, ".csv")))
    t2.MGFR.w0.1.o <- Sys.time()
    exe.time$MGFR.w0.1.o <- round(as.numeric(difftime(t2.MGFR.w0.1.o, t1.MGFR.w0.1.o, units = "secs")),3)
    MGFR.w0.1.o.out <- summary_fit(fit = fit.mm$MGFR.w0.1.o, 
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors, 
                                   nitems = simout$nitems, 
                                   software = "lg", 
                                   results.file = paste0("temp_mgfr/mgfr_results_", "oblimin", "_procrustes_", 0.10, "_", d, ".csv"),
                                   param.file = paste0("temp_mgfr/mgfr_parameters_", "oblimin", "_procrustes_", 0.10, "_", d, ".csv"))
    MGFR.w0.1.o.reordered <- factor_reorder(lambda.true = simout$lambda,                     
                                            lambda.est= MGFR.w0.1.o.out$param$lambda,
                                            phi.est = MGFR.w0.1.o.out$param$phi, 
                                            noninv.lambda =  MGFR.w0.1.o.out$inv_test)   # if needed, reorder the factors 
    factor.reordered$MGFR.w0.1.o <- ifelse(MGFR.w0.1.o.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.1.o <- MGFR.w0.1.o.out$LL
    lambda$MGFR.w0.1.o <- MGFR.w0.1.o.reordered$lambda
    phi$MGFR.w0.1.o <- MGFR.w0.1.o.reordered$phi
    theta$MGFR.w0.1.o <- MGFR.w0.1.o.out$param$theta
  })
  
  # MG-FR with geomin rotation + 0.10 weight for the agreement criterion 
  try({
    t1.MGFR.w0.1.g <- Sys.time()
    fit.mm$MGFR.w0.1.g <- do_mgfr(data = simout$data,
                                  lambda = simout$lambda,
                                  ngroups = simout$ngroups,
                                  nfactors = simout$nfactors,
                                  nitems  = simout$nitems,
                                  rotation = "geomin",
                                  A.weight = 0.10,
                                  rotation.args = list(geomin.epsilon = 0.001,rstarts = 30, max.iter = 10000),
                                  seed = 0, 
                                  data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                  output = list(
                                    syntax.file = paste0("temp_mgfr/mgfr_syntax_", "geomin", "_procrustes_", 0.10, "_", d, ".lgs"),
                                    model.file = paste0("temp_mgfr/mgfr_output_", "geomin", "_procrustes_", 0.10, "_", d, ".txt"),
                                    results.file = paste0("temp_mgfr/mgfr_results_", "geomin", "_procrustes_", 0.10, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "geomin", "_procrustes_", 0.10, "_", d, ".csv")))
    t2.MGFR.w0.1.g <- Sys.time()
    exe.time$MGFR.w0.1.g <- round(as.numeric(difftime(t2.MGFR.w0.1.g, t1.MGFR.w0.1.g, units = "secs")),3)
    MGFR.w0.1.g.out <- summary_fit(fit = fit.mm$MGFR.w0.1.g, 
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors, 
                                   nitems = simout$nitems, 
                                   software = "lg", 
                                   results.file = paste0("temp_mgfr/mgfr_results_", "geomin", "_procrustes_", 0.10, "_", d, ".csv"),
                                   param.file = paste0("temp_mgfr/mgfr_parameters_", "geomin", "_procrustes_", 0.10, "_", d, ".csv"))
    MGFR.w0.1.g.reordered <- factor_reorder(lambda.true = simout$lambda,                  
                                            lambda.est= MGFR.w0.1.g.out$param$lambda,
                                            phi.est = MGFR.w0.1.g.out$param$phi, 
                                            noninv.lambda =  MGFR.w0.1.g.out$inv_test)   # if needed, reorder the factors 
    factor.reordered$MGFR.w0.1.g <- ifelse(MGFR.w0.1.g.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.1.g <- MGFR.w0.1.g.out$LL
    lambda$MGFR.w0.1.g <- MGFR.w0.1.g.reordered$lambda
    phi$MGFR.w0.1.g <- MGFR.w0.1.g.reordered$phi
    theta$MGFR.w0.1.g <- MGFR.w0.1.g.out$param$theta
  })
  
  # MG-FR with target rotation + 0.10 weight for the agreement criterion 
  try({
    t1.MGFR.w0.1.t <- Sys.time()
    fit.mm$MGFR.w0.1.t <- do_mgfr(data = simout$data,
                                  lambda = simout$lambda,
                                  ngroups = simout$ngroups,
                                  nfactors = simout$nfactors,
                                  nitems  = simout$nitems,
                                  rotation = "target",
                                  A.weight = 0.10,
                                  rotation.args = list(rstarts = 30, max.iter = 10000),
                                  seed = 0, 
                                  data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                  output = list(
                                    syntax.file = paste0("temp_mgfr/mgfr_syntax_", "target", "_procrustes_", 0.10, "_", d, ".lgs"),
                                    target.file = paste0("temp_mgfr/target_mat_", d,".txt"),
                                    model.file = paste0("temp_mgfr/mgfr_output_", "target", "_procrustes_", 0.10, "_", d, ".txt"),
                                    results.file = paste0("temp_mgfr/mgfr_results_", "target", "_procrustes_", 0.10, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "target", "_procrustes_", 0.10, "_", d, ".csv")))
    t2.MGFR.w0.1.t <- Sys.time()
    exe.time$MGFR.w0.1.t <- round(as.numeric(difftime(t2.MGFR.w0.1.t, t1.MGFR.w0.1.t, units = "secs")),3)
    MGFR.w0.1.t.out <- summary_fit(fit = fit.mm$MGFR.w0.1.t, 
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors, 
                                   nitems = simout$nitems, 
                                   software = "lg", 
                                   results.file = paste0("temp_mgfr/mgfr_results_", "target", "_procrustes_", 0.10, "_", d, ".csv"),
                                   param.file = paste0("temp_mgfr/mgfr_parameters_", "target", "_procrustes_", 0.10, "_", d, ".csv"))
    MGFR.w0.1.t.reordered <- factor_reorder(lambda.true = simout$lambda,                    
                                            lambda.est= MGFR.w0.1.t.out$param$lambda,
                                            phi.est = MGFR.w0.1.t.out$param$phi, 
                                            noninv.lambda =  MGFR.w0.1.t.out$inv_test)    # if needed, reorder the factors 
    factor.reordered$MGFR.w0.1.t <- ifelse(MGFR.w0.1.t.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.1.t <- MGFR.w0.1.t.out$LL
    lambda$MGFR.w0.1.t <- MGFR.w0.1.t.reordered$lambda
    phi$MGFR.w0.1.t <- MGFR.w0.1.t.reordered$phi
    theta$MGFR.w0.1.t <- MGFR.w0.1.t.out$param$theta
  })
  
  # MG-FR with refined target rotation + 0.10 weight for the agreement criterion 
  try({
    t1.MGFR.w0.1.rt <- Sys.time()
    fit.mm$MGFR.w0.1.rt <- do_mgfr(data = simout$data,
                                   lambda = simout$lambda,
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors,
                                   nitems  = simout$nitems,
                                   rotation = "refinedtarget",
                                   A.weight = 0.10,
                                   rotation.args = list(rstarts = 30, max.iter = 10000),
                                   seed = 0, 
                                   data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                   output = list(
                                     syntax.file = paste0("temp_mgfr/mgfr_syntax_", "refinedtarget", "_procrustes_", 0.10, "_", d, ".lgs"),
                                     target.file = paste0("temp_mgfr/refinedtarget_mat_", d,".txt"),
                                     model.file = paste0("temp_mgfr/mgfr_output_", "refinedtarget", "_procrustes_", 0.10, "_", d, ".txt"),
                                     results.file = paste0("temp_mgfr/mgfr_results_", "refinedtarget", "_procrustes_", 0.10, "_", d, ".csv"),
                                     param.file = paste0("temp_mgfr/mgfr_parameters_", "refinedtarget", "_procrustes_", 0.10, "_", d, ".csv")))
    t2.MGFR.w0.1.rt <- Sys.time()
    exe.time$MGFR.w0.1.rt <- round(as.numeric(difftime(t2.MGFR.w0.1.rt, t1.MGFR.w0.1.rt, units = "secs")),3)
    MGFR.w0.1.rt.out <- summary_fit(fit = fit.mm$MGFR.w0.1.rt, 
                                    ngroups = simout$ngroups,
                                    nfactors = simout$nfactors, 
                                    nitems = simout$nitems, 
                                    software = "lg", 
                                    results.file = paste0("temp_mgfr/mgfr_results_", "refinedtarget", "_procrustes_", 0.10, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "refinedtarget", "_procrustes_", 0.10, "_", d, ".csv"))
    MGFR.w0.1.rt.reordered <- factor_reorder(lambda.true = simout$lambda,                  
                                             lambda.est= MGFR.w0.1.rt.out$param$lambda,
                                             phi.est = MGFR.w0.1.rt.out$param$phi, 
                                             noninv.lambda =  MGFR.w0.1.rt.out$inv_test)   # if needed, reorder the factors 
    factor.reordered$MGFR.w0.1.rt <- ifelse(MGFR.w0.1.rt.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.1.rt <- MGFR.w0.1.rt.out$LL
    lambda$MGFR.w0.1.rt <- MGFR.w0.1.rt.reordered$lambda
    phi$MGFR.w0.1.rt <- MGFR.w0.1.rt.reordered$phi
    theta$MGFR.w0.1.rt <- MGFR.w0.1.rt.out$param$theta
  })
  
  # --------------------------------------------------
  # 2.1.2 0.05 weight for the agreement criterion 
  # --------------------------------------------------
  
  # MG-FR with oblimin rotation + 0.05 weight for the agreement criterion 
  try({
    t1.MGFR.w0.05.o <- Sys.time()
    fit.mm$MGFR.w0.05.o <- do_mgfr(data = simout$data,
                                   lambda = simout$lambda,
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors,
                                   nitems  = simout$nitems,
                                   rotation = "oblimin",
                                   A.weight = 0.05,
                                   rotation.args = list(rstarts = 30, max.iter = 10000),
                                   seed = 0,
                                   data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                   output = list(
                                     syntax.file = paste0("temp_mgfr/mgfr_syntax_", "oblimin", "_procrustes_", 0.05, "_", d, ".lgs"),
                                     model.file = paste0("temp_mgfr/mgfr_ouput_", "oblimin", "_procrustes_", 0.05, "_", d, ".txt"),
                                     results.file = paste0("temp_mgfr/mgfr_results_", "oblimin", "_procrustes_", 0.05, "_", d, ".csv"),
                                     param.file = paste0("temp_mgfr/mgfr_parameters_", "oblimin", "_procrustes_", 0.05, "_", d, ".csv")))
    t2.MGFR.w0.05.o <- Sys.time()
    exe.time$MGFR.w0.05.o <- round(as.numeric(difftime(t2.MGFR.w0.05.o, t1.MGFR.w0.05.o, units = "secs")),3)
    MGFR.w0.05.o.out <- summary_fit(fit = fit.mm$MGFR.w0.05.o, 
                                    ngroups = simout$ngroups,
                                    nfactors = simout$nfactors, 
                                    nitems = simout$nitems, 
                                    software = "lg", 
                                    results.file = paste0("temp_mgfr/mgfr_results_", "oblimin", "_procrustes_", 0.05, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "oblimin", "_procrustes_", 0.05, "_", d, ".csv"))
    MGFR.w0.05.o.reordered <- factor_reorder(lambda.true = simout$lambda,                   
                                             lambda.est= MGFR.w0.05.o.out$param$lambda,
                                             phi.est = MGFR.w0.05.o.out$param$phi, 
                                             noninv.lambda =  MGFR.w0.05.o.out$inv_test)    # if needed, reorder the factors 
    factor.reordered$MGFR.w0.05.o <- ifelse(MGFR.w0.05.o.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.05.o <- MGFR.w0.05.o.out$LL
    lambda$MGFR.w0.05.o <- MGFR.w0.05.o.reordered$lambda
    phi$MGFR.w0.05.o <- MGFR.w0.05.o.reordered$phi
    theta$MGFR.w0.05.o <- MGFR.w0.05.o.out$param$theta
  })
  
  # MG-FR with geomin rotation + 0.05 weight for the agreement criterion 
  try({
    t1.MGFR.w0.05.g <- Sys.time()
    fit.mm$MGFR.w0.05.g <- do_mgfr(data = simout$data,
                                   lambda = simout$lambda,
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors,
                                   nitems  = simout$nitems,
                                   rotation = "geomin",
                                   A.weight = 0.05,
                                   rotation.args = list(geomin.epsilon = 0.001,rstarts = 30, max.iter = 10000),
                                   seed = 0, 
                                   data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                   output = list(
                                     syntax.file = paste0("temp_mgfr/mgfr_syntax_", "geomin", "_procrustes_", 0.05, "_", d, ".lgs"),
                                     model.file = paste0("temp_mgfr/mgfr_output_", "geomin", "_procrustes_", 0.05, "_", d, ".txt"),
                                     results.file = paste0("temp_mgfr/mgfr_results_", "geomin", "_procrustes_", 0.05, "_", d, ".csv"),
                                     param.file = paste0("temp_mgfr/mgfr_parameters_", "geomin", "_procrustes_", 0.05, "_", d, ".csv")))
    t2.MGFR.w0.05.g <- Sys.time()
    exe.time$MGFR.w0.05.g <- round(as.numeric(difftime(t2.MGFR.w0.05.g, t1.MGFR.w0.05.g, units = "secs")),3)
    MGFR.w0.05.g.out <- summary_fit(fit = fit.mm$MGFR.w0.05.g, 
                                    ngroups = simout$ngroups,
                                    nfactors = simout$nfactors, 
                                    nitems = simout$nitems, 
                                    software = "lg", 
                                    results.file = paste0("temp_mgfr/mgfr_results_", "geomin", "_procrustes_", 0.05, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "geomin", "_procrustes_", 0.05, "_", d, ".csv"))
    MGFR.w0.05.g.reordered <- factor_reorder(lambda.true = simout$lambda,                   
                                             lambda.est= MGFR.w0.05.g.out$param$lambda,
                                             phi.est = MGFR.w0.05.g.out$param$phi, 
                                             noninv.lambda =  MGFR.w0.05.g.out$inv_test)     # if needed, reorder the factors 
    factor.reordered$MGFR.w0.05.g <- ifelse(MGFR.w0.05.g.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.05.g <- MGFR.w0.05.g.out$LL
    lambda$MGFR.w0.05.g <- MGFR.w0.05.g.reordered$lambda
    phi$MGFR.w0.05.g <- MGFR.w0.05.g.reordered$phi
    theta$MGFR.w0.05.g <- MGFR.w0.05.g.out$param$theta
  })
  
  # MG-FR with target rotation + 0.05 weight for the agreement criterion 
  try({
    t1.MGFR.w0.05.t <- Sys.time()
    fit.mm$MGFR.w0.05.t <- do_mgfr(data = simout$data,
                                   lambda = simout$lambda,
                                   ngroups = simout$ngroups,
                                   nfactors = simout$nfactors,
                                   nitems  = simout$nitems,
                                   rotation = "target",
                                   A.weight = 0.05,
                                   rotation.args = list(rstarts = 30, max.iter = 10000),
                                   seed = 0, 
                                   data.file = paste0("temp_mgfr/sim_data_", d, ".txt"),
                                   output = list(
                                     syntax.file = paste0("temp_mgfr/mgfr_syntax_", "target", "_procrustes_", 0.05, "_", d, ".lgs"),
                                     target.file = paste0("temp_mgfr/target_mat_", d,".txt"),
                                     model.file = paste0("temp_mgfr/mgfr_output_", "target", "_procrustes_", 0.05, "_", d, ".txt"),
                                     results.file = paste0("temp_mgfr/mgfr_results_", "target", "_procrustes_", 0.05, "_", d, ".csv"),
                                     param.file = paste0("temp_mgfr/mgfr_parameters_", "target", "_procrustes_", 0.05, "_", d, ".csv")))
    t2.MGFR.w0.05.t <- Sys.time()
    exe.time$MGFR.w0.05.t <- round(as.numeric(difftime(t2.MGFR.w0.05.t, t1.MGFR.w0.05.t, units = "secs")),3)
    MGFR.w0.05.t.out <- summary_fit(fit = fit.mm$MGFR.w0.05.t, 
                                    ngroups = simout$ngroups,
                                    nfactors = simout$nfactors, 
                                    nitems = simout$nitems, 
                                    software = "lg", 
                                    results.file = paste0("temp_mgfr/mgfr_results_", "target", "_procrustes_", 0.05, "_", d, ".csv"),
                                    param.file = paste0("temp_mgfr/mgfr_parameters_", "target", "_procrustes_", 0.05, "_", d, ".csv"))
    MGFR.w0.05.t.reordered <- factor_reorder(lambda.true = simout$lambda,                   
                                             lambda.est= MGFR.w0.05.t.out$param$lambda,
                                             phi.est = MGFR.w0.05.t.out$param$phi, 
                                             noninv.lambda =  MGFR.w0.05.t.out$inv_test)    # if needed, reorder the factors 
    factor.reordered$MGFR.w0.05.t <- ifelse(MGFR.w0.05.t.reordered$factor.reordered, 1, 0)
    LL$MGFR.w0.05.t <- MGFR.w0.05.t.out$LL
    lambda$MGFR.w0.05.t <- MGFR.w0.05.t.reordered$lambda
    phi$MGFR.w0.05.t <- MGFR.w0.05.t.reordered$phi
    theta$MGFR.w0.05.t <- MGFR.w0.05.t.out$param$theta
  })
  
  # convergence 
  for(i in 1:length(models)) {
    # the model did not converge if the model fit is null or if the parameters have not been estimated 
    if (is.null(fit.mm[[i]]) | is.null(lambda[[i]]) | is.null(phi[[i]]) | is.null(theta[[i]])) {
      conv.mm[[i]] <- 0
      # if the model fit and parameters are not null 
    } else if (!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])) {
      # check if there is an error message and if that error message indicates non-convergence
      if (sum(grepl("WARNING", fit.mm[[i]])) > 0){
        if(sum(grepl("WARNING: estimation procedure did not converge", fit.mm[[i]])) > 0 | sum(grepl("WARNING: maximum number of iterations reached without convergence", fit.mm[[i]])) > 0){
          conv.mm[[i]] <- 0 
        } else{
          conv.mm[[i]] <- 1 # if there is an error message that does not indicate non-convergence, then it might be related to inadmissible parameters or something else than non-convergence 
        }
        # check for missing values 
      } else if (sum(is.na(lambda[[i]])) > 0 | sum(is.na(phi[[i]])) > 0 | sum(is.na(theta[[i]])) > 0) {
        conv.mm[[i]] <- 0
      } else {
        conv.mm[[i]] <- 1
      }
    }
  }
  
  # inadmissible parameters
  for(i in 1:length(models)) {
    # if the models converged, check for inadmissible parameters 
    if (conv.mm[[i]] == 1) {
      # check for negative unique variances 
      neg.ov.var <- FALSE
      if(any(unlist(lapply(theta_mat2list(theta[[i]]), diag)) < 0.0)){ 
        neg.ov.var <- TRUE
      } 
      # check for negative factor variances 
      neg.lv.var <- FALSE
      if(any(unlist(lapply(phi_mat2list(phi[[i]]), diag)) < 0.0)){ 
        neg.lv.var <- TRUE
      } 
      # check for non-positive definite PHI matrix 
      non.positiveness <- FALSE
      if(!neg.lv.var){
        if(any(unlist(lapply(phi_mat2list(phi[[i]]), function(x) !matrixcalc::is.positive.definite(round(x,12)))))){
          non.positiveness <- TRUE
        }
      }
      # results are inadmissible if the model has negative unique variances, negative factor variances or a non-positive definite PHI matrix
      if(neg.ov.var| neg.lv.var | non.positiveness) { 
        inadmissable.res.mm[[i]] <- 1
      } else {
        inadmissable.res.mm[[i]] <- 0
      }
    } else{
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
  for(i in 1:length(models)){
    if(is.null(LL[[i]])){LL[[i]] <- NA}
    if(is.null(factor.reordered[[i]])){factor.reordered[[i]] <- NA}
  }
  
  # store the seeds for MG-FR 
  for(i in 1:length(models)){
    if(exists(paste0(models[[i]], ".out"))){
      seeds[[i]] <- get(paste0(models[[i]], ".out"))$seed
    }else{
      seeds[[i]] <- list(random.seed = NA, best.seed = NA)
    }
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
                                   sample.cov = phi_mat2list(phi[[i]]), # use the factor covariance matrix obtained from the measurement models 
                                   sample.nobs = simout$nobs)
        betaList <- lapply(lavInspect(fit.sm[[i]], "est"), "[[", "beta")
        betaList <- lapply(betaList, function(x) x[simout$lv.names,simout$lv.names])
        beta[[i]] <- phi_list2mat(betaList)}
    })
  }
  
  # convergence 
  for(i in 1:length(models)) {
    # the model did not converge if the model fit null or the estimated parameters are null 
    if (is.null(fit.sm[[i]]) | is.null(beta[[i]])) { 
      conv.sm[[i]] <- 0
      # if model fit is not null and the estimated parameters are not null 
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
    if(!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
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
    if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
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
  
  # for MG-FR, nothing changes, since it is already identified in this way (with mean factor variances of 1)
  
  # recovery of the measurement parameters based on the rescaled values 
  for(i in 1:length(models)){
    if(!is.null(fit.mm[[i]]) & !is.null(lambda[[i]]) & !is.null(phi[[i]]) & !is.null(theta[[i]])){
      res.mmodel <- print_mm_recovery(lambda.true = data.rescaled$lambda, lambda.est = lambda[[i]], phi.true = data.rescaled$phi, phi.est = phi[[i]], lambda.diff.bin = simout$loading.diff.bin)
      rmse.lambda.mgfr.rescaled[[i]] <- res.mmodel$rmse$lambda
      rmse.phi.mgfr.rescaled[[i]] <- res.mmodel$rmse$phi
      mad.load.diff.mgfr.rescaled[[i]] <- res.mmodel$mad.load.diff
    }else{
      rmse.lambda.mgfr.rescaled[[i]] <- rmse.phi.mgfr.rescaled[[i]] <- mad.load.diff.mgfr.rescaled[[i]] <- NA
    }
  }
  
  # recovery of the structural relations based on the rescaled values 
  for(i in 1:length(models)){
    if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
      res.smodel <- print_sm_recovery(beta.true = data.rescaled$beta, beta.est = beta[[i]])
      rmse.beta.mgfr.rescaled[[i]] <- res.smodel$rmse
    }else{
      rmse.beta.mgfr.rescaled[[i]] <- NA 
    }
  }
  
  # -----------------------------------------
  # 6. Export results 
  # -----------------------------------------
  
  # -------------------------------------------------
  # 6.1 Store estimated parameters 
  # -------------------------------------------------
  
  # The estimated measurement parameters from Latent Gold are stored per group, going from group 1, then group 2 etc, and these were saved automatically when estimating the models.
  # Here, we store the estimated structural relations per group 
  rotation.names <- c("oblimin","geomin", "target", "refinedtarget")
  for(i in 1:4){
    if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
      export_beta(beta = beta[[i]], param.file = paste0("temp_mgfr/mgfr_beta_", rotation.names[i], "_procrustes_", 0.50, "_",d, ".dat"))
    }
  }
  
  for(i in 5:8){
    j <- i - 4
    if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
      export_beta(beta = beta[[i]], param.file = paste0("temp_mgfr/mgfr_beta_", rotation.names[j], "_procrustes_", 0.10, "_",d, ".dat"))
    }
  }
  
  for(i in 9:11){
    j <- i - 8
    if(!is.null(fit.sm[[i]]) & !is.null(beta[[i]])){
      export_beta(beta = beta[[i]], param.file = paste0("temp_mgfr/mgfr_beta_", rotation.names[j], "_procrustes_", 0.05, "_",d, ".dat"))
    }
  }
  
  # -------------------------------------------------
  # 6.2 Store results to analyse 
  # -------------------------------------------------
  
  # except for multicollinearity, the results are saved per model 
  # for instance, for the rmse.lambda.R file, the results are saved as: rmse for MGFR.w0.5.o, then MGFR.w0.5.g, etc.
  
  dir.create(paste0("result/mgfr/", d))
  path <- paste0("result/mgfr/", d, "/")
  
  write.table(x = c(conds[d,], multicollinearity), file = paste0(path,"multicollinearity.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], LL), file = paste0(path,"loglikelihood.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], factor.reordered), file = paste0(path, "factor_reordered.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], exe.time), file = paste0(path, "computation_time.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], conv.mm), file = paste0(path, "convergence_mm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], inadmissable.res.mm), file = paste0(path, "inadmissable_res_mm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], conv.sm), file = paste0(path, "convergence_sm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], inadmissable.res.sm), file = paste0(path, "inadmissable_res_sm.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], seeds), file = paste0(path, "mgfr_seeds.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], rmse.lambda), file = paste0(path, "rmse_lambda.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], rmse.phi), file = paste0(path, "rmse_phi.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], rmse.beta), file = paste0(path, "rmse_beta.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], mad.load.diff), file = paste0(path, "mad_load_diff.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], rmse.lambda.mgfr.rescaled), file = paste0(path, "rmse_lambda_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], rmse.phi.mgfr.rescaled), file = paste0(path, "rmse_phi_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], rmse.beta.mgfr.rescaled), file = paste0(path, "rmse_beta_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  write.table(x = c(conds[d,], mad.load.diff.mgfr.rescaled), file = paste0(path, "mad_load_diff_mean_unit.dat"), append = T, sep = "\t", quote = F, col.names = F, row.names = F)
  
  #remove variables except the functions and conditions data set
  all.variables <- ls()
  variables.to.remove <- setdiff(all.variables, variables.to.keep)
  variables.to.remove <- variables.to.remove[variables.to.remove != "variables.to.keep"]
  rm(list = variables.to.remove)
  rm(list = c("all.variables","variables.to.remove"))
})
}


