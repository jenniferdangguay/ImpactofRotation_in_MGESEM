# load libraries
library(lavaan)             # version 0.7-3
library(MplusAutomation)    # version 1.2
library(tidyverse)          # version 2.0.0
library(psych)              # version 2.6.5

# call on helper functions 
source('empirical_example/helper_functions.R')

# -------------------------------#
# 1. Clean data                  #
# -------------------------------#

# Country code: 
# 1 = austria 2 = bosnia 3 = croatia 4 = serbia

# read data from Meaning in Life Questionnaire (MLQ) from Jovanović et al. (2025) (the link to the data on OSF can be found in the manuscript: https://doi.org/10.1177/10731911241304223 )
# rename the items as "x1" ... "x10"
MLQ.data <- read.table("empirical_example/Study4MLQinvariance.txt", header = F)
colnames(MLQ.data) <- c("country", paste0("x", 1:10))
 
# read data from Satisfaction with Life scale (SWLS) from Jovanović et al. (2025) (the link to the data on OSF can be found in the manuscript: https://doi.org/10.1177/10731911241304223 )
# rename the items as "y1" ... "y5"
SWLS.data <- read.table("empirical_example/swls.txt", header = F)
colnames(SWLS.data) <- c("country", paste0("y", 1:5))
 
# combine the data from MLQ and SWLS 
Data <- cbind(SWLS.data, MLQ.data[,-1])

# transform the missing values of -99 to real NAs 
Data <- Data %>% mutate(across(everything(), function(x) na_if(x, -99)))
 
# how many rows have missing values on the items?
length(which(rowSums(is.na(Data[,-1]) > 0) > 0))
# 92 rows 
 
# remove rows with missing values 
Data.cleaned <- Data %>% drop_na()
 
# sample size per group 
Data.cleaned %>% group_by(country) %>% summarize(n = n())

# total sample size 
nrow(Data.cleaned) 

# save the cleaned data 
save(Data.cleaned, file = "empirical_example/mlq_swls_data_cleaned.RData")
write.table(Data.cleaned, file = "empirical_example/mlq_swls_data_cleaned.txt", sep ="," ,row.names = F, col.names = T)

# load the cleaned data 
load(file = "empirical_example/mlq_swls_data_cleaned.RData")

# -----------------------------------------#
# 2. Fit the measurement models            #
# -----------------------------------------#

#----------------------------------#
# 2.1 Measurement block for SWLS   #
#----------------------------------#

swls.items <- paste0("y", 1:5) 

# skewness and kurtosis range 
swls.skewness <- Data.cleaned %>% group_by(country) %>% 
  summarise(across(swls.items, function(x) round(moments::skewness(x),2))) %>% 
  pivot_longer(cols = swls.items, names_to = "item", values_to = "skewness")
range(swls.skewness$skewness) 
# -1.20  0.08

swls.kurtosis <- Data.cleaned %>% group_by(country) %>% 
  summarise(across(swls.items, function(x) round(moments::kurtosis(x),2))) %>% 
  pivot_longer(cols = swls.items, names_to = "item", values_to = "kurtosis")
range(swls.kurtosis$kurtosis) 
# 1.78 3.97

#---------------------------------------------------#
# 2.1.1 Perform Multigroup CFA (MG-CFA)             #
#---------------------------------------------------#

# Start with a configural model with free loadings for all groups   
CFA.swls.config.mod.std.lv <- 'SWLS =~ y1 + y2 + y3 + y4 + y5'
CFA.swls.config.fit.std.lv <- cfa(model = CFA.swls.config.mod.std.lv, 
                                  data = Data.cleaned, 
                                  group = "country", 
                                  std.lv = T) 
round(lavInspect(CFA.swls.config.fit.std.lv, "fit")[c("chisq", "df", "cfi", "tli", "rmsea", "srmr")],3)
# chisq      df     cfi     tli   rmsea    srmr 
# 119.300  20.000   0.951   0.902   0.152   0.039 
# the model fit is not acceptable based on RMSEA

# Inspect modification indices 
modindices(CFA.swls.config.fit.std.lv, sort = TRUE)

# Free the residual covariances between item 1 and item 2 for Bosnia and Herzegovina (country = 2), 
# and between item 2 and item 5 for Croatia (country = 3) and Serbia (country = 4)
CFA.swls.config.mod2.std.lv <- 'SWLS =~ y1 + y2 + y3 + y4 + y5
y1 ~~ c(0,NA,0,0)*y2
y2 ~~ c(0,0,NA,NA)*y5'
CFA.swls.config.fit2.std.lv <- cfa(model = CFA.swls.config.mod2.std.lv, 
                                   data = Data.cleaned, 
                                   group = "country", 
                                   std.lv = T) 
round(lavInspect(CFA.swls.config.fit2.std.lv, "fit")[c("chisq", "df", "cfi", "tli", "rmsea", "srmr")],3)
#chisq     df    cfi    tli  rmsea   srmr 
#33.875 17.000  0.992  0.980  0.068  0.020
# the model fit is acceptable 

# Fit the metric invariance model 
CFA.swls.metric.fit.std.lv <- cfa(model = CFA.swls.config.mod2.std.lv, 
                                  data = Data.cleaned, 
                                  group = "country", 
                                  std.lv = T,
                                  group_equal = "loadings") 

# Compare configural model and metric invariance model
# chi-square difference test 
LRT.result <- lavTestLRT(CFA.swls.config.fit2.std.lv, CFA.swls.metric.fit.std.lv)
chisq.diff.p <- LRT.result$`Pr(>Chisq)`[2] # chi-square difference test is significant (p < 0.05)   

# change in CFI
CFI1 <- fitmeasures(CFA.swls.config.fit2.std.lv)["cfi"]
CFI2 <- fitmeasures(CFA.swls.metric.fit.std.lv)["cfi"]
CFI.diff <- abs(CFI2-CFI1)
# change in CFI < 0.01

# change in RMSEA
RMSEA1 <- fitmeasures(CFA.swls.config.fit2.std.lv)["rmsea"]
RMSEA2 <-fitmeasures(CFA.swls.metric.fit.std.lv)["rmsea"]
RMSEA.diff <- abs(RMSEA2-RMSEA1)
# change in RMSEA < 0.015

# RMSEA_D (see Savalei et al., 2024: https://doi.org/10.1037/met0000537 )
D <- LRT.result$`Chisq diff`[2]
dfD <- LRT.result$`Df diff`[2]
G <- 4 # number of groups
num <- D-dfD
denom <- dfD*(nrow(Data.cleaned) - G)
RMSEA.D <- sqrt(num/(denom/G))
# RMSEA_D < 0.08

# full metric invariance is supported! 

# Select the marker variable by inspecting the loadings of the configural model 
lapply(lavInspect(CFA.swls.config.fit2.std.lv, "est"), "[[", "lambda")
# We pick item 4 as the marker, since it has the largest agreement across groups and no residual covariances  

# Fit the final configural model using the marker variable 
CFA.swls.config.mod.marker <- 'SWLS =~ y4 + y1 + y2 + y3 + y5
y1 ~~ c(0,NA,0,0)*y2
y2 ~~ c(0,0,NA,NA)*y5'
CFA.swls.config.fit.marker <- cfa(model = CFA.swls.config.mod.marker, 
                                  data = Data.cleaned, 
                                  group = "country") 


# Inspect the loadings 
lambda.swls.CFA <- lapply(lavInspect(CFA.swls.config.fit.marker, "est"), "[[", "lambda")
lambda.swls.CFA <- lapply(lambda.swls.CFA, function(x) x[swls.items, , drop = FALSE]) # reorder the items 
lapply(lambda.swls.CFA, function(x) round(x,3))

# Inspect the factor (co-)variances 
phi.swls.CFA <- lapply(lavInspect(CFA.swls.config.fit.marker, "est"), "[[", "psi")

# Inspect the residual (co-)variances  
theta.swls.CFA <- lapply(lavInspect(CFA.swls.config.fit.marker, "est"), "[[", "theta")
theta.swls.CFA <- lapply(theta.swls.CFA, function(x) x[swls.items, swls.items, drop = FALSE]) # reorder the items 

# ---------------------------------------------------#
# 2.2 Measurement block for MLQ factors              #
# ---------------------------------------------------#

presence.items <- c("x1", "x4", "x5", "x6", "x9")
search.items <- c("x2", "x3", "x7", "x8", "x10")

# skewness and kurtosis range 
mlq.skewness <- Data.cleaned %>% group_by(country) %>% 
  summarise(across(c(presence.items,search.items), function(x) round(moments::skewness(x),2))) %>% 
  pivot_longer(cols = c(presence.items,search.items), names_to = "item", values_to = "skewness")
range(mlq.skewness$skewness) 
#  -1.17  0.05

mlq.kurtosis <- Data.cleaned %>% group_by(country) %>% 
  summarise(across(c(presence.items,search.items), function(x) round(moments::kurtosis(x),2))) %>% 
  pivot_longer(cols = c(presence.items,search.items), names_to = "item", values_to = "kurtosis")
range(mlq.kurtosis$kurtosis) 
# 1.67 3.70

# ---------------------------------------------#
#  2.2.1 Perform multigroup CFA (MG-CFA)       #
# ---------------------------------------------#

# Start with a configural model with free loadings for all groups 
CFA.mlq.config.mod.std.lv <- '
presence =~ x1 + x4 + x5 + x6 + x9
search =~ x2 + x3 + x7 + x8 + x10'
CFA.mlq.config.fit.std.lv <- cfa(model = CFA.mlq.config.mod.std.lv, 
                                 data = Data.cleaned, 
                                 group = "country", 
                                 std.lv = T) 
round(lavInspect(CFA.mlq.config.fit.std.lv, "fit")[c("chisq", "df", "cfi", "tli", "rmsea", "srmr")],3)
#chisq      df     cfi     tli   rmsea    srmr 
#647.775 136.000   0.911   0.883   0.132   0.106 
# the model fits poorly based on RMSEA

# Identify non-invariant loadings 
# - fit the metric invariant model for the misspecified MG-CFA 
# - perform a Score test to test which equality constraints should be freed 
CFA.mlq.metric.fit.std.lv <- cfa(model = CFA.mlq.config.mod.std.lv, 
                                 data = Data.cleaned, 
                                 group = "country", 
                                 std.lv = T, 
                                 group_equal = "loadings") 
invariance.tests <- lavTestScore(CFA.mlq.metric.fit.std.lv)$uni
alpha <- 0.05
alpha_bonf <- alpha/nrow(invariance.tests)
sig.invariance.tests <- invariance.tests[invariance.tests$p.value < alpha_bonf,] 
sig.invariance.tests.sorted <- sig.invariance.tests[order(sig.invariance.tests$X2, decreasing = TRUE), ]
param.tab <- parTable(CFA.mlq.metric.fit.std.lv) # match the parameter labels to the loadings 
p1 <- sig.invariance.tests.sorted$lhs[1]
p2 <- sig.invariance.tests.sorted$rhs[1]
free.constraint <- paste(param.tab[param.tab$plabel == p1, "lhs"], "=~", param.tab[param.tab$plabel == p1, "rhs"])
free.constraint 
# the loading "search =~ x3" is non-invariant and should be free across groups

# Fit the partial metric invariance model, freeing 'x3' on search across groups
CFA.mlq.partial.metric.fit.std.lv <- cfa(model = CFA.mlq.config.mod.std.lv, 
                                         data = Data.cleaned, 
                                         group = "country", 
                                         std.lv = T, 
                                         group_equal = "loadings",
                                         group_partial = "search =~ x3") 

# Compare the configural model and the partial metric invariance model 
# chi-square difference test  
LRT.result <- lavTestLRT(CFA.mlq.config.fit.std.lv, CFA.mlq.partial.metric.fit.std.lv)
chisq.diff.p <- LRT.result$`Pr(>Chisq)`[2]
# chi-square difference test is significant (p < 0.05) 

# change in CFI
CFI1 <- fitmeasures(CFA.mlq.config.fit.std.lv)["cfi"]
CFI2 <- fitmeasures(CFA.mlq.partial.metric.fit.std.lv)["cfi"]
CFI.diff <- abs(CFI2-CFI1)
# change in CFI < 0.01

# change in RMSEA
RMSEA1 <- fitmeasures(CFA.mlq.config.fit.std.lv)["rmsea"]
RMSEA2 <- fitmeasures(CFA.mlq.partial.metric.fit.std.lv)["rmsea"]
RMSEA.diff <- abs(RMSEA2-RMSEA1)
# change in RMSEA < 0.015

# RMSEA_D (see Savalei et al., 2024: https://doi.org/10.1037/met0000537 )
D <- LRT.result$`Chisq diff`[2]
dfD <- LRT.result$`Df diff`[2]
G <- 4 # number of groups
num <- D-dfD
denom <- dfD*(nrow(Data.cleaned) - G)
RMSEA.D <- sqrt(num/(denom/G))
# RMSEA.D < 0.08

# partial metric invariance is supported! 

# Select the marker variables 
# - inspect modification indices (using 10.82 as a threshold for MI)
modind.all <- modindices(CFA.mlq.config.fit.std.lv, sort = TRUE)
modind.subset <- modind.all[modind.all$mi > 10.82,]
# we choose items 1 and 8 as the markers for presence and search, respectively, because 
# they are invariant and do not have crossloadings or residual covariances as indicated by the modification indices 

# Fit the configural model with the marker variables 
CFA.mlq.config.mod.marker <- '
presence =~ x1 + x4 + x5 + x6 + x9
search =~ x8 + x2 + x3 + x7 + x10'
CFA.mlq.config.fit.marker <- cfa(model = CFA.mlq.config.mod.marker, 
                                 data = Data.cleaned, 
                                 group = "country") 

# Inspect the loading of the misspecified CFA 
lambda.mlq.CFA.misspecified <- lapply(lavInspect(CFA.mlq.config.fit.marker, "est"), "[[", "lambda")
lambda.mlq.CFA.misspecified <- lapply(lambda.mlq.CFA.misspecified, function(x) x[paste0("x", 1:10), , drop = FALSE]) # reorder the items
lapply(lambda.mlq.CFA.misspecified, function(x) round(x,3))

# Inspect the factor (co-)variances of the misspecified MG-CFA 
phi.mlq.CFA.misspecified <- lapply(lavInspect(CFA.mlq.config.fit.marker, "est"), "[[", "psi")

# Inspect the residual (co-)variances of the misspecified CFA 
theta.mlq.CFA.misspecified <- lapply(lavInspect(CFA.mlq.config.fit.marker, "est"), "[[", "theta")
theta.mlq.CFA.misspecified <- lapply(theta.mlq.CFA.misspecified, function(x) x[paste0("x", 1:10), paste0("x", 1:10), drop = FALSE]) # reorder the items 

# Try freeing the residual covariances as in MG-EFA (see below)
# CFA.mlq.config.mod.std.lv2 <- '
# presence =~ x1 + x4 + x5 + x6 + x9
# search =~ x2 + x3 + x7 + x8 + x10
# x7 ~~ c(0,0,NA,NA)*x10
# x4 ~~ c(NA,0,0,0)*x9
# x3 ~~ c(0,NA,0,0)*x7'
# CFA.mlq.config.fit.std.lv2 <- cfa(model = CFA.mlq.config.mod.std.lv2,
#                                   data = Data.cleaned,
#                                   group = "country",
#                                   std.lv = T)
# round(lavInspect(CFA.mlq.config.fit.std.lv2, "fit")[c("chisq", "df", "cfi", "tli", "rmsea", "srmr")],3)
# # chisq      df     cfi     tli   rmsea    srmr
# # 538.121 132.000   0.930   0.904   0.119   0.104
# # # The fit based on RMSEA is still very poor

# ----------------------------------------#
#  2.2.2 Perform multigroup EFA (MG-EFA)  #
# ----------------------------------------#

# Fit the configural model without rotation 
EFA.mlq.config.mod <- '
efa("set1")*presence + 
efa("set1")*search =~
x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10'
EFA.mlq.config.fit <- sem(EFA.mlq.config.mod, 
                          data = Data.cleaned, 
                          group = "country", 
                          rotation = "none")
round(lavInspect(EFA.mlq.config.fit, "fit")[c("chisq", "df", "cfi", "tli", "rmsea", "srmr")],3)
#chisq      df     cfi     tli   rmsea    srmr 
#265.000 104.000   0.972   0.952   0.085   0.025 
# the model fit is improved but still not acceptable based on RMSEA

# Inspect modification indices 
modindices(EFA.mlq.config.fit, sort = TRUE)

# Free residual covariances between items 7 and 10 for Croatia and Serbia,
# between items 4 and 9 for Austria, and between items 3 and 7 for Bosnia and
# Herzegovina
EFA.mlq.config.mod2 <- '
efa("set1")*presence + 
efa("set1")*search =~
x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10
x7 ~~ c(0,0,NA,NA)*x10
x4 ~~ c(NA,0,0,0)*x9
x3 ~~ c(0,NA,0,0)*x7'
EFA.mlq.config.fit2 <- sem(EFA.mlq.config.mod2, 
                           data = Data.cleaned, 
                           group = "country", 
                           rotation = "none")
round(lavInspect(EFA.mlq.config.fit2, "fit")[c("chisq", "df", "cfi", "tli", "rmsea", "srmr")],3)
#chisq      df     cfi     tli   rmsea    srmr 
#182.392 100.000   0.986   0.974   0.062   0.021
# the model fit is acceptable!

# Fit the metric invariance model of MG-EFA 
EFA.mlq.metric.fit <- sem(EFA.mlq.config.mod2, 
                          data = Data.cleaned, 
                          group = "country", 
                          rotation = "none", 
                          group_equal = "loadings") 

# Compare configural model and metric invariance model 
# chi-square difference test 
LRT.result <- lavTestLRT(EFA.mlq.config.fit2, EFA.mlq.metric.fit)
chisq.diff.p <- LRT.result$`Pr(>Chisq)`[2]
# chi-square difference test is significant (p < 0.05)

# change in CFI
CFI1 <- fitmeasures(EFA.mlq.config.fit2)["cfi"]
CFI2 <- fitmeasures(EFA.mlq.metric.fit)["cfi"]
CFI.diff <- abs(CFI2-CFI1)
# change in CFI > 0.01

# change in RMSEA
RMSEA1 <- fitmeasures(EFA.mlq.config.fit2)["rmsea"]
RMSEA2 <- fitmeasures(EFA.mlq.metric.fit)["rmsea"]
RMSEA.diff <- abs(RMSEA2-RMSEA1)
# change in RMSEA > 0.015 

# RMSEA_D (associated with the chi-square difference test, see Savalei et al., 2024: https://doi.org/10.1037/met0000537 )
D <- LRT.result$`Chisq diff`[2]
dfD <- LRT.result$`Df diff`[2]
G <- 4 # number of groups
num <- D-dfD
denom <- dfD*(nrow(Data.cleaned) - G)
RMSEA.D <- sqrt(num/(denom/G))
# RMSEA_D > 0.08

# metric invariance is not supported!

# ---------------------------------------------------------------------------#
# 2.2.3. Perform multigroup factor rotation (MG-FR) using Latent Gold (LG)   #
# ---------------------------------------------------------------------------#

# Use the following lines to run MG-FR in LG and store the results on your local computer
# - change the 'inp' and 'out' object based on the desired simple structure criterion and weight for the agreement criterion
exe <- "C:/Program Files/LatentGOLD6.1/lg61.exe" # path indicating LG's software location 
inp <- "empirical_example/mgfr_syntax_mlq_target_procrustes_0.1.lgs" # path indicating MG-FR syntax for LG
out <- "empirical_example/mgfr_output_mlq_target_procrustes_0.1.txt" # path indicating where to store the output 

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
file.exists(out)

# ---------------------------------------------------------------#
# MG-FR using Geomin and w = 0.1 on the agreement criterion      # 
# ---------------------------------------------------------------#

# Read the results
MGFR.g.w0.1.res <- summary_mgfr(group.names = c("AUSTRIA", "BOSNIA", "CROATIA", "SERBIA"), 
                                factor.names = c("search", "presence"),    # the factors are switched for all groups
                                item.names = paste0("x", 1:10),  
                                param.file = "empirical_example/mgfr_parameter_mlq_geomin_procrustes_0.1.csv",
                                results.file = "empirical_example/mgfr_result_mlq_geomin_procrustes_0.1.csv")

# Inspect loadings but take care of the factor order switching 
MGFR.g.w0.1.lambda.reordered <- MGFR.g.w0.1.res$param$lambda[, c("presence", "search"),]
round(MGFR.g.w0.1.lambda.reordered,3)

# Inspect factor (co-)variances but take care of the factor order switching 
MGFR.g.w0.1.phi.reordered <- MGFR.g.w0.1.res$param$phi[c("presence", "search"), c("presence", "search"),]
round(MGFR.g.w0.1.phi.reordered,2)

# Inspect residual (co-)variances 
round(MGFR.g.w0.1.res$param$theta,2)

# Identify significant loading differences using the Wald tests across groups (i.e., Wald(=)) but take care of the factor order switching
MGFR.g.w0.1.wald.statistic.equal.p.reordered <- MGFR.g.w0.1.res$wald$waldstatistics.equal.p[, c("presence", "search")]
round(MGFR.g.w0.1.wald.statistic.equal.p.reordered,3)
P.mlq <- 10 # number of items for MLQ
Q.mlq <- 2  # number of factors for MLQ
alpha_bonf <- 0.05/(P.mlq*Q.mlq)
MGFR.g.w0.1.load.diff.sig <- MGFR.g.w0.1.wald.statistic.equal.p.reordered < alpha_bonf

# ---------------------------------------------------------------#
# MG-FR using Target and w = 0.1 on the agreement criterion      # 
# ---------------------------------------------------------------#

# Create a target matrix for each group
# - first, standardized the MG-FR solution with geomin 
# - absolute standardized loadings greater than or equal to .2 are unspecified in the target matrix 
MGFR.g.w0.1.standardized <- standardizedParam(lambda.est = MGFR.g.w0.1.lambda.reordered, 
                                              phi.est = MGFR.g.w0.1.phi.reordered, 
                                              theta.est = MGFR.g.w0.1.res$param$theta)
round(MGFR.g.w0.1.standardized$lambda,3)

target.mat <- array(0, dim = c(10,2,4))
rownames(target.mat) <- paste0("x", 1:10)
colnames(target.mat) <- c("presence", "search")
for(g in 1:4){
  target.mat[,,g] <- ifelse(abs(MGFR.g.w0.1.standardized$lambda[,,g]) >= 0.2, ".", "0")
}


# Save the target matrix for each group 
write.table(target.mat[,,1],file = "empirical_example/target_mat.txt", sep =" " ,row.names = F, col.names = F, quote = F)
for(g in 2:4){
  blank.line <- matrix("", nrow = 1, ncol = 2)
  write.table(rbind(blank.line,target.mat[,,g]),file = "empirical_example/target_mat.txt", append = T, sep =" " ,row.names = F, col.names = F, quote = F)
}



# Read the results
MGFR.t.w0.1.res <- summary_mgfr(group.names = c("AUSTRIA", "BOSNIA", "CROATIA", "SERBIA"), 
                                factor.names = c("presence", "search"), 
                                item.names = paste0("x", 1:10), 
                                param.file = "empirical_example/mgfr_parameter_mlq_target_procrustes_0.1.csv",
                                results.file = "empirical_example/mgfr_result_mlq_target_procrustes_0.1.csv")

# Inspect loadings 
round(MGFR.t.w0.1.res$param$lambda,3)

# Inspect factor (co-)variances 
round(MGFR.t.w0.1.res$param$phi,3)

# Inspect residual (co-)variances  
round(MGFR.t.w0.1.res$param$theta,3)

# Identify significant loading differences using Wald tests across groups (i.e., Wald(=)) 
round(MGFR.t.w0.1.res$wald$waldstatistics.equal.p,3)
P.mlq <- 10 # number of items for MLQ
Q.mlq <- 2  # number of factors for MLQ
alpha_bonf <- 0.05/(P.mlq*Q.mlq)
MGFR.t.w0.1.load.diff.sig <- MGFR.t.w0.1.res$wald$waldstatistics.equal.p < alpha_bonf

# ---------------------------------------------------------------------------#
# 2.2.4. Perform Mutligroup Alignment (MG-A) using Mplus                     #
# ---------------------------------------------------------------------------#

# Prepare data for Mplus   
prepareMplusData(Data.cleaned, "empirical_example/mlq_swls_data_cleaned.dat")

# ------------------------------------#
# MG-A with Target rotation           # 
# ------------------------------------#

# Run model in Mplus and store results on your local computer
runModels("empirical_example/alignment_mlq_target.inp")

# Read results  
alignment.t.res <- summary_alignment(group.names = c("AUSTRIA", "BOSNIA", "CROATIA", "SERBIA"), 
                                     factor.names = c("presence", "search"), 
                                     item.names = paste0("x", 1:10),  
                                     results.file = "empirical_example/alignment_mlq_target.out")

# Inspect loadings 
round(alignment.t.res$lambda,3)

# Inspect factor (co-)variances 
round(alignment.t.res$phi,3)

# Inspect residual (co-)variances 
round(alignment.t.res$theta,3)

#-------------------------------------------------------------------------------# 
# 2.2.5 Rescale the measurement models by fixing the mean factor variances to 1 #
#-------------------------------------------------------------------------------#

# Rescale MG-CFA for the SWLS block 

# rescaling constant 'c_q' per factor
c_q <- sqrt(mean(unlist(phi.swls.CFA)))
# rescale factor loadings using 'c_q'
lambda.swls.CFA.rescale <- lapply(lambda.swls.CFA, function(x) x*c_q)
# rescale factor (co-)variances using 'c_q'
phi.swls.CFA.rescale <- lapply(phi.swls.CFA, function(x) x/ c_q^2)
# check whether the mean factor variance is 1
mean(unlist(phi.swls.CFA.rescale))

# note to rescale the models for the MLQ block, we can use directly the
# factor_rescale_mean_unit_variance() function, which does the same steps as
# above

# Rescale misspecified MG-CFA for the MLQ block 
CFA.misspecified.rescale <-  factor_rescale_mean_unit_variance(lambda = list2mat(lambda.mlq.CFA.misspecified),
                                                               phi = list2mat(phi.mlq.CFA.misspecified))

# Rescale MG-FR Target + w = 0.1 for the MLQ block
MGFR.t.w0.1.rescale <- factor_rescale_mean_unit_variance(lambda = MGFR.t.w0.1.res$param$lambda, 
                                                         phi = MGFR.t.w0.1.res$param$phi)

# Rescale MG-A with Target for the MLQ block
alignment.t.rescale <- factor_rescale_mean_unit_variance(lambda = alignment.t.res$lambda, 
                                                         phi = alignment.t.res$phi)

#-----------------------------------------------------------------------------# 
# 2.2.6 Compute the model-implied factor variance-covariance matrix of step 1 #
#-----------------------------------------------------------------------------#

# First, assemble Lambda and Theta matrices from each measurement blocks

# CFA Life Satisfaction + misspecified CFA Meaning of Life 
LAMBDA.cfa.misspecified <- list()
THETA.cfa.misspecified <- list()
group.names <- c("AUSTRIA", "BOSNIA", "CROATIA", "SERBIA")
for(g in 1:4){
  LAMBDA.cfa.misspecified[[g]] <- lav_matrix_bdiag(lambda.swls.CFA.rescale[[g]], CFA.misspecified.rescale$lambda[,,g])
  THETA.cfa.misspecified[[g]] <- lav_matrix_bdiag(theta.swls.CFA[[g]], theta.mlq.CFA.misspecified[[g]])
}
names(LAMBDA.cfa.misspecified) <- names(THETA.cfa.misspecified) <- group.names

# CFA Life Satisfaction + MG-FR (T + w = 0.1) Meaning of Life 
LAMBDA.MGFR.t.w0.1 <- list()
THETA.MGFR.t.w0.1 <- list()
for(g in 1:4){
  LAMBDA.MGFR.t.w0.1[[g]] <- lav_matrix_bdiag(lambda.swls.CFA.rescale[[g]], MGFR.t.w0.1.rescale$lambda[,,g])
  THETA.MGFR.t.w0.1[[g]] <- lav_matrix_bdiag(theta.swls.CFA[[g]], MGFR.t.w0.1.res$param$theta[,,g])
}
names(LAMBDA.MGFR.t.w0.1) <- names(THETA.MGFR.t.w0.1) <- group.names

# CFA Life Satisfaction + MG-A (T) Meaning of Life 
LAMBDA.alignment.t <- list()
THETA.alignment.t <- list()
for(g in 1:4){
  LAMBDA.alignment.t[[g]] <- lav_matrix_bdiag(lambda.swls.CFA.rescale[[g]], alignment.t.rescale$lambda[,,g])
  THETA.alignment.t[[g]] <- lav_matrix_bdiag(theta.swls.CFA[[g]], alignment.t.res$theta[,,g])
}
names(LAMBDA.alignment.t) <- names(THETA.alignment.t) <- group.names

# Get the biased (observed) sample factor covariance matrix (S)
N <- list()
S <- list()
for(g in 1:4){
  N[[g]] <- sum(Data.cleaned$country == g)
  S[[g]] <- cov(Data.cleaned[Data.cleaned$country == g, -1])* ((N[[g]]-1)/N[[g]])
}
names(N) <- names(S) <- group.names

# Per group, compute the model-implied factor covariance matrix (PHI), which is
# used as input for the structural model step, using the maximum likelihood
# mapping matrix from Rosseel and Loh (2024)
# - the function compute_PHI() computes the ML mapping matrix and the PHI matrix of each group

PHI.cfa.misspecified <- compute_PHI(lambda = LAMBDA.cfa.misspecified, 
                                    theta = THETA.cfa.misspecified, 
                                    biased.sample.cov = S)
PHI.MGFR.t.w0.1 <- compute_PHI(lambda = LAMBDA.MGFR.t.w0.1, 
                               theta = THETA.MGFR.t.w0.1, 
                               biased.sample.cov = S)
PHI.alignment.t <- compute_PHI(lambda = LAMBDA.alignment.t, 
                               theta = THETA.alignment.t, 
                               biased.sample.cov = S)

#-------------------------------------------------#
# 3. Estimate the structural relations            #
#-------------------------------------------------#

# Regress SWLS on presence and search for meaning of life 
struc.mod <- '
SWLS ~ presence + search  
presence ~~ search 
'
# Fit the structural model using the model-implied factor covariance matrix computed from above
struc.fit.cfa.misspecified <- sem(model = struc.mod, 
                                  sample.cov = PHI.cfa.misspecified, 
                                  sample.nobs = N)
struc.fit.MGFR.t.w0.1 <- sem(model = struc.mod, 
                             sample.cov = PHI.MGFR.t.w0.1, 
                             sample.nobs = N)
struc.fit.alignment.t <- sem(model = struc.mod, 
                             sample.cov = PHI.alignment.t, 
                             sample.nobs = N)


# Inspect path coefficients 
beta.cfa.misspecified <- lapply(lavInspect(struc.fit.cfa.misspecified,"est"), "[[", "beta")
beta.MGFR.t.w0.1 <- lapply(lavInspect(struc.fit.MGFR.t.w0.1,"est"), "[[", "beta")
beta.alignment.t <- lapply(lavInspect(struc.fit.alignment.t,"est"), "[[", "beta")



