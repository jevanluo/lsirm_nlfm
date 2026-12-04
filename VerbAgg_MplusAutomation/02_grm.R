# Ordered responses: no = 1, perhaps = 2, yes = 3.
# Fits the reference squared-distance GRM and its unit-slope baseline.
source("R/mplus_workflow.R")
run_verbagg(c("02_grm", "02_grm_baseline"))
