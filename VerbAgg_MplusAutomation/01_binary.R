# Binary responses: no = 0, perhaps/yes = 1.
# Fits the squared-distance LSIRM and its Rasch baseline.
source("R/mplus_workflow.R")
run_verbagg(c("01_binary", "01_binary_baseline"), binary = TRUE)
