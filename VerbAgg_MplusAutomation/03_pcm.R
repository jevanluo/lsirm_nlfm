# Illustrative 24-item PCM with adjacent-category logits.
# Fits the squared-distance PCM and its baseline using Mplus (GPCM) and unit slopes.
source("R/mplus_workflow.R")
run_verbagg(c("03_pcm", "03_pcm_baseline"))
