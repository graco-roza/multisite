source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
reps <- as.integer(Sys.getenv("ST6_REPS","100"))
r <- work6(seq_len(reps),function(i) {
  # Same panels and combinations as the main cancellation run; omit only D0.
  sim <- st6_cancellation(60100L+i,n=22,species=48,pairs=15,scenario="balanced")
  z <- st6_data(sim,budget=96L,abundance=TRUE,draws=4,seed=841)
  b <- st6_validate(z,baseline=FALSE,directional=TRUE)
  b$importance <- subset(b$importance,process=="numerical"&
    ((estimand=="signed"&architecture%in%c("M0","M1")) | architecture=="directional"))
  cbind(replicate=i,b$importance)
})
write6(bind6(r),"cancellation_without_baseline")
