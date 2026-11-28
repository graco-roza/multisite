source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
reps <- as.integer(Sys.getenv("ST6_REPS","100"))
out <- work6(seq_len(reps),function(rep) {
  if(rep%%10L==1L) message("Phase V paired replay ",rep," of ",reps)
  # Original Phase V simulation states and main regularization grid.
  sim <- st5_simulate(8000L+rep)
  b <- c(32L,128L)
  d <- st6_data(sim,budget=max(b),draws=4,seed=834)
  result <- bind6(lapply(b,function(k) {
    z <- st6_subset(d,d$sample_index<=k)
    v <- st6_validate(z,"temporal")
    a <- subset(v$importance,architecture=="M0"&estimand=="signed")
    data.frame(replicate=rep,budget=k,candidate_rows=nrow(z$rows),a)
  }))
  allocation <- NULL
  if(rep<=16L) {
    z <- st6_data(sim,budget=128L,draws=16L,seed=834,allocation_seed=42L)
    stopifnot(identical(d$rows$sites,z$rows$sites))
    delta <- rowsum(d$phi-z$phi,d$rows$period)/128
    allocation <- data.frame(replicate=rep,process=colnames(delta),
         rms_period_difference=sqrt(colMeans(delta^2)),
         allocation_row_mc_se=sqrt(colMeans(d$se^2,na.rm=TRUE)))
  }
  list(importance=result,allocation=allocation)
})
write6(bind6(lapply(out,`[[`,"importance")),"legacy_importance")
write6(bind6(lapply(out,`[[`,"allocation")),"legacy_allocation")
