source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
settings <- expand.grid(k=c(2,3,4,6),m=1:3,
                        response=c("incidence","relative_abundance"),replicate=1:8,
                        stringsAsFactors=FALSE)
support_only <- as.logical(Sys.getenv("ST6_ORDER_WEIGHTS_ONLY","FALSE"))
out <- work6(seq_len(nrow(settings)),function(i) {
  q <- settings[i,]
  abundance <- q$response=="relative_abundance"
  sim <- st6_trajectory(87100L+q$replicate,n=24,species=85,times=24,
                         strength=1,scenario=if(abundance) "numerical" else "mixed")
  if(support_only) {
    p <- st5_input(sim$records,abundance=sim$abundance)
    s <- st6_eligible(p,sim,q$k,q$m,96L,120L)
    idx <- do.call(rbind,lapply(s,function(g) st5_observation_ids(p,g$sets,g$a)))
    return(cbind(q,effective_taxa=st6_effective(p,idx,abundance)))
  }
  z <- st6_data(sim,q$k,q$m,budget=96L,abundance=abundance,
                predictors=if(abundance) c("E1","noise1","noise2") else c("E1","E2","noise1"))
  v <- st6_validate(z,"temporal",directional=abundance)
  list(support=cbind(q,st6_order_info(z)),scores=cbind(q,v$scores),importance=cbind(q,v$importance))
})
if(support_only) {
  prior <- read6("order_support")
  prior$effective_taxa <- NULL
  write6(merge(prior,bind6(out),by=names(settings)),"order_support")
} else for(n in names(out[[1]])) write6(bind6(lapply(out,`[[`,n)),paste0("order_",n))
