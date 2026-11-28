source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
source(file.path(base,"phase5_model/scripts/archives.R"))
spatial_blocks <- function(site,x,y,n) {
  o <- order(x,y); block <- integer(length(o))
  block[o] <- cut(seq_along(o),n,labels=FALSE)
  setNames(block,site)
}
lake <- st5_lake_archive(file.path(base,"phase4_swedish_lakes"))
best <- read6("selected_architecture")$architecture
settings <- expand.grid(dataset=names(lake$inputs),response=c("incidence","relative_abundance"),
                        stringsAsFactors=FALSE)
out <- work6(seq_len(nrow(settings)),function(i) {
  u <- settings[i,]
  p <- lake$inputs[[u$dataset]]$p
  # Use adjacent calendar years when both dates are present in this assemblage.
  tt <- p$times
  starts <- tt[(tt+1)%in%tt]
  input <- list(records=p$records,abundance=p$a,env=p$env,site_blocks=lake$blocks,
                 windows=lapply(starts,function(t) list(t,t+1)))
  z <- st6_data(input,budget=128,draws=4,abundance=u$response=="relative_abundance",seed=451)
  case <- lapply(c("temporal","spatial"),function(method) {
    v <- st6_validate(z,method,directional=TRUE,blocks=3L)
    lapply(v,function(x) if(nrow(x)) cbind(u,design=method,x) else x)
  })
  stopifnot(z$error<1e-10)
  c(lapply(setNames(names(case[[1]]),names(case[[1]])),
      function(n) bind6(lapply(case,`[[`,n))),
    list(support=cbind(u,observed=nrow(p$x),st6_order_info(z),architecture=best)))
})
for(n in names(out[[1]])) write6(bind6(lapply(out,`[[`,n)),paste0("lake_",n))
