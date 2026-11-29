source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
g <- expand.grid(seed=831800L+seq_len(4),q=c(2L,4L,6L))
R <- work8(seq_len(nrow(g)),function(j) {
  u <- g[j,]
  sim <- st8_simulate(u$seed)
  p <- st5_input(sim$records,incidence=sim$X,env=sim$env)
  target <- c(128L,512L,2048L)
  per <- ceiling(target/(length(sim$times)-1L))
  high <- st8_data(p,u$q,"change",budget=max(per),seed=19L)
  used <- ave(seq_len(nrow(high$a)),high$rows$period,FUN=seq_along)
  bind8(lapply(seq_along(target),function(i) {
    z <- st8_data(p,u$q,"change",budget=per[i],seed=19L)
    keep <- which(used<=per[i])
    stopifnot(identical(z$a,high$a[keep,,drop=FALSE]),identical(z$b,high$b[keep,,drop=FALSE]))
    tr <- st8_validate(p,z)
    cbind(u,target=target[i],sampled=nrow(z$a),eligible=z$eligible,tr$importance)
  }))
})
write8(bind8(R),"budget_sensitivity")
