source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
g <- expand.grid(replicate=1:8,case=c("gain_loss","numerical"),stringsAsFactors=FALSE)
res <- work8(seq_len(nrow(g)),function(i) {
  u <- g[i,]; sim <- st8_simulate(833000L+u$replicate,scenario=u$case,effect=1.5,times=21L)
  p <- st5_input(sim$records,abundance=sim$A,env=sim$env)
  metric <- if(u$case=="numerical") "abundance" else "incidence"
  # Draw full independent histories conditioned on the initial state and
  # complete environment path, preserving shared histories within combinations.
  histories <- lapply(seq_len(24L),function(b) {
    set.seed(945000L+100L*u$replicate+b)
    A <- sim$A; X <- sim$X; n <- sim$n
    for(t in seq.int(2L,length(sim$times))) {
      cur <- (t-1L)*n+seq_len(n); prev <- cur-n
      z <- st8_step(X[prev,,drop=FALSE],A[prev,,drop=FALSE],sim$env[prev,,drop=FALSE],
                    sim$env[cur,,drop=FALSE],sim)
      X[cur,] <- z$X; A[cur,] <- z$A
    }
    st5_input(sim$records,abundance=A)
  })
  oracle <- function(idx,names) {
    vals <- lapply(histories,function(p) st6_dissimilarity(p,idx)[,names,drop=FALSE])
    Reduce(`+`,vals)/length(vals)
  }
  out <- list()
  for(q in c(2L,3L,4L,6L)) {
    v <- st8_joint(p,q,metric,budget=128L,truth=function(idx) drop(oracle(idx,metric)),seed=311L)
    y <- st8_data(p,q,"spatial",if(metric=="abundance") "relative" else "incidence",24L)
    true <- oracle(y$a,colnames(y$phi))
    w <- st8_validate(p,y,truth=true)
    s <- cbind(u,q,metric,task="joint",v$scores)
    s$component <- s$class
    out[[length(out)+1L]] <- s
    out[[length(out)+1L]] <- cbind(u,q,metric,task="static",w$scores)
  }
  bind8(out)
})
z <- bind8(res)
write8(z,"joint_static_reference_folds",TRUE)
z <- z[z$mask>0 & (is.finite(z$correlation)|is.finite(z$slope)),]
write8(aggregate(cbind(correlation,slope)~case+q+metric+task+component,z,mean,na.rm=TRUE),
       "joint_static_reference")
