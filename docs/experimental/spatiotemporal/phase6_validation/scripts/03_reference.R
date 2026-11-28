source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
# The initial states have seed families independent of the recovery experiments.
# Replicates share their initial state and environmental trajectory within context.
B <- 64L
cases <- expand.grid(scenario=c("expansion","contraction","redistribution","numerical","mixed"),
                     strength=c(1,4),context=1:6,stringsAsFactors=FALSE)
items <- work6(seq_len(nrow(cases)),function(i) {
  case <- cases[i,]
  n <- 24L; s <- 65L; times <- 12L; t <- c(2,6,10)[(case$context-1L)%%3L+1L]
  seed <- 176000L+case$context
  sim <- st6_trajectory(seed,n,s,times,strength=1,scenario=case$scenario)
  initial_rows <- (t-1L)*n+seq_len(n)
  X <- sim$abundance[initial_rows,,drop=FALSE]>0
  A <- sim$abundance[initial_rows,,drop=FALSE]
  # Lost taxa have zero realized abundance; new occurrences get fresh recruitment values.
  E <- sim$initial$env
  e0 <- E[,t,]; e1 <- E[,t+1,]
  records <- expand.grid(site=as.character(seq_len(n)),time=1:2,stringsAsFactors=FALSE)
  build <- function(A1) list(records=records,abundance=rbind(A,A1),env=rbind(e0,e1),xy=sim$xy)
  step <- function(b,strength) {
    set.seed(189000L+1000L*case$context+b)
    u <- st6_step(X,A,sim$initial$groups,e0,e1,strength,.05,case$scenario)
    u$X*u$A
  }
  paired <- lapply(seq_len(B),function(b) {
    z <- lapply(c(case$strength,0),function(v)
      st6_data(build(step(b,v)),budget=60,draws=4,abundance=case$scenario=="numerical",seed=834))
    stopifnot(identical(z[[1]]$rows$sites,z[[2]]$rows$sites),z[[1]]$error<1e-10,z[[2]]$error<1e-10)
    list(on=z[[1]]$phi,off=z[[2]]$phi,baseline=z[[1]]$baseline,
         change=z[[1]]$y-z[[1]]$baseline,
         incidence_richness=z[[1]]$structure[,1])
  })
  choose <- if(case$scenario=="mixed") colnames(paired[[1]]$on) else case$scenario
  metrics <- lapply(choose,function(p) {
    response <- vapply(paired,function(o) o$on[,p],numeric(60))
    disabled <- vapply(paired,function(o) o$off[,p],numeric(60))
    list(process=p,signed=response,gross=abs(response),env_signed=response-disabled,
         env_gross=abs(response)-abs(disabled))
  })
  # Store period variation over independent Monte Carlo continuations for auditability.
  draws <- bind6(lapply(metrics,function(x) {
    bind6(lapply(setdiff(names(x),"process"),function(estimand) data.frame(case,t,process=x$process,
      estimand,continuation=seq_len(B),mean=colMeans(x[[estimand]]))))
  }))
  template <- st6_data(build(A),budget=60,draws=2,abundance=case$scenario=="numerical",seed=834)
  list(case=case,metrics=metrics,draws=draws,template=template)
})
key <- vapply(items,function(x) paste(x$case$scenario,x$case$strength),character(1))
res <- bind6(lapply(split(items,key),function(tasks) {
  scenario <- tasks[[1]]$case$scenario; strength <- tasks[[1]]$case$strength
  bind6(lapply(seq_along(tasks[[1]]$metrics),function(i) {
    p <- tasks[[1]]$metrics[[i]]$process
    bind6(lapply(c(16L,32L,B),function(b) bind6(lapply(c("signed","gross","env_signed","env_gross"),function(e) {
      V <- do.call(rbind,lapply(tasks,function(x) x$metrics[[i]][[e]][,seq_len(b),drop=FALSE]))
      theta <- rowMeans(V)
      residual <- V-theta
      noise <- mean(apply(V,1,var))
      # The trace correction accounts for correlations between overlapping rectangles
      # in the same simulated state draw. Contexts use independent random streams.
      raw <- var(theta)
      correction <- mean(apply(residual,2,var))/(b-1)
      signal <- max(raw-correction,0)
      data.frame(scenario,strength,process=p,estimand=e,continuations=b,contexts=length(tasks),
         rectangles=nrow(V),expected=mean(theta),signal_var=signal,raw_signal_var=raw,
         signal_mc_correction=correction,noise_var=noise,
         signal_fraction=if(signal+noise>0) signal/(signal+noise) else NA_real_,
         expected_rms=sqrt(max(mean(theta^2)-noise/b,0)))
    }))))
  }))
}))
write6(res,"reference_signal")
write6(bind6(lapply(items,`[[`,"draws")),"reference_draws")

# Quantify environmental increment on conditional means, using whole held-out
# initial-state contexts and the same native environmental construction.
oracle <- bind6(lapply(split(items,key),function(tasks) {
  model <- lapply(tasks,`[[`,"template")
  records <- bind6(lapply(seq_along(model),function(j) {
    r <- model[[j]]$observations$records
    r$site <- paste(j,r$site,sep=":")
    r
  }))
  X <- do.call(rbind,lapply(model,function(x) x$observations$x))
  E <- do.call(rbind,lapply(model,function(x) x$observations$env))
  panel <- st5_input(records,incidence=X,env=E)
  lengths <- vapply(model,function(x) nrow(x$observations$x),integer(1))
  rows <- do.call(rbind,lapply(seq_along(model),function(j) {
    r <- model[[j]]$rows
    shift <- sum(head(lengths,j-1L))
    r$a <- I(lapply(r$a,`+`,shift)); r$b <- I(lapply(r$b,`+`,shift))
    r
  }))
  z <- list(rows=rows,baseline=unlist(lapply(model,`[[`,"baseline")),
            type="change",context=rep(seq_along(model),each=60))
  scenario <- tasks[[1]]$case$scenario
  predictors <- if(scenario=="mixed") c("E1","E2","noise1") else
    c(if(scenario%in%c("contraction","redistribution")) "E2" else "E1","noise1","noise2")
  targets <- lapply(seq_along(tasks[[1]]$metrics),function(i) {
    p <- tasks[[1]]$metrics[[i]]$process
    cbind(setNames(data.frame(unlist(lapply(tasks,function(x) rowMeans(x$metrics[[i]]$signed)))),paste0(p,":signed")),
          setNames(data.frame(unlist(lapply(tasks,function(x) rowMeans(x$metrics[[i]]$gross)))),paste0(p,":gross")))
  })
  y <- as.matrix(do.call(cbind,targets))
  bind6(lapply(seq_along(model),function(ctx) {
    train <- which(z$context!=ctx); test <- which(z$context==ctx)
    # st5_subset() does not index the bookkeeping context labels; indices above are retained.
    tr <- st5_subset(z,train); te <- st5_subset(z,test)
    basis <- st5_basis(panel,tr,predictors)
    design <- st5_design(panel,tr,basis); pred <- st5_design(panel,te,basis)
    loss <- function(cols) {
      w <- rep(1/length(train),length(train))
      st <- .st5_prepare(design$x[,cols,drop=FALSE],w)
      x <- pred$x[,names(st$center),drop=FALSE]
      U <- cbind(1,sweep(sweep(x,2,st$center),2,st$scale,"/"))
      colMeans((y[test,]-U%*%.st5_ridge(st$X,y[train,],w,.01))^2)
    }
    data.frame(scenario,strength=tasks[[1]]$case$strength,held_context=ctx,
      response=colnames(y),full_loss=loss(colnames(design$x)),
      nuisance_loss=loss(design$columns$name[design$columns$predictor==""]))
  }))
}))
write6(oracle,"reference_environment_increment")
