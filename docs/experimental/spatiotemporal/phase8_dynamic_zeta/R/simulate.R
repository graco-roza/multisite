st8_simulate <- function(seed,scenario="gain_loss",effect=1,occupancy=.5,rho=0,n=24L,S=55L,
                         times=15L,missing=FALSE,irregular=FALSE) {
  if(scenario=="hard") {
    x <- st5_simulate(seed,n=n,species=S,times=times,scenario="multiple",effect=effect)
    names(x)[names(x)=="abundance"] <- "A"
    x$X <- x$A>0
    return(x)
  }
  set.seed(seed)
  xy <- matrix(runif(2*n),n,2)
  time <- cumsum(c(1,if(irregular) sample(c(.5,1,2.3),times-1,TRUE) else rep(1,times-1)))
  gv <- function() {
    ar <- as.numeric(stats::filter(rnorm(times,0,.45),.7,method="recursive"))
    matrix(scale(as.vector(outer(rnorm(n,0,.5),ar,"+")+matrix(rnorm(n*times,0,.35),n))),n,times)
  }
  E <- array(c(gv(),gv(),gv()),c(n,times,3),dimnames=list(NULL,NULL,c("E1","E2","proxy")))
  E[,,3] <- rho*E[,,1]+sqrt(1-rho^2)*E[,,3]
  # Use the successful Phase VII risk equations and burn-in. Shift both
  # intercept directions symmetrically to move stationary baseline occupancy.
  shift <- (qlogis(occupancy)+.5)/2
  base <- list(g=rnorm(S,-2.8+shift,.7),l=rnorm(S,-2.3-shift,.7))
  X <- array(FALSE,c(n,times,S)); A <- array(0,c(n,times,S))
  x <- matrix(runif(n*S)<rep(plogis(base$g-base$l),each=n),n)
  for(i in 1:8) if(scenario!="numerical") x <- st7_step(x,st7_rates(E[,1,],E[,1,],effect,base))
  a <- x*matrix(rlnorm(n*S,0,.45),n)
  X[,1,] <- x; A[,1,] <- a
  sim <- list(base=base,scenario=scenario,effect=effect,groups=rep(c(1,-1,0),length.out=S))
  for(t in 2:times) {
    y <- st8_step(x,a,E[,t-1,],E[,t,],sim)
    x <- y$X; a <- y$A
    X[,t,] <- x; A[,t,] <- a
  }
  r <- expand.grid(site=as.character(seq_len(n)),time=time,stringsAsFactors=FALSE)
  r$available <- if(missing) runif(n*times)>.15 else TRUE
  c(sim,list(records=r,X=matrix(X,n*times,S),A=matrix(A,n*times,S),
      env=matrix(E,n*times,3,dimnames=list(NULL,dimnames(E)[[3]])),xy=xy,n=n,times=time))
}
st8_step <- function(x,a,E0,E1,sim,effect=sim$effect,disable=NULL) {
  # Separate switches for the two ecological generators. The proxy is inert.
  rates <- st7_rates(E0,E1,effect,sim$base)
  u <- matrix(runif(length(x)),nrow(x)); err <- matrix(rnorm(length(x),0,.15),nrow(x))
  new <- matrix(rlnorm(length(x),0,.45),nrow(x))
  if(identical(disable,"E1")) rates$gain <- st7_rates(E0,E1,0,sim$base)$gain
  if(identical(disable,"E2")) rates$loss <- st7_rates(E0,E1,0,sim$base)$loss
  y <- if(sim$scenario=="numerical") x else ifelse(x,u>=rates$loss,u<rates$gain)
  b <- a
  b[!x & y] <- new[!x & y]
  amp <- if(identical(disable,"E1")) 0 else effect
  dx <- E1[,1]-E0[,1]
  if(sim$scenario%in%c("numerical","opposing"))
    b <- b*exp(pmin(pmax(amp*.6*outer(dx,sim$groups)+err,-6),6))
  list(X=y,A=b*y)
}

# Repeated fresh continuations of every selected initial state. Shared random
# variates within a transition are preserved across all combinations.
st8_truth <- function(sim,p,z,draws=16L,seed=837001L,intervention=FALSE) {
  if(is.null(sim$base)||z$type=="spatial") return(NULL)
  key <- paste(sim$records$site,sim$records$time)
  ix <- match(paste(p$records$site,p$records$time),key)
  aa <- matrix(ix[z$a],ncol=ncol(z$a)); bb <- matrix(ix[z$b],ncol=ncol(z$b))
  x <- if(z$metric=="incidence") sim$X else sim$A
  groups <- split(seq_len(nrow(aa)),interaction(z$rows$initial,z$rows$final,drop=TRUE))
  total <- array(0,c(dim(z$phi),if(intervention) 3L else 1L))
  for(b in seq_len(draws)) {
    set.seed(seed+b)
    saved <- .Random.seed
    disabled <- if(intervention) list(NULL,"E1","E2") else list(NULL)
    for(j in seq_along(disabled)) {
      assign(".Random.seed",saved,envir=.GlobalEnv)
      for(ii in groups) {
        before <- aa[ii,,drop=FALSE]; after <- bb[ii,,drop=FALSE]
        initial <- which(sim$records$time==sim$records$time[before[1,1]])
        final <- which(sim$records$time==sim$records$time[after[1,1]])
        t0 <- sim$records$time[initial[1]]
        t1 <- sim$records$time[final[1]]
        v <- list(X=sim$X[initial,,drop=FALSE],A=sim$A[initial,,drop=FALSE])
        preceding <- initial
        for(t in sim$times[sim$times>t0 & sim$times<=t1]) {
          next_date <- which(sim$records$time==t)
          v <- st8_step(v$X,v$A,sim$env[preceding,,drop=FALSE],
                        sim$env[next_date,,drop=FALSE],sim,disable=disabled[[j]])
          preceding <- next_date
        }
        A <- x[initial,,drop=FALSE]
        B <- if(z$metric=="incidence") v$X else v$A
        i0 <- matrix(match(before,initial),nrow(before))
        i1 <- matrix(match(after,final),nrow(after))
        zz <- if(z$type=="local") st8_local(A[i0[,1],,drop=FALSE],B[i1[,1],,drop=FALSE],z$metric) else
          st8_account(rbind(A,B),i0,i1+length(initial),z$metric, !is.null(z$cross))
        val <- if(z$type=="local") zz else if(!is.null(z$cross)) zz$cross else zz$four
        total[ii,,j] <- total[ii,,j]+val
      }
    }
  }
  dimnames(total) <- list(NULL,colnames(if(is.null(z$cross)) z$phi else z$cross),
                          if(intervention) c("on","E1_off","E2_off") else "on")
  total/draws
}
