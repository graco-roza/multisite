# Phase V trajectory mechanics with calibrated event intercepts on the current risk set.
st6_calibrate <- function(eta,risk,target) {
  if(!sum(risk)) return(rep(0,length(eta)))
  a <- uniroot(function(a) sum(risk*plogis(a+eta))/sum(risk)-target,
               c(qlogis(target)-max(eta)-1,qlogis(target)-min(eta)+1),tol=1e-11)$root
  plogis(a+eta)
}

st6_initial <- function(seed,n=36L,species=120L,times=18L,occupancy=.5) {
  set.seed(seed)
  xy <- matrix(runif(n*2),n,2)
  groups <- rep(1:5,length.out=species)
  env <- array(0,c(n,times,4L),dimnames=list(NULL,NULL,c("E1","E2","noise1","noise2")))
  for(v in 1:4) {
    ar <- as.numeric(filter(rnorm(times,0,.45),.7,method="recursive"))
    spatial <- if(v<=2) xy[,v] else rnorm(n)
    env[,,v] <- matrix(scale(as.vector(outer(spatial,ar,"+")+matrix(rnorm(n*times,0,.35),n))),n)
  }
  p <- plogis(qlogis(occupancy)+rnorm(species,0,.45))
  X <- matrix(runif(n*species)<rep(p,each=n),n)
  A <- matrix(rlnorm(n*species,1,.6),n)
  # Preserve positive communities in low-occupancy screens without changing focal mechanisms.
  X[,which(groups==5L)[1:2]] <- TRUE
  list(xy=xy,groups=groups,env=env,X=X,A=A)
}

st6_step <- function(X,A,g,e0,e1,strength=.5,target=.05,scenario="mixed") {
  n <- nrow(X); s <- ncol(X)
  dx <- e1-e0
  u <- matrix(runif(n*s),n)
  u2 <- matrix(runif(n*s),n)
  innovation <- matrix(rnorm(n*s,0,.18),n)
  recruits <- matrix(rlnorm(n*s,1,.6),n)
  active <- switch(scenario,expansion=1L,contraction=2L,redistribution=3L,numerical=4L,mixed=1:4,null=1:4)
  if(scenario=="null") strength <- 0
  next_x <- X
  expected <- eligible <- observed <- setNames(rep(NA_real_,2),c("expansion","contraction"))
  for(event in intersect(1:2,active)) {
    i <- which(g==event)
    x <- X[,i,drop=FALSE]
    risk <- if(event==1) !x else x
    eta <- if(event==1) (.9*e0[,1]+1.1*dx[,1]) else (.85*e0[,2]+dx[,2])
    pr <- st6_calibrate(strength*eta,rowSums(risk),target)
    eligible[event] <- sum(risk)
    expected[event] <- if(sum(risk)) sum(rowSums(risk)*pr)/sum(risk) else NA_real_
    changed <- risk & u[,i]<pr
    observed[event] <- sum(changed)
    next_x[,i] <- xor(x,changed)
  }
  if(3%in%active) for(j in which(g==3L)) {
    from <- which(X[,j]); to <- which(!X[,j])
    possible <- min(length(from),length(to))
    if(!possible) next
    # Balanced exchanges with environmental modulation of rate and destination.
    r <- sum(u[seq_len(possible),j]<plogis(qlogis(target*3)+strength*(.65*mean(e0[,2])+.45*sd(dx[,2]))))
    if(r) {
      next_x[from[order(u2[from,j])[seq_len(r)]],j] <- FALSE
      next_x[to[order(u2[to,j]-.12*strength*dx[to,2])[seq_len(r)]],j] <- TRUE
    }
  }
  A[!X & next_x] <- recruits[!X & next_x]
  if(4%in%active) {
    i <- which(g==4L)
    A[,i] <- A[,i]*exp(pmin(pmax(.45*strength*dx[,1]+innovation[,i],-4),4))
  }
  list(X=next_x,A=A,eligible=eligible,expected=expected,observed=observed)
}

st6_trajectory <- function(seed,n=36L,species=120L,times=18L,strength=1,target=.05,
                           occupancy=.5,scenario="mixed") {
  initial <- st6_initial(seed,n,species,times,occupancy)
  X <- initial$X; A <- initial$A; g <- initial$groups; env <- initial$env
  histories <- array(0,c(n,times,species))
  histories[,1,] <- X*A
  risk <- vector("list",times-1L)
  for(t in seq_len(times-1L)) {
    u <- st6_step(X,A,g,env[,t,],env[,t+1,],strength,target,scenario)
    X <- u$X; A <- u$A
    histories[,t+1,] <- X*A
    risk[[t]] <- data.frame(t,process=names(u$eligible),eligible=unname(u$eligible),
                            expected=unname(u$expected),observed=unname(u$observed))
  }
  list(records=expand.grid(site=as.character(seq_len(n)),time=seq_len(times),stringsAsFactors=FALSE),
       abundance=matrix(histories,n*times,species),env=matrix(env,n*times,4,dimnames=list(NULL,dimnames(env)[[3]])),
       xy=initial$xy,n=n,times=times,risk=do.call(rbind,risk),initial=initial)
}

# Each pair of weather values uses a separate state. Odd/even pairs are separated
# by discarded contrasts so reversibility and endpoint support are explicit.
st6_cancellation <- function(seed,n=30L,species=84L,pairs=18L,
                              scenario=c("balanced","homogenising","differentiating","null")) {
  scenario <- match.arg(scenario)
  set.seed(seed)
  xy <- matrix(runif(n*2),n)
  env <- matrix(0,n*2L*pairs,3L,dimnames=list(NULL,c("weather","noise1","noise2")))
  a <- matrix(0,n*2L*pairs,species)
  truth <- vector("list",pairs)
  for(j in seq_len(pairs)) {
    weather <- runif(1,-2,2)
    jitter <- rnorm(1,0,.35)
    intensity <- plogis(-.3+jitter+if(scenario=="null") 0 else 1.9*weather)
    raw <- matrix(rlnorm(n*species,-.5,.9),n)
    A <- raw/rowSums(raw)
    common <- colMeans(A)
    B <- (1-intensity)*A + matrix(intensity*common,n,species,byrow=TRUE)
    # The relative Bray--Curtis distances contract by 1-intensity for every pair.
    flip <- if(scenario%in%c("balanced","null")) runif(1)<.5 else scenario=="differentiating"
    signed <- (if(flip) 1 else -1)*intensity*mean(dist(A,method="manhattan"))/2
    if(flip) {tmp <- A; A <- B; B <- tmp}
    idx <- (2*j-2)*n+seq_len(2*n)
    a[idx,] <- rbind(A,B)
    env[idx,] <- cbind(weather+rep(xy[,1]*.15,2),rnorm(2*n),rnorm(2*n))
    truth[[j]] <- data.frame(pair=j,weather,intensity,flipped=flip,signed=signed,gross=abs(signed))
  }
  windows <- lapply(seq_len(pairs),function(j) list(2*j-1,2*j))
  list(records=expand.grid(site=as.character(seq_len(n)),time=seq_len(2*pairs),stringsAsFactors=FALSE),
       abundance=a,env=env,xy=xy,n=n,times=2*pairs,windows=windows,truth=do.call(rbind,truth))
}
