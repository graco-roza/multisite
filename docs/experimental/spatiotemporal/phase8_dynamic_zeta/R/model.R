# Euclidean projection in the diagonal v metric with nonnegative magnitudes.
st8_reconcile <- function(m,delta,v=rep(1,ncol(m))) {
  stopifnot(is.matrix(m),ncol(m)==4,nrow(m)==length(delta),length(v)==4,
            all(is.finite(v)&v>0),!any(m<0,na.rm=TRUE))
  out <- matrix(NA_real_,nrow(m),4,dimnames=dimnames(m))
  use <- which(rowSums(!is.finite(m))==0 & is.finite(delta))
  if(!length(use)) return(out)
  m <- m[use,,drop=FALSE]; d <- delta[use]
  v <- v/max(v)
  # With this bracket, one sign is inactive and the other can exceed |d|.
  a <- st8_sign
  width <- apply(sweep(m,2,v,"/"),1,max) + abs(d)/min(v) + 1
  ok <- is.finite(width)
  if(!any(ok)) return(out)
  m <- m[ok,,drop=FALSE]; d <- d[ok]; width <- width[ok]
  lo <- -width; hi <- width
  project <- function(nu) pmax(m-outer(nu,a*v),0)
  for(i in 1:70) {
    nu <- (lo+hi)/2
    above <- drop(project(nu)%*%a)>d
    lo[above] <- nu[above]; hi[!above] <- nu[!above]
  }
  ans <- project((lo+hi)/2)
  # If extreme extrapolation exhausts floating-point resolution, flag it.
  stable <- abs(drop(ans%*%a)-d)<1e-9
  out[use[ok][stable],] <- ans[stable,,drop=FALSE]
  out
}

st8_folds <- function(p,z,method,blocks,site_blocks,coords,reorganisation,family) {
  filter <- function(x) Filter(Negate(is.null),x)
  folds <- function(z) st5_folds(z,method,blocks,site_blocks)
  prepare <- function(z,f) {
    tr <- st8_subset(z,f$train); te <- st8_subset(z,f$test)
    basis <- st6_basis(p,sort(unique(c(tr$a,tr$b))))
    design <- function(u) st8_design(p,u,basis,coords,reorganisation,family=="cross")
    a <- design(tr); b <- design(te)
    target <- function(z) if(family=="cross") z$cross else z$phi
    valid <- function(z,d) which(!d$missing & complete.cases(target(z)) & is.finite(z$y))
    i <- valid(tr,a); j <- valid(te,b)
    if(length(i)<8 || length(j)<2) return(NULL)
    list(tr=tr,te=te,a=a,b=b,i=i,j=j,training=f$train[i],testing=f$test[j],family=family)
  }
  all <- folds(z)
  filter(lapply(names(all),function(label) {
    d <- prepare(z,all[[label]])
    if(is.null(d)) return(NULL)
    d$inner <- filter(lapply(folds(d$tr),function(f) prepare(d$tr,f)))
    d$label <- label
    d
  }))
}

st8_prep <- function(d,cols) {
  i <- d$i; j <- d$j
  w <- .st5_weight_response(d$tr,i); u <- .st5_weight_response(d$te,j)
  target <- if(d$family=="cross") "cross" else "phi"
  cols <- intersect(cols,colnames(d$a$x))
  a <- .st5_prepare(d$a$x[i,cols,drop=FALSE],w)
  b <- d$b$x[j,names(a$center),drop=FALSE]
  X <- cbind(1,sweep(sweep(b,2,a$center),2,a$scale,"/"))
  list(x=a$X,X=X,w=w,u=u,Y=d$tr[[target]][i,,drop=FALSE],Yt=d$te[[target]][j,,drop=FALSE],
       D0=d$te$baseline[j],y=d$tr$y[i],yt=d$te$y[j],rank=a$rank,columns=ncol(a$X))
}
st8_fractional <- function(a,l) {
  f <- .st5_fractional(a$x,a$y,a$w,l)
  if(is.null(f$constant)) plogis(drop(a$X%*%f$coef)) else rep(f$constant,nrow(a$X))
}
st8_simplex <- function(a,l) {
  y <- cbind(pmax(1-rowSums(a$Y),0),pmax(a$Y,0))
  f <- .st6_multinomial(a$x,y/rowSums(y),a$w,l)
  if(is.null(f$coef)) return(matrix(f$share,nrow(a$X),ncol(y),byrow=TRUE))
  mu <- matrix(0,nrow(a$X),ncol(y))
  e <- cbind(0,a$X%*%f$coef)
  e <- exp(e-do.call(pmax,as.data.frame(e)))
  mu[,f$on] <- e/rowSums(e)
  mu
}
st8_raw <- function(a,l) {
  m <- vapply(seq_len(ncol(a$Y)),function(j) {
    f <- .st7_pois(a$x,abs(a$Y[,j]),a$w,l[j])
    if(is.null(f)) rep(0,nrow(a$X)) else exp(drop(a$X%*%f))
  },numeric(nrow(a$X)))
  dimnames(m) <- list(NULL,colnames(a$Y))
  m
}
st8_tune <- function(d,cols,grid) {
  a <- lapply(d$inner,st8_prep,cols)
  d0 <- st8_prep(d,cols)
  n <- ncol(d0$Y)
  if(!length(a)) return(list(common=.01,separate=rep(.01,n),v=rep(1,n),endpoint=.01,inner=0))
  family <- d$family
  tiny <- vapply(a,function(x) colSums(x$Y^2*x$w),numeric(n))
  norm <- pmax(rowMeans(tiny),1e-12)
  m <- t(vapply(grid,function(l) {
    m <- lapply(a,function(x) {
      if(family=="simplex") {
        y <- cbind(pmax(1-rowSums(x$Yt),0),x$Yt)
        mu <- st8_simplex(x,l)
        return(sum(x$u*(-rowSums(y*log(pmax(mu,1e-12))))))
      }
      if(family=="cross") {
        mu <- x$X%*%.st5_ridge(x$x,x$Y,x$w,l)
        return(sum(colSums((x$Yt-mu)^2*x$u)/norm))
      }
      mu <- st8_raw(x,rep(l,n))
      c(colSums((abs(x$Yt)-mu)^2*x$u),sum(x$u*.st5_ce(x$yt,st8_fractional(x,l))))
    })
    colMeans(do.call(rbind,m))
  },numeric(if(family=="dynamic") n+1L else 1L)))
  if(family!="dynamic") return(list(common=grid[which.min(m)],inner=length(a)))
  select <- function(v) if(any(is.finite(v))) which.min(replace(v,!is.finite(v),Inf)) else length(grid)
  cc <- apply(m[,seq_len(n),drop=FALSE],2,select)
  v <- m[cbind(cc,seq_len(n))]
  list(common=grid[select(rowSums(sweep(m[,seq_len(n),drop=FALSE],2,norm,"/")))],
       separate=grid[cc],v=if(all(is.finite(v))) pmax(v,1e-12) else rep(1,n),
       endpoint=grid[select(m[,n+1L])],inner=length(a))
}
st8_predict <- function(a,tune,family) {
  if(family=="simplex") {
    p <- st8_simplex(a,tune$common)
    stopifnot(all(is.finite(p)), min(p)>=0,max(abs(rowSums(p)-1))<1e-10)
    return(list(simplex=p[,-1,drop=FALSE]))
  }
  if(family=="cross") return(list(cross=a$X%*%.st5_ridge(a$x,a$Y,a$w,tune$common)))
  common <- st8_raw(a,rep(tune$common,ncol(a$Y)))
  separate <- st8_raw(a,tune$separate)
  delta <- st8_fractional(a,tune$endpoint)-a$D0
  restore <- function(m) sweep(m,2,st8_sign,"*")
  list(shared=restore(common),independent=restore(separate),
       reconciled_equal=restore(st8_reconcile(separate,delta)),
       reconciled=restore(st8_reconcile(separate,delta,tune$v)))
}

st8_scoring <- function(a,models,family,truth=NULL) {
  bind8(lapply(names(models),function(n) {
    y <- models[[n]]
    endpoint <- a$D0+rowSums(y)
    err <- (a$Yt-y)^2
    violation <- pmax(-endpoint,endpoint-1,0)
    dynamic <- family=="dynamic"
    result <- c(colSums(err*a$u),total=sum(a$u*(a$yt-endpoint)^2))
    unusable <- sum(!is.finite(rowSums(y)))
    if(unusable) {
      # Keep affected coalitions on the same support by marking the score undefined.
      result[] <- NA_real_
    }
    if(dynamic && startsWith(n,"reconciled"))
      stopifnot(max(c(0,violation),na.rm=TRUE)<1e-9,
                !any(sweep(y,2,st8_sign,"*")<0,na.rm=TRUE))
    pred <- cbind(y,total=endpoint)
    correlation <- slope <- rep(NA_real_,ncol(pred))
    if(!is.null(truth)) for(j in seq_len(ncol(pred)-1L)) {
      ok <- is.finite(pred[,j])&is.finite(truth[,j])
      p <- pred[ok,j]; t <- truth[ok,j]
      if(length(p)>3 && sd(p)>1e-12 && sd(t)>1e-12) {
        correlation[j] <- cor(p,t)
        slope[j] <- cov(p,t)/var(p)
      }
    }
    data.frame(model=n,component=c(colnames(a$Y),"total"),loss=unname(result),
       n=nrow(y),overflow_or_unusable=unusable,violation=if(dynamic) sum(a$u*(violation>1e-9)) else NA_real_,
       maximum_violation=if(dynamic) max(violation) else NA_real_,
       correlation,slope)
  }))
}

st8_shapley <- function(score,feature) {
  m <- length(feature)
  all <- 0:(2^m-1)
  bind8(lapply(split(score,interaction(score$model,score$component,drop=TRUE)),function(x) {
    loss <- vapply(all,function(s) mean(x$loss[x$mask==s]),numeric(1))
    V <- if(!is.finite(loss[1])||loss[1]<=1e-14) rep(NA_real_,length(all)) else 1-loss/loss[1]
    psi <- vapply(seq_len(m),function(j) {
      bit <- as.integer(2^(j-1)); s <- all[bitwAnd(all,bit)==0L]
      size <- vapply(s,function(i) sum(as.logical(intToBits(i))),integer(1))
      sum((V[s+bit+1]-V[s+1])/(m*choose(m-1,size)))
    },numeric(1))
    stopifnot(!all(is.finite(psi)) || abs(sum(psi)-tail(V,1))<1e-10)
    data.frame(model=x$model[1],component=x$component[1],feature,importance=psi,
               skill=tail(V,1),rank=rank(-psi,na.last="keep"))
  }))
}

st8_validate <- function(p,z,family=if(z$type=="change") "dynamic" else "simplex",
     method="temporal",site_blocks=NULL,coords=NULL,reorganisation=FALSE,blocks=3L,
     grid=c(.0001,.01,1),groups=NULL,truth=NULL) {
  folds <- st8_folds(p,z,method,blocks,site_blocks,coords,reorganisation,family)
  if(!length(folds)) return(list(scores=data.frame(),importance=data.frame(),configuration=data.frame()))
  if(is.null(groups)) groups <- setNames(as.list(colnames(p$env)),colnames(p$env))
  if(length(groups)>8L || !length(groups)) stop("Use 1 to 8 predictor blocks.")
  mask <- as.integer(0:(2^length(groups)-1))
  scores <- configuration <- list()
  for(d in folds) {
    meta <- d$a$columns
    geom <- meta$name[meta$group=="geography"]
    base <- meta$name[meta$group=="nuisance"]
    if(length(geom)) configuration[[d$label]] <- data.frame(fold=d$label,method,
      valid_train=length(d$i),valid_test=length(d$j))
    ref <- st8_prep(d,c(base,geom,meta$name[meta$predictor!=""]))
    for(adjust in c(FALSE,if(length(geom)) TRUE)) {
      nuis <- c(base,if(adjust) geom)
      full <- c(nuis,meta$name[meta$predictor%in%unlist(groups)])
      tune <- st8_tune(d,full,grid)
      out <- bind8(lapply(mask,function(i) {
        vars <- unlist(groups[as.logical(intToBits(i)[seq_along(groups)])])
        a <- st8_prep(d,c(nuis,meta$name[meta$predictor%in%vars]))
        pred <- st8_predict(a,tune,family)
        t <- if(!is.null(truth)) truth[d$testing,,drop=FALSE]
        cbind(mask=i,st8_scoring(a,pred,family,t))
      }))
      scores[[paste(d$label,adjust)]] <- cbind(fold=d$label,method,adjust,rank=ref$rank,
          columns=ref$columns,extrapolation=mean(d$b$extrapolation[d$j]),
          initial_tuning_folds=tune$inner,out)
    }
  }
  z <- bind8(scores)
  imp <- bind8(lapply(split(z,z$adjust),function(x) cbind(adjust=x$adjust[1],
     st8_shapley(x,names(groups)))))
  list(scores=z[z$mask%in%c(0L,max(mask)),],importance=imp,configuration=bind8(configuration))
}
