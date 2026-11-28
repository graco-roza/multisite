st6_grid <- 10^seq(-6,2)

st6_design_pair <- function(z,f,structure=FALSE) {
  tr <- st6_subset(z,f$train); te <- st6_subset(z,f$test)
  p <- z$observations
  ref <- st5_basis(p,tr,z$predictors)
  a <- st5_design(p,tr,ref); b <- st5_design(p,te,ref)
  if(structure) {
    a$x <- cbind(a$x,tr$structure)
    b$x <- cbind(b$x,te$structure)
    a$columns <- rbind(a$columns,data.frame(name=colnames(tr$structure),predictor="",group="nuisance"))
  }
  i <- .st5_valid(tr,a,"coherent"); j <- .st5_valid(te,b,"coherent")
  if(length(i)<8L || length(j)<2L) return(NULL)
  list(train=tr,test=te,a=a$x,b=b$x,i=i,j=j,columns=a$columns)
}

st6_folds <- function(z,method,structure=FALSE,blocks=3L) {
  make <- function(x) st5_folds(x,method,blocks=blocks,site_blocks=x$site_blocks)
  outer <- make(z)
  filter <- function(x) Filter(Negate(is.null),x)
  filter(lapply(names(outer),function(label) {
    f <- outer[[label]]
    d <- st6_design_pair(z,f,structure)
    if(is.null(d)) return(NULL)
    d$label <- label
    d$inner <- filter(lapply(make(d$train),function(f) st6_design_pair(d$train,f,structure)))
    d
  }))
}

st6_prepared <- function(data,keep) {
  a <- data$i; b <- data$j
  w <- .st5_weight_response(data$train,a)
  wt <- .st5_weight_response(data$test,b)
  take <- intersect(keep,colnames(data$a))
  prep <- .st5_prepare(data$a[a,take,drop=FALSE],w)
  x <- data$b[b,names(prep$center),drop=FALSE]
  U <- cbind(1,sweep(sweep(x,2,prep$center),2,prep$scale,"/"))
  list(X=prep$X,U=U,w=w,wt=wt,y=data$train$y[a],yt=data$test$y[b],
       initial=data$train$baseline[a],initial_test=data$test$baseline[b],
       P=data$train$phi[a,,drop=FALSE], Q=data$test$phi[b,,drop=FALSE])
}

st6_ep <- function(d,lambda) {
  f <- .st5_fractional(d$X,d$y,d$w,lambda)
  if(!is.null(f$constant)) rep(f$constant,nrow(d$U)) else plogis(drop(d$U%*%f$coef))
}

st6_dir_y <- function(p) cbind(1-abs(p),pmax(-p,0),pmax(p,0))
st6_dir <- function(d,j,lambda) {
  f <- .st5_multinomial(d$X,st6_dir_y(d$P[,j]),d$w,lambda)
  if(all(f$active)) return(.st5_softmax(cbind(0,d$U%*%f$coef)))
  p <- matrix(0,nrow(d$U),3L)
  if(sum(f$active)==1L) p[,f$active] <- 1 else {
    prob <- plogis(drop(d$U%*%f$fit$coef))
    p[,f$active] <- cbind(1-prob,prob)
  }
  p
}

st6_tune <- function(inner,keep,directional=FALSE,grid=st6_grid,processes) {
  d <- length(processes)
  if(!length(inner)) return(list(total=.01,contrast=.01,separate=rep(.01,d),direction=rep(.01,d),
                                 a=rep(1/d,d),inner=0L))
  prep <- lapply(inner,st6_prepared,keep=keep)
  losses <- lapply(grid,function(l) {
    avg <- lapply(prep,function(u) {
      truth <- u$Q
      target <- u$P-rowMeans(u$P)
      est <- u$U%*%.st5_ridge(u$X,cbind(u$P,target),u$w,l)
      err <- colSums((truth-est[,seq_len(d),drop=FALSE])^2*u$wt)
      contrasted <- truth-rowMeans(truth)
      ret <- c(sum(u$wt*.st5_ce(u$yt,st6_ep(u,l))),
         sum(u$wt*rowSums((contrasted-est[,d+seq_len(d),drop=FALSE])^2)),err)
      if(directional) ret <- c(ret,vapply(seq_len(d),function(j)
        -sum(u$wt*rowSums(st6_dir_y(truth[,j])*log(pmax(st6_dir(u,j,l),1e-12)))),numeric(1)))
      ret
    })
    colMeans(do.call(rbind,avg))
  })
  loss <- do.call(rbind,losses)
  # Ties favor stronger regularization (notably for a structural zero process).
  idx <- apply(loss,2,function(x) tail(which(x<=min(x)+1e-13),1))
  v <- loss[cbind(idx[2+seq_len(d)],2+seq_len(d))]
  a <- pmax(v,1e-12)
  list(total=grid[idx[1]],contrast=grid[idx[2]],separate=grid[idx[2+seq_len(d)]],
       direction=if(directional) grid[idx[2+d+seq_len(d)]] else rep(.01,d),a=a/sum(a),
       inner=length(prep))
}

st6_predictions <- function(d,tuning,directional=FALSE) {
  n <- ncol(d$P)
  endpoint <- st6_ep(d,tuning$total)
  delta <- endpoint-d$initial_test
  m0 <- d$U%*%.st5_ridge(d$X,d$P-rowMeans(d$P),d$w,tuning$contrast)+delta/n
  m1 <- matrix(NA_real_,nrow(d$U),n)
  for(l in unique(tuning$separate)) {
    i <- which(tuning$separate==l)
    m1[,i] <- d$U%*%.st5_ridge(d$X,d$P[,i,drop=FALSE],d$w,l)
  }
  residual <- delta-rowSums(m1)
  reconcile <- function(a) m1+outer(residual,a)
  ret <- list(M0=list(phi=m0,endpoint=endpoint),
      M1=list(phi=m1,endpoint=d$initial_test+rowSums(m1)),
      M2_equal=list(phi=reconcile(rep(1/n,n)),endpoint=endpoint),
      M2_reliability=list(phi=reconcile(tuning$a),endpoint=endpoint))
  if(directional) {
    draws <- lapply(seq_len(n),function(j) st6_dir(d,j,tuning$direction[j]))
    H <- do.call(cbind,lapply(draws,function(x) x[,2]))
    D <- do.call(cbind,lapply(draws,function(x) x[,3]))
    ret$directional <- list(phi=D-H,H=H,D=D)
  }
  ret
}

st6_losses <- function(d,pred) {
  result <- lapply(names(pred),function(arch) {
    p <- pred[[arch]]
    out <- list()
    if(!is.null(p$endpoint)) {
      err <- abs(rowSums(p$phi)-(p$endpoint-d$initial_test))
      if(max(err)>1e-10) stop("Predicted additivity failed.")
      out[[1]] <- data.frame(estimand=c("net","endpoint_ce","joint"),
        process="total",loss=c(sum(d$wt*(p$endpoint-d$yt)^2),
          sum(d$wt*.st5_ce(d$yt,p$endpoint)),
          sum(d$wt*rowSums((d$Q-p$phi)^2))))
    }
    errors <- function(est,t,predicted) data.frame(estimand=est,process=colnames(d$Q),
                                                loss=colSums((t-predicted)^2*d$wt))
    out[[2]] <- errors("signed",d$Q,p$phi)
    if(!is.null(p$H)) {
      out[[3]] <- errors("homogenising",pmax(-d$Q,0),p$H)
      out[[4]] <- errors("differentiating",pmax(d$Q,0),p$D)
      out[[5]] <- errors("gross",abs(d$Q),p$H+p$D)
    }
    cbind(architecture=arch,bind6(out),
       incompatible_endpoint=if(is.null(p$endpoint)) NA_real_ else sum(d$wt*(p$endpoint<0 | p$endpoint>1)),
       incompatible_process=sum(d$wt*(rowSums(abs(p$phi)>1+1e-10)>0)),
       mean_abs_reconciliation=if(startsWith(arch,"M2"))
         sum(d$wt*rowMeans(abs(p$phi-pred$M1$phi))) else NA_real_)
  })
  bind6(result)
}

st6_validate <- function(z,method="temporal",directional=FALSE,baseline=TRUE,
                         structure=FALSE,retune=FALSE,importance=TRUE,grid=st6_grid,
                         sensitivity=FALSE,blocks=3L) {
  folds <- st6_folds(z,method,structure,blocks)
  if(!length(folds)) return(list(scores=data.frame(),importance=data.frame(),penalties=data.frame()))
  p <- z$predictors; n <- length(p)
  masks <- 0:(2^n-1L)
  train_one <- function(d) {
    nuisance <- d$columns$name[d$columns$predictor==""]
    no_base <- c("baseline","initial_richness","initial_shared")
    if(!baseline) nuisance <- setdiff(nuisance,no_base)
    cols <- function(i) c(nuisance,d$columns$name[d$columns$predictor%in%p[as.logical(intToBits(i)[seq_len(n)])]])
    start <- proc.time()[3]
    full <- st6_tune(d$inner,cols(max(masks)),directional,grid,colnames(z$phi))
    out <- lapply(if(importance) masks else c(0L,max(masks)),function(i) {
      c <- cols(i)
      tuning <- if(retune && i!=max(masks)) st6_tune(d$inner,c,directional,grid,colnames(z$phi)) else full
      u <- st6_prepared(d,c)
      pred <- st6_predictions(u,tuning,directional)
      cbind(coalition=i,st6_losses(u,pred))
    })
    timing <- unname(proc.time()[3]-start)
    if(sensitivity && baseline) {
      for(i in c(0L,max(masks))) {
        c <- setdiff(cols(i),no_base)
        tune <- st6_tune(d$inner,c,FALSE,grid,colnames(z$phi))
        u <- st6_prepared(d,c)
        out[[length(out)+1L]] <- cbind(coalition=if(i==0) -1L else -2L,st6_losses(u,st6_predictions(u,tune)))
      }
      u <- st6_prepared(d,character())
      nc <- st6_losses(u,list(no_change=list(phi=u$Q*0,endpoint=u$initial_test)))
      out[[length(out)+1L]] <- cbind(coalition=-3L,nc)
    }
    list(fold=d$label,loss=bind6(out), timing=timing,train=length(d$i),test=length(d$j),
         penalties=data.frame(fold=d$label,method,process=colnames(z$phi),full$total,
           full$contrast,separate=full$separate,direction=if(directional) full$direction else NA_real_,
           adjustment_weight=full$a,inner_folds=full$inner))
  }
  raw <- lapply(folds,train_one)
  losses <- bind6(lapply(raw,function(x) cbind(fold=x$fold,x$loss)))
  imp <- if(importance) st6_importance(losses,p) else data.frame()
  scores <- bind6(lapply(raw,function(x) cbind(fold=x$fold,method,train=x$train,test=x$test,elapsed=x$timing,
                                               x$loss[x$loss$coalition%in%c(0,max(masks),-1,-2,-3),])))
  list(scores=scores,importance=imp,penalties=bind6(lapply(raw,`[[`,"penalties")))
}

st6_importance <- function(scores,predictors) {
  n <- length(predictors)
  masks <- 0:(2^n-1L)
  src <- as.data.frame(scores[scores$coalition>=0,])
  cases <- split(src,interaction(src$architecture,src$estimand,src$process,drop=TRUE))
  bind6(lapply(cases,function(z) {
    losses <- vapply(masks,function(i) mean(z$loss[z$coalition==i]),numeric(1))
    value <- if(losses[1]<=1e-14) rep(NA_real_,length(masks)) else 1-losses/losses[1]
    phi <- vapply(seq_len(n),function(j) {
      bit <- as.integer(2^(j-1))
      before <- masks[bitwAnd(masks,bit)==0L]
      size <- vapply(before,function(i) sum(as.logical(intToBits(i))),numeric(1))
      sum((value[before+bit+1L]-value[before+1L])/(n*choose(n-1L,size)))
    },numeric(1))
    if(all(is.finite(phi)) && abs(sum(phi)-tail(value,1))>1e-10) stop("Predictor Shapley additivity failed.")
    data.frame(architecture=z$architecture[1],estimand=z$estimand[1],process=z$process[1],
       predictor=predictors,importance=phi,improvement=tail(value,1),rank=rank(-phi,na.last="keep"))
  }))
}
