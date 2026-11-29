# Copy of the Phase VIII joint driver with one addition: a grouping `scheme` relabelling the unchanged design columns (see scheme.R).
st9_joint <- function(p,q,metric,method="temporal",site_blocks=NULL,coords=NULL,scheme="predictor",
    geo="haversine",budget=512L,weightings="balanced",seed=8L,curvature=TRUE,lag_by_type=TRUE,truth=NULL) {
  folds <- st6_folds(p,method,blocks=3L,site_blocks=site_blocks)
  opt <- st6_options(coords=coords,geo=geo,curvature=curvature,lag_by_type=lag_by_type)
  groups <- st9_groups(scheme)
  masks <- as.integer(0:(2^length(groups)-1L))
  make <- function(f,s,budget) {
    z <- st6_fold_data(p,f,q,metric,colnames(p$env),budget,budget,s,opt)
    if(is.null(z)||is.null(z$te)) return(NULL)
    names <- data.frame(name=c("mean_latitude","mean_longitude"),predictor="",group="geography")
    decorate <- function(d,idx) {
      if(is.null(coords)) return(d)
      x <- coords[p$records$site,,drop=FALSE]
      pos <- vapply(1:2,function(j) rowMeans(matrix(x[idx,j],nrow(idx))),numeric(nrow(idx)))
      colnames(pos) <- names$name
      d$x <- cbind(d$x,pos)
      d$columns$group[d$columns$name=="space"] <- "geography"
      d$columns <- rbind(d$columns,names)
      d
    }
    z$a <- decorate(z$a,z$tr$idx)
    z$te$b <- decorate(z$te$b,z$te$z$idx)
    z$a$columns <- st9_relabel(z$a$columns,scheme); z$te$b$columns <- st9_relabel(z$te$b$columns,scheme)
    z
  }
  L <- lapply(seq_along(folds),function(k) {
    d <- make(folds[[k]],seed+100*k,budget)
    if(is.null(d)) return(NULL)
    inner <- st6_folds(p,method,blocks=3L,site_blocks=site_blocks,obs=folds[[k]]$train)
    inner <- Filter(Negate(is.null),lapply(seq_along(inner),function(j)
      make(inner[[j]],seed+100*k+10*j,max(64L,budget%/%2L))))
    reference <- if(!is.null(truth)) truth(d$te$z$idx)
    bind8(lapply(weightings,function(w) bind8(lapply(c(FALSE,if(!is.null(coords)) TRUE),function(h) {
      cols <- function(z,vars) with(z$a$columns,name[group=="nuisance"| (h & group=="geography")|predictor%in%vars])
      all <- cols(d,unlist(groups))
      tune <- st6_tune(inner,c(.0001,.01,1),function(z) cols(z,unlist(groups)),w)
      bind8(lapply(masks,function(i) {
        vars <- unlist(groups[as.logical(intToBits(i)[seq_along(groups)])])
        fit <- st6_fit(d$tr,d$a,tune$lambda,intersect(all,cols(d,vars)),w)
        mu <- st6_predict(fit,d$te$b)
        s <- st6_loss(d$te$z,mu,d$te$i)
        corr <- slope <- rep(NA_real_,nrow(s))
        if(!is.null(reference) && i==max(masks)) for(j in seq_len(nrow(s))) {
          ii <- d$te$i
          if(!startsWith(s$class[j],"overall")) ii <- ii[d$te$z$class[ii]==s$class[j]]
          ii <- ii[is.finite(reference[ii]) & is.finite(mu[ii])]
          if(length(ii)>3 && sd(reference[ii])>1e-12 && sd(mu[ii])>1e-12) {
            corr[j] <- cor(mu[ii],reference[ii])
            slope[j] <- cov(mu[ii],reference[ii])/var(mu[ii])
          }
        }
        data.frame(fold=k,method,adjust=h,weighting=w,mask=i,s,lambda=tune$lambda,inner=tune$inner,
                   correlation=corr,slope)
      }))
    }))))
  })
  S <- bind8(L)
  if(!nrow(S)) return(list(scores=data.frame(),importance=data.frame()))
  imp <- bind8(lapply(split(S,interaction(S$adjust,S$class,S$weighting,drop=TRUE)),function(s) {
    data.frame(adjust=s$adjust[1],class=s$class[1],weighting=s$weighting[1],method,
      st8_shapley(data.frame(s,loss=s$mse,model="joint",component="dissimilarity"),names(groups)))
  }))
  list(scores=S[S$mask %in% c(0L,max(masks)),],importance=imp)
}
