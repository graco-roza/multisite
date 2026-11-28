st6_nested_sets <- function(n,k,budget) {
  total <- choose(n,k)
  if(total<=1e5) {
    i <- sample.int(total,min(total,budget))
    return(t(combn(n,k)[,i,drop=FALSE]))
  }
  if(!is.finite(budget)) stop("Supply a finite budget for large combination spaces.")
  sets <- matrix(integer(),0,k)
  repeat {
    draws <- t(replicate(max(2L,budget-nrow(sets)),sort(sample.int(n,k))))
    sets <- unique(rbind(sets,draws))
    if(nrow(sets)>=budget) return(sets[seq_len(budget),,drop=FALSE])
  }
}

st6_eligible <- function(p,sim,k,m,budget,seed,dates="all") {
  s <- st5_support(p,"change",k,m,windows=sim$windows,budget=1L)
  if(dates!="all") {
    times <- vapply(s,function(q) q$a[1],numeric(1))
    part <- cut(times,breaks=seq(0,length(p$times),length.out=4),labels=c("early","middle","late"))
    s <- s[which(part==dates)]
  }
  for(i in seq_along(s)) {
    set.seed(seed + 1009L*i)
    sel <- st6_nested_sets(length(s[[i]]$region),k,budget)
    s[[i]]$sets <- matrix(s[[i]]$region[sel],ncol=k)
  }
  s
}

st6_data <- function(sim,k=2,m=1,budget=128L,draws=4L,abundance=FALSE,seed=120L,
                     predictors=NULL,dates="all",sample_records=sim$records,
                     allocation_seed=seed+601L) {
  p <- if(abundance) st5_input(sample_records,abundance=sim$abundance,env=sim$env) else
    st5_input(sample_records,incidence=sim$abundance>0,env=sim$env)
  s <- st6_eligible(p,sim,k,m,budget,seed,dates)
  z <- st5_responses(p,s,TRUE,draws=draws,seed=allocation_seed)
  if(!nrow(z$rows)) return(NULL)
  model <- st5_extract(z,if(abundance) "abundance" else "incidence")
  # Baseline composition predictors are community summaries on the same rectangles.
  ids <- do.call(rbind,z$rows$a)
  richness <- rowSums(p$x)
  model$structure <- cbind(initial_richness=rowMeans(matrix(richness[ids],nrow(ids))),
                            initial_shared=z$before[,"zeta_presence"])
  model$shared <- z$before[,"zeta_presence"]
  model$sample_index <- ave(seq_len(nrow(model$rows)),model$rows$period,FUN=seq_along)
  model$se <- matrix(z$allocation_se[,model$metric,colnames(model$phi)],nrow(model$rows))
  model$error <- z$efficiency_error
  model$eligible <- sum(vapply(s,`[[`,numeric(1),"eligible"))
  model$observations <- p
  model$predictors <- if(is.null(predictors)) colnames(p$env) else predictors
  model$site_blocks <- if(!is.null(sim$xy)) {
    site <- unique(sim$records$site)
    ranks <- rank(sim$xy[,1])
    setNames(cut(ranks,4L,labels=FALSE),site)
  } else sim$site_blocks
  model
}

st6_subset <- function(z,i) {
  w <- st5_subset(z,i)
  w$structure <- z$structure[i,,drop=FALSE]
  w$sample_index <- z$sample_index[i]
  w$shared <- z$shared[i]
  w$se <- z$se[i,,drop=FALSE]
  w
}

st6_budget_errors <- function(z,budgets,target) {
  data <- cbind(total=z$y-z$baseline,z$phi)
  period <- z$rows$period
  means <- function(i) rowsum(data[i,,drop=FALSE],period[i],na.rm=TRUE)[,] /
    as.numeric(table(period[i]))
  ref <- means(which(z$sample_index<=target & complete.cases(data)))
  bind6(lapply(budgets,function(b) {
    ids <- which(z$sample_index<=b & complete.cases(data))
    estimate <- means(ids)
    var_period <- lapply(split(which(z$sample_index<=target & complete.cases(data)),period[z$sample_index<=target & complete.cases(data)]),
       function(i) apply(data[i,,drop=FALSE],2,var)*max(0,1-min(b,length(i))/length(i))/min(b,length(i)))
    data.frame(budget=b,process=colnames(ref),combination_se=sqrt(colMeans(do.call(rbind,var_period))),
               response_rmse=sqrt(colMeans((estimate-ref)^2)),response_bias=colMeans(estimate-ref),
               allocation_row_mc_se=c(NA,sqrt(colMeans(z$se[ids,,drop=FALSE]^2,na.rm=TRUE))))
  }))
}

st6_effective <- function(p,ids,abundance) {
  x <- if(abundance) p$a/pmax(rowSums(p$a),.Machine$double.xmin) else p$x
  minima <- x[ids[,1],,drop=FALSE]
  if(ncol(ids)>1L) for(j in seq.int(2L,ncol(ids)))
    minima <- pmin(minima,x[ids[,j],,drop=FALSE])
  counts <- colSums(minima)
  if(sum(counts)>0) 1/sum((counts/sum(counts))^2) else NA_real_
}

st6_order_info <- function(z) {
  ids <- do.call(rbind,z$rows$a)
  data.frame(eligible=z$eligible,n=nrow(z$rows),effective_taxa=st6_effective(z$observations,ids,z$metric=="abundance"),
             zero_sharing=mean(z$shared==0),saturated=mean(z$y>=1-1e-12,na.rm=TRUE),
             valid=mean(complete.cases(z$phi)),attribution_rms=sqrt(mean(z$phi^2,na.rm=TRUE)))
}
