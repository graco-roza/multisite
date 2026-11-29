# A reproducible prefix of uniform combinations without replacement. For large
# spaces, sequential distinct draws give the same uniform prefix distribution.
st8_sets <- function(n,q,budget) {
  total <- choose(n,q)
  if(total<=1e5) {
    sets <- combn(n,q)
    return(t(sets[,sample.int(total,min(total,budget)),drop=FALSE]))
  }
  if(!is.finite(budget)) stop("Use a finite budget for large combination spaces.")
  z <- matrix(integer(),0,q)
  while(nrow(z)<budget) {
    m <- max(2,budget-nrow(z))
    z <- unique(rbind(z,t(replicate(m,sort(sample.int(n,q))))))
  }
  z[seq_len(budget),,drop=FALSE]
}

st8_data <- function(p,q=2L,type=c("change","spatial","local"),metric=c("incidence","relative","absolute"),
                     budget=32L,lag=NULL,seed=47L,crossed=FALSE) {
  type <- match.arg(type); metric <- match.arg(metric)
  if(metric!="incidence" && is.null(p$a)) stop("Supply abundance observations.")
  if(type=="spatial" && metric=="absolute") stop("Static abundance partition requires relative shares.")
  s <- st5_support(p,type,k=q,budget=1L,lag=lag)
  if(!length(s)) return(NULL)
  n <- vapply(s,`[[`,numeric(1),"eligible")
  begin <- end <- list()
  for(j in seq_along(s)) {
    g <- s[[j]]
    sets <- .st6_seeded(seed+1009L*j,st8_sets(length(g$focal),ncol(g$sets),budget))
    sites <- matrix(g$focal[sets],ncol=ncol(g$sets))
    begin[[j]] <- st5_observation_ids(p,sites,g$a)
    end[[j]] <- if(type=="spatial") begin[[j]] else st5_observation_ids(p,sites,g$b)
  }
  a <- do.call(rbind,begin); b <- do.call(rbind,end)
  idx <- if(type=="spatial") a else cbind(a,b)
  obs <- p$records
  start <- obs$time[a[,1]]; finish <- obs$time[b[,1]]
  r <- data.frame(k=ncol(a),m=1L,initial=start,final=finish,lag=finish-start,span=0,final_span=0,
                  period=rep(seq_along(s),vapply(begin,nrow,integer(1))))
  r$sites <- I(lapply(seq_len(nrow(a)),function(i) obs$site[a[i,]]))
  r$dates <- I(lapply(seq_len(nrow(a)),function(i) sort(unique(obs$time[idx[i,]]))))
  r$a <- I(lapply(seq_len(nrow(a)),function(i) a[i,]))
  r$b <- I(lapply(seq_len(nrow(a)),function(i) b[i,]))
  x <- if(metric=="incidence") p$x else p$a
  group <- if(type=="local") obs$site[a[,1]] else r$period
  out <- list(rows=r,type=type,metric=metric,weight_group=group,eligible=sum(n),a=a,b=b)
  if(type=="local") {
    out$phi <- st8_local(x[a[,1],,drop=FALSE],x[b[,1],,drop=FALSE],metric)
    out$baseline <- rep(0,nrow(a)); out$y <- rowSums(out$phi)
  } else if(type=="spatial") {
    v <- st6_dissimilarity(p,a)
    m <- if(metric=="incidence") c("turnover","nestedness") else c("occupancy","numerical")
    out$phi <- v[,m,drop=FALSE]; out$baseline <- rep(0,nrow(a)); out$y <- rowSums(out$phi)
    out$shared <- v[,"zeta"]
  } else {
    v <- st8_account(x,a,b,metric,crossed)
    out$phi <- v$four; out$baseline <- v$endpoint[,"D0"]; out$y <- v$endpoint[,"D1"]
    out$endpoints <- v$endpoint; out$taxa <- v$taxa
    if(crossed) out$cross <- v$cross
  }
  out
}

st8_subset <- function(z,i) {
  r <- st5_subset(z,i)
  for(n in c("a","b","endpoints","taxa","cross")) if(!is.null(z[[n]])) r[[n]] <- z[[n]][i,,drop=FALSE]
  if(!is.null(z$shared)) r$shared <- z$shared[i]
  r
}

st8_design <- function(p,z,basis,coords=NULL,local_reorganisation=FALSE,crossed=FALSE,geo="haversine") {
  if(z$type=="local") d <- st6_local_design(p,z,basis)
  else {
    d <- st6_design(p,z$a,basis,coords=coords,geo=geo,curvature=TRUE)
    keep <- d$columns$predictor!="" | (d$columns$name=="space")
    d$x <- d$x[,keep,drop=FALSE]; d$columns <- d$columns[keep,,drop=FALSE]
    d$columns$group[d$columns$name=="space"] <- "geography"
  }
  add <- function(x,n,pred="",group="nuisance") {
    x <- as.matrix(x); colnames(x) <- n
    d$x <<- cbind(d$x,x)
    d$columns <<- rbind(d$columns,data.frame(name=n,predictor=pred,group))
  }
  if(z$type=="change") {
    f <- st6_design(p,z$b,basis)
    col <- grep(":(P|S[123])$",colnames(f$x),value=TRUE)
    add(f$x[,col,drop=FALSE]-d$x[,col,drop=FALSE],sub(":",":d",col),sub(":.*","",col),"change")
    add(cbind(z$baseline,log1p(z$rows$lag),
              log1p(rowMeans(matrix(rowSums(p$x)[z$a],nrow(z$a))))),
        c("initial_dissimilarity","log_lag","initial_mean_richness"))
    if(crossed) add(z$endpoints[,"T0"],"initial_turnover")
    d$extrapolation <- d$extrapolation | f$extrapolation
    if(local_reorganisation) for(v in basis$vars) {
      B <- .st6_spline(basis,v,p$env[,v])$B
      x <- vapply(seq_len(ncol(B)),function(j)
        rowMeans(matrix(abs(B[z$a,j]-B[z$b,j]),nrow(z$a))),numeric(nrow(z$a)))
      add(x,paste0(v,":T",1:3),v,"reorganisation")
    }
  }
  if(!is.null(coords)) {
    xy <- coords[p$records$site, ,drop=FALSE]
    pos <- vapply(1:2,function(j) rowMeans(matrix(xy[z$a,j],nrow(z$a))),numeric(nrow(z$a)))
    add(pos,c("latitude","longitude"),group="geography")
  }
  d$missing <- rowSums(!is.finite(d$x))>0
  d
}
