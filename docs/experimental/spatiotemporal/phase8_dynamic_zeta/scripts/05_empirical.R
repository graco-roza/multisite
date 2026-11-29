source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
source(file.path(base,"phase5_model/scripts/archives.R"))
spatial_blocks <- function(site,x,y,n=3L) {
  z <- order(x,y)
  v <- integer(length(z)); v[z] <- cut(seq_along(z),n,labels=FALSE)
  setNames(v,site)
}
lake <- st5_lake_archive(file.path(base,"phase4_swedish_lakes"))
geo <- read.csv(file.path(base,"phase4_swedish_lakes/data/processed/lake_geography.csv"))
coord <- as.matrix(geo[,c("latitude","longitude")]); rownames(coord) <- geo$EU_ID
settings <- expand.grid(dataset=names(lake$inputs),metric=c("incidence","relative"),q=c(2L,3L,4L,6L),
                        stringsAsFactors=FALSE)
descriptive <- function(z) {
  e <- z$endpoints; c <- colnames(z$phi)
  if(is.null(e)) return(data.frame(component=c,n=nrow(z$a),eligible=z$eligible,defined=colSums(is.finite(z$phi)),
                           mean=colMeans(z$phi,na.rm=TRUE)))
  do.call(rbind,lapply(split(seq_len(nrow(z$a)),z$rows$period),function(i) {
    data.frame(initial=z$rows$initial[i[1]],final=z$rows$final[i[1]],component=c,rows=length(i),
       mean=colMeans(z$phi[i,,drop=FALSE],na.rm=TRUE),taxa=colMeans(z$taxa[i,,drop=FALSE],na.rm=TRUE),
       zero_sharing=mean(e[i,"Z0"]==0,na.rm=TRUE),raw_zeta=mean(e[i,"Z0"],na.rm=TRUE),
       raw_zeta_change=mean(e[i,"Z1"]-e[i,"Z0"],na.rm=TRUE),
       richness=mean(e[i,"alpha0"],na.rm=TRUE),richness_change=mean(e[i,"alpha1"]-e[i,"alpha0"],na.rm=TRUE),
       dissimilarity=mean(e[i,"D0"],na.rm=TRUE),delta=mean(z$y[i]-z$baseline[i],na.rm=TRUE))
  }))
}
res <- work8(seq_len(nrow(settings)),function(i) {
  u <- settings[i,]
  message(u$dataset," ",u$q," ",u$metric)
  p <- lake$inputs[[u$dataset]]$p
  q <- u$q; metric <- u$metric
  xy <- coord[p$sites,,drop=FALSE]
  stopifnot(all(is.finite(xy)))
  rn <- .st6_seeded(9031,setNames(sample(rep(1:3,length.out=length(p$sites))),p$sites))
  geo <- spatial_blocks(p$sites,xy[,1],xy[,2])
  out <- list()
  save <- function(o,key) {
    for(n in names(o)) if(nrow(o[[n]])) out[[n]] <<- bind8(list(out[[n]],cbind(key,o[[n]])))
  }
  z <- st8_data(p,q,"change",metric,48L,lag=1,seed=811)
  out$trajectory <- cbind(u,descriptive(z),eligible=z$eligible)
  methods <- c("temporal",if(q==2L) c("held_site","geographic"))
  for(m in methods) {
    v <- st8_validate(p,z,method=if(m=="temporal") m else "spatial",
      site_blocks=if(m=="geographic") geo else rn,coords=xy)
    save(v,data.frame(u,task="dynamic",validation=m,reorganisation=FALSE))
  }
  if(q==2L) {
    t <- st8_validate(p,z,coords=xy,reorganisation=TRUE)
    save(t,data.frame(u,task="dynamic",validation="temporal",reorganisation=TRUE))
  }
  sp <- st8_data(p,q,"spatial",metric,48L)
  save(st8_validate(p,sp,coords=xy),data.frame(u,task="static",validation="temporal",reorganisation=FALSE))
  if(q==2L) {
    local <- st8_data(p,2,"local",metric,Inf,lag=1)
    out$local <- cbind(u,descriptive(local))
    # Relative directional halves are mathematically identical. Fit incidence
    # loss and gain only; describe relative total reorganisation.
    if(metric=="incidence")
      save(st8_validate(p,local,coords=xy),data.frame(u,task="local",validation="temporal",reorganisation=FALSE))
  }
  jmetric <- if(metric=="relative") "abundance" else metric
  for(m in c("temporal",if(q==2L) c("held_site","geographic"))) {
    j <- st8_joint(p,q,jmetric,method=if(m=="temporal") m else "spatial",
       site_blocks=if(m=="geographic") geo else rn,coords=xy,budget=224,
       weightings=if(q==2L && m=="temporal") c("balanced","natural") else "balanced")
    names(j) <- paste0("joint_",names(j))
    save(j,data.frame(u,validation=m))
  }
  counts <- st6_counts(p,q)
  out$joint_eligibility <- data.frame(u,observations=nrow(p$x),class=names(counts),eligible=unname(counts))
  out
})
for(n in unique(unlist(lapply(res,names)))) write8(bind8(lapply(res,`[[`,n)),paste0("lake_",n),
    raw=n%in%c("scores","importance","joint_scores","joint_importance"))
p <- st5_moth_archive(file.path(base,"phase4b_annual_metacommunities"))
stopifnot(nrow(p$x)==282L)
moth <- lapply(c(2L,3L,4L,6L),function(q)
  data.frame(q,descriptive(st8_data(p,q,"change",budget=if(q==2L) Inf else 256L,lag=1))))
write8(bind8(moth),"moth_trajectory")
write8(descriptive(st8_data(p,2,"local",budget=Inf,lag=1)),"moth_local")
write8(bind8(lapply(c(2L,3L,4L,6L),function(q) {
  a <- st6_counts(p,q)
  data.frame(q,class=names(a),eligible=unname(a))
})),"moth_joint_eligibility")
