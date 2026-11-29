source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
reps <- as.integer(Sys.getenv("ST8_REPS","100"))
basic <- data.frame(scenario="gain_loss",effect=1.5,occupancy=.5,rho=0,missing=FALSE,irregular=FALSE)
case <- function(n,...) {
  d <- basic
  for(k in names(list(...))) d[[k]] <- list(...)[[k]]
  cbind(cell=n,d)
}
screen <- bind8(list(case("weak",effect=.5),case("strong",effect=2.5),
    case("low_occupancy",occupancy=.25),case("high_occupancy",occupancy=.75),
    case("proxy03",rho=.3),case("proxy06",rho=.6),case("incomplete",missing=TRUE,irregular=TRUE),
    case("opposing",scenario="opposing",effect=2),case("hard",scenario="hard")))
main <- bind8(list(case("baseline"),case("null",effect=0),case("proxy09",rho=.9),
                    case("numerical",scenario="numerical"),case("numerical_null",scenario="numerical",effect=0)))
g <- rbind(merge(main,data.frame(replicate=seq_len(reps))),merge(screen,data.frame(replicate=1:8)))
only <- Sys.getenv("ST8_CELLS")
if(nzchar(only)) g <- g[g$cell%in%strsplit(only,",",fixed=TRUE)[[1]],]
g$study <- ifelse(g$cell%in%main$cell,"confirmation","screening")
response_info <- function(z) {
  e <- z$endpoints
  if(!is.null(e)) return(data.frame(response=colnames(z$phi),sampled=nrow(z$a),eligible=z$eligible,
     defined=sum(complete.cases(z$phi)),mean=colMeans(z$phi,na.rm=TRUE),variance=apply(z$phi,2,var,na.rm=TRUE),
     mean_raw_zeta=mean(e[,"Z0"],na.rm=TRUE),mean_richness=mean(e[,"alpha0"],na.rm=TRUE),
     zero_sharing=mean(e[,"Z0"]==0,na.rm=TRUE),mean_dissimilarity=mean(e[,"D0"],na.rm=TRUE),
     mean_taxa=colMeans(z$taxa,na.rm=TRUE)))
  data.frame(response=colnames(z$phi),sampled=nrow(z$a),eligible=z$eligible,
     defined=sum(complete.cases(z$phi)),mean=colMeans(z$phi,na.rm=TRUE),variance=apply(z$phi,2,var,na.rm=TRUE))
}
run <- function(i) {
  u <- g[i,]
  if(i%%25L==1L) message(u$cell," ",i," of ",nrow(g))
  seed <- (if(u$study=="confirmation") 851000L else 831000L)+u$replicate
  sim <- st8_simulate(seed,u$scenario,u$effect,u$occupancy,u$rho,missing=u$missing,irregular=u$irregular)
  p <- st5_input(sim$records,abundance=sim$A,env=sim$env)
  random <- .st6_seeded(seed+100L,setNames(sample(rep(1:3,length.out=length(p$sites))),p$sites))
  coords <- sim$xy[match(p$sites,as.character(seq_len(nrow(sim$xy)))),,drop=FALSE]
  rownames(coords) <- p$sites
  spatial <- setNames(cut(rank(coords[,1]),3,labels=FALSE),p$sites)
  res <- list()
  collect <- function(x,key) {
    for(k in names(x)) if(nrow(x[[k]])) res[[k]] <<- rbind(res[[k]],cbind(key,x[[k]]))
  }
  fit <- function(z,q,metric,method="temporal",family="dynamic",regroup=FALSE) {
    truth <- NULL
    if(!is.null(sim$base) && z$type!="spatial") {
      ref <- st8_truth(sim,p,z,draws=if(u$replicate<=8) 16L else 6L,seed=seed+190L,
                       intervention=u$replicate<=4 && method=="temporal" && !regroup)
      truth <- matrix(ref[,,"on"],nrow(z$a),dimnames=list(NULL,dimnames(ref)[[2]]))
      if(dim(ref)[3]>1L) {
        for(sh in c("E1_off","E2_off")) {
          delta <- truth-ref[,,sh]
          key <- data.frame(u,q,metric,target=family,method,response=colnames(truth),switch=sh,
              rms=sqrt(colMeans(delta^2,na.rm=TRUE)),signed_mean=colMeans(delta,na.rm=TRUE))
          res$reference <<- rbind(res$reference,key)
        }
      }
    }
    f <- st8_validate(p,z,family,if(method=="geographic") "spatial" else method,
         if(method=="geographic") spatial else random,truth=truth,
         groups=if(regroup) list(E1_proxy=c("E1","proxy"),E2="E2"))
    if(length(f$scores)) f$scores$method <- NULL
    collect(f,data.frame(u,q,metric,target=family,validation=method,grouped=regroup))
  }
  primary <- u$cell%in%c("baseline","null")
  orders <- if(primary || u$study=="screening" || u$replicate<=8) c(2L,3L,4L,6L) else 2L
  for(q in orders) {
    metrics <- if(u$scenario=="numerical") "relative" else if(u$replicate<=8 || (q==2 && primary)) c("incidence","relative") else "incidence"
    for(metric in metrics) {
      z <- st8_data(p,q,"change",metric,24L)
      if(is.null(z)) next
      key <- data.frame(u,q,metric)
      res$support <- rbind(res$support,cbind(key,response_info(z)))
      fit(z,q,metric)
      if(q==2 && metric=="incidence" && u$replicate<=8)
        for(m in c("spatial","geographic")) fit(z,q,metric,m)
      if(metric=="incidence" && u$rho>0 && q==2 && u$replicate<=8) fit(z,q,metric,regroup=TRUE)
    }
    if(u$replicate<=8 && u$cell%in%c("baseline","null","hard","incomplete","numerical")) {
      for(metric in c("incidence","relative")) {
        J <- st8_joint(p,q,if(metric=="relative") "abundance" else "incidence",budget=128L,seed=seed)
        if(nrow(J$scores)) J$scores$method <- NULL
        if(nrow(J$importance)) J$importance$method <- NULL
        names(J) <- paste0("joint_",names(J))
        collect(J,data.frame(u,q,metric,validation="temporal"))
        z <- st8_data(p,q,"spatial",metric,24L)
        fit(z,q,metric,family="simplex")
      }
      if(q==2) fit(st8_data(p,q,"local","incidence",Inf),q,"incidence",family="simplex")
      if(q==2 && u$cell%in%c("baseline","hard"))
        fit(st8_data(p,q,"change","incidence",24L,crossed=TRUE),q,"incidence",family="cross")
    }
  }
  res
}
pieces <- work8(seq_len(nrow(g)),run)
prefix <- if(nzchar(only)) paste0("sim_",gsub(",","_",only)) else "sim"
for(k in unique(unlist(lapply(pieces,names)))) write8(bind8(lapply(pieces,`[[`,k)),paste0(prefix,"_",k),TRUE)
