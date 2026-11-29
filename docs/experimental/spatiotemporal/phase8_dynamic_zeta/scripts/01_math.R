source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
stopifnot(requireNamespace("ecopart",quietly=TRUE))
set.seed(830001)
rows <- function(q,n) matrix(seq_len(q*n),n,byrow=TRUE)
generate <- function(q,n,f,exhaustive=FALSE) {
  if(exhaustive) return(t(vapply(0:4095,function(i) as.integer(intToBits(i)[1:12]),integer(12))))
  matrix(f(2*q*8*n),n)
}
cases <- list()
pairs <- list()
for(q in c(2,3,4,6,8,10)) {
  for(kind in c(if(q==2) "exhaustive","incidence","absolute","relative")) {
    metric <- if(kind=="exhaustive") "incidence" else kind
    n <- if(kind=="exhaustive") 4096L else if(q==2) 10000L else 1200L
    v <- generate(q,n,if(metric=="incidence") function(n) rbinom(n,1,.4) else
                   function(n) sample(c(0,0,0,1,2,5,8,13,21),n,TRUE),kind=="exhaustive")
    S <- ncol(v)/(2*q)
    x <- matrix(aperm(array(v,c(n,2*q,S)),c(2,1,3)),n*2*q,S)
    if(kind=="relative") x <- x*sample(c(.7,1,1.2,1.6),nrow(x),TRUE)
    a <- rows(2*q,n)[,seq_len(q),drop=FALSE]; b <- a+q
    cross <- metric=="incidence"
    z <- st8_account(x,a,b,metric,cross)
    pp <- sample(q)
    zz <- st8_account(x[,sample(S),drop=FALSE],a[,pp,drop=FALSE],b[,pp,drop=FALSE],metric,cross)
    err <- function(x) max(c(0,abs(x)),na.rm=TRUE)
    analytical <- function(j) {
      A <- x[a[j,],,drop=FALSE]; B <- x[b[j,],,drop=FALSE]
      if(metric=="relative") {
        if(any(rowSums(A)==0|rowSums(B)==0)) return(NA_real_)
        A <- A/rowSums(A); B <- B/rowSums(B)
      }
      alpha <- c(mean(rowSums(A)),mean(rowSums(B)))
      if(any(alpha==0)) return(NA_real_)
      Z <- c(sum(apply(A,2,min)),sum(apply(B,2,min)))
      (Z[1]*diff(alpha)-alpha[1]*diff(Z))/prod(alpha)
    }
    id <- err(rowSums(z$four)-z$delta)
    qe <- err(z$delta-vapply(seq_len(n),analytical,numeric(1)))
    perm <- max(err(z$four-zz$four),err(z$cross-zz$cross),err(z$endpoint-zz$endpoint))
    signs <- min(sweep(z$four,2,st8_sign,"*"),na.rm=TRUE)
    e <- z$endpoint
    tc <- if(cross) max(err(e[,"D0"]-e[,"T0"]-e[,"N0"]), err(e[,"D1"]-e[,"T1"]-e[,"N1"]),
      err(rowSums(z$cross[,1:2])-(e[,"T1"]-e[,"T0"])),err(rowSums(z$cross[,3:4])-(e[,"N1"]-e[,"N0"])),
      err(rowSums(z$cross[,c(1,3)])-rowSums(z$four[,1:2])),
      err(rowSums(z$cross[,c(2,4)])-rowSums(z$four[,3:4]))) else 0
    cases[[length(cases)+1]] <- data.frame(q,kind,n,defined=sum(is.finite(z$delta)),additivity=id,
      quotient=qe,permutation=perm,crossed=tc,min_signed_magnitude=signs)
    stopifnot(max(id,qe,perm,tc,-signs)<1e-10,
              identical(is.na(z$delta),!complete.cases(z$four)))
    if(q!=2) next
    ref <- t(vapply(seq_len(n),function(j) {
      A <- x[a[j,],,drop=FALSE]; B <- x[b[j,],,drop=FALSE]
      if(metric=="relative") {
        if(any(rowSums(A)==0|rowSums(B)==0)) return(rep(NA_real_,4))
        A <- A/rowSums(A); B <- B/rowSums(B)
      }
      unname(ecopart::ecopart.pair(A,B,if(cross) "sorensen" else "bray-curtis","four"))
    },numeric(4)))
    R <- if(cross) st7_pair(x[a[,1],]>0,x[a[,2],]>0,x[b[,1],]>0,x[b[,2],]>0)
    if(cross) stopifnot(max(err(z$four-R$four[,st8_components]),err(z$cross-R$cross[,st8_cross_names]))<1e-10,
                        identical(is.na(z$cross),is.na(R$cross[,st8_cross_names])))
    for(j in seq_len(4)) {
      ok <- is.finite(ref[,j]) & is.finite(z$four[,j])
      pairs[[length(pairs)+1]] <- data.frame(kind,component=st8_components[j],tested=n,
        common=sum(ok),ecopart_undefined_only=sum(!is.finite(ref[,j]) & is.finite(z$four[,j])),
        phase8_undefined_only=sum(is.finite(ref[,j]) & !is.finite(z$four[,j])),
        maximum_error=err(z$four[ok,j]-ref[ok,j]),
        phase7_error=if(cross) err(z$four[,j]-R$four[,st8_components[j]]) else NA_real_)
      stopifnot(any(ok),err(z$four[ok,j]-ref[ok,j])<1e-10)
    }
    j <- head(which(complete.cases(ref,z$four)),120)
    for_plot <- data.frame(kind,component=rep(st8_components,each=length(j)),direct=as.vector(z$four[j,]),
                           reference=as.vector(ref[j,]))
    write8(for_plot,paste0("pair_plot_",kind),raw=TRUE)
  }
}
write8(bind8(cases),"mathematical")
write8(bind8(pairs),"pair_benchmark")
x <- matrix(c(1,1,2,8,0,2,1,3,2,1,0,4),4,3)
lc <- st8_local(x[1:2,],x[3:4,],"relative")
stopifnot(max(abs(lc[,1]-lc[,2]))<1e-10)
p <- st5_input(data.frame(site=c("A","B","A","C","C"),time=c(1,1,2,2,3),
                          available=c(TRUE,TRUE,TRUE,FALSE,TRUE)),incidence=matrix(1,5,2))
for(q in 2:4) {
  s <- st6_combinations(p,q,exhaustive=TRUE)
  stopifnot(nrow(s$idx)==choose(4,q),!anyDuplicated(s$idx),all(s$idx<=4))
}
edge <- list()
for(q in c(2,3,4,6,8,10)) {
  A <- cbind(core=rep(1,q), common=rep(1,q), rare=c(1,rep(0,q-1)))
  cases <- list(rare_loss={B<-A;B[1,3]<-0;B},
      ubiquitous_loss={B<-A;B[1,2]<-0;B},
      regional_disappearance={B<-A;B[,2]<-0;B},
      newly_ubiquitous={B<-A;B[,3]<-1;B},
      redistribution={B<-A;B[1,3]<-0;B[2,3]<-1;B},
      no_change=A,final_unshared={B<-A;B[1,]<-0;B},
      final_empty=A*0)
  out <- lapply(cases,function(B) st8_account(rbind(A,B),matrix(seq_len(q),1),
                 matrix(q+seq_len(q),1),"incidence",TRUE))
  stopifnot(out$rare_loss$four[1,"loss_hom"]<0,out$ubiquitous_loss$four[1,"loss_dif"]>0,
        out$regional_disappearance$endpoint[1,"Z1"]<out$regional_disappearance$endpoint[1,"Z0"],
        out$newly_ubiquitous$four[1,"gain_hom"]<0,
        abs(out$redistribution$delta)<1e-12,
        all(out$no_change$four==0),is.finite(out$final_unshared$delta),
        all(is.na(out$final_empty$four)))
  edge[[length(edge)+1L]] <- bind8(lapply(names(out),function(n) {
    z <- out[[n]]
    data.frame(q,case=n,z$endpoint,z$four,setNames(as.data.frame(z$taxa),
               paste0("taxa_",st8_components)),check.names=FALSE)
  }))
}
# An observed empty community is defined for raw-count Bray–Curtis if the
# combination still has total abundance; its relative composition is undefined.
a <- rbind(c(1,0),c(0,0),c(2,4),c(3,1))
stopifnot(is.finite(st8_account(a,matrix(1:2,1),matrix(3:4,1),"absolute")$delta),
          is.na(st8_account(a,matrix(1:2,1),matrix(3:4,1),"relative")$delta))
write8(bind8(edge),"ecological_examples")
# Globally swapping two taxon columns preserves endpoint shared mass but can
# hide large opposing contributions even when every taxon remains present.
swaps <- lapply(c(2,3,4,6,8,10),function(q) {
  v <- rep(c(.23,.67),length.out=q)
  A <- cbind(v,.9-v,.1)
  B <- A[,c(2,1,3)]
  z <- st8_account(rbind(A,B),matrix(seq_len(q),1),matrix(q+seq_len(q),1),"relative")
  stopifnot(abs(z$delta)<1e-10,sum(abs(z$four))>.1,all(A>0&B>0))
  data.frame(q,net=z$delta,gross=sum(abs(z$four)),z$four,check.names=FALSE)
})
write8(bind8(swaps),"opposition_example")
