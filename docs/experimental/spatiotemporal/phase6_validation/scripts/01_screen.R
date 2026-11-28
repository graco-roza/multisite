source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
if(!identical(Sys.getenv("ST6_CHECKS_ONLY","FALSE"),"TRUE")) {
g <- expand.grid(scenario=c("expansion","contraction"),strength=c(0,.5,1,2,4),
                 target=c(.02,.05,.10),occupancy=c(.2,.5,.8),replicate=1:3,
                 stringsAsFactors=FALSE)
out <- work6(seq_len(nrow(g)),function(i) {
  u <- g[i,]
  sim <- st6_trajectory(33000+u$replicate,n=24,species=90,times=12,strength=u$strength,
                       target=u$target,occupancy=u$occupancy,scenario=u$scenario)
  driver <- if(u$scenario=="expansion") "E1" else "E2"
  z <- st6_data(sim,budget=48,predictors=c(driver,"noise1","noise2"))
  r <- st6_validate(z,grid=st6_grid)
  estimates <- r$importance[r$importance$process==u$scenario & r$importance$estimand=="signed",]
  risk <- sim$risk[sim$risk$process==u$scenario,]
  risk$period <- cut(risk$t,breaks=c(0,4,8,12),labels=c("early","middle","late"))
  contrast <- aggregate(cbind(eligible,expected,observed)~period,risk,mean)
  co <- match(z$rows$initial,seq_len(12))
  intervals <- cut(co,breaks=c(0,4,8,12),labels=c("early","middle","late"))
  j <- match(u$scenario,colnames(z$phi))
  contribution <- aggregate(cbind(signed=z$phi[,j],gross=abs(z$phi[,j]))~period,
                             data.frame(period=intervals),mean)
  stopifnot(max(abs(risk$expected-u$target),na.rm=TRUE)<1e-8,z$error<1e-10)
  list(importance=cbind(u,driver,estimates),risk=cbind(u,merge(contrast,contribution,by="period")))
})
write6(bind6(lapply(out,`[[`,"importance")),"screen_importance")
write6(bind6(lapply(out,`[[`,"risk")),"screen_risk")

}

sim <- st6_cancellation(51,n=24,species=60,pairs=12)
z <- st6_data(sim,budget=64,abundance=TRUE)
result <- st6_validate(z,directional=TRUE,sensitivity=TRUE)
stopifnot(nrow(result$scores)>0)
sm <- result$scores
stopifnot(all(sm$incompatible_endpoint[sm$architecture%in%c("M0","M2_equal","M2_reliability")]==0))
stopifnot(max(abs(z$phi[,-4,drop=FALSE]),na.rm=TRUE)<1e-10)
bray <- function(i) sum(abs(z$observations$a[i[1],]-z$observations$a[i[2],]))/2
truth <- vapply(z$rows$b,bray,numeric(1))-vapply(z$rows$a,bray,numeric(1))
stopifnot(max(abs(truth-z$phi[,"numerical"]))<1e-10)

pure <- st6_data(st6_trajectory(22,scenario="numerical",times=12),budget=32,abundance=TRUE)
stopifnot(max(abs(pure$phi[,1:3]),na.rm=TRUE)<1e-10,sd(pure$phi[,4])>0)
z2 <- st6_data(st6_trajectory(22,times=12),budget=128,seed=22)
s32 <- st6_subset(z2,z2$sample_index<=32)
z32 <- st6_data(st6_trajectory(22,times=12),budget=32,seed=22)
stopifnot(identical(s32$rows$sites,z32$rows$sites),max(abs(s32$phi-z32$phi))<1e-10)
sam <- st6_trajectory(31,times=12)
missing <- sam$records
missing$available <- (seq_len(nrow(missing)) %% 7L)!=0L
im <- st6_data(sam,budget=32,sample_records=missing)
stopifnot(nrow(im$observations$x)==sum(missing$available),
          all(unlist(im$rows$a)<=nrow(im$observations$x)),im$error<1e-10)
write6(data.frame(check=c("event calibration","Shapley additivity","reconciled endpoint bounds",
                          "cancellation dummy processes","pure numerical dummy processes",
                          "nested budget paired rows and allocations","incomplete monitoring support","independent pairwise Bray–Curtis identity"),pass=TRUE),"validation_checks")
