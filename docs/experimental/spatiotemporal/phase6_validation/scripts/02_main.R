source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
reps <- as.integer(Sys.getenv("ST6_REPS","100"))
settings <- rbind(
  expand.grid(experiment="strength",scenario=c("expansion","contraction"),strength=c(0,.5,1,2,4),
              replicate=seq_len(reps),stringsAsFactors=FALSE),
  expand.grid(experiment="mechanism",scenario=c("redistribution","numerical","null"),strength=c(0,1),
              replicate=seq_len(reps),stringsAsFactors=FALSE),
  expand.grid(experiment="budget",scenario="mixed",strength=1,replicate=seq_len(reps),stringsAsFactors=FALSE),
  expand.grid(experiment="cancellation",scenario=c("balanced","homogenising","differentiating","null"),
              strength=1,replicate=seq_len(reps),stringsAsFactors=FALSE))
settings <- settings[!(settings$experiment=="mechanism"&settings$scenario=="null"&settings$strength==1),]
only <- Sys.getenv("ST6_EXPERIMENT","")
if(nzchar(only)) settings <- settings[settings$experiment==only,]
make <- function(i) {
  q <- settings[i,]
  if(i%%50L==1L) message(q$experiment," ",i," of ",nrow(settings))
  seed <- 60100L+q$replicate
  case <- q$scenario
  budget <- if(q$experiment=="budget") c(32L,128L,512L,2048L) else
    if(q$experiment=="cancellation") 96L else 64L
  abundance <- case=="numerical" || q$experiment=="cancellation"
  driver <- if(q$experiment=="cancellation") "weather" else switch(case,expansion="E1",
          contraction="E2",redistribution="E2",numerical="E1",mixed="E1|E2",null="")
  predictors <- if(case=="mixed" || (case=="null" && q$experiment=="mechanism")) c("E1","E2","noise1") else
    if(q$experiment=="cancellation") c("weather","noise1","noise2") else c(driver,"noise1","noise2")
  sim <- if(q$experiment=="cancellation") st6_cancellation(seed,n=22,species=48,pairs=15,scenario=case) else
    st6_trajectory(seed,n=if(q$experiment=="budget") 48L else 26L,
      species=if(q$experiment=="budget") 100L else 80L,times=15L,strength=q$strength,scenario=case)
  z <- st6_data(sim,budget=max(budget),abundance=abundance,draws=4L,predictors=predictors,seed=841)
  stopifnot(z$error<1e-10)
  risk <- if(is.null(sim$risk) || !any(is.finite(sim$risk$eligible))) NULL else cbind(q,sim$risk[!is.na(sim$risk$eligible),])
  matched <- if(q$experiment=="budget") cbind(q,st6_budget_errors(z,budget,max(budget))) else NULL
  allocation <- NULL
  if(q$experiment=="budget" && q$replicate<=16) {
    al0 <- st6_subset(z,z$sample_index<=128)
    al1 <- st6_data(sim,budget=128,draws=16,predictors=predictors,seed=841,allocation_seed=604)
    stopifnot(identical(al0$rows$sites,al1$rows$sites))
    dis <- rowsum(al0$phi-al1$phi,al0$rows$period)/128
    allocation <- cbind(q,data.frame(process=colnames(dis),rms_period_difference=sqrt(colMeans(dis^2))))
  }
  truth <- NULL
  if(q$experiment=="cancellation") {
    independent <- st6_cancellation(seed+81400L,n=22,species=48,pairs=24,scenario=case)
    j <- match("numerical",colnames(z$phi))
    d <- rowsum(z$phi[,j],z$rows$period)/96
    stopifnot(max(abs(d[,1]-sim$truth$signed))<.13,
              !any(abs(z$phi[,-j])>1e-10))
    truth <- cbind(q,independent$truth)
  }
  validations <- list()
  for(b in budget) {
    x <- st6_subset(z,z$sample_index<=b)
    mode <- if(q$experiment=="budget" && b==128L) c("temporal","spatial") else "temporal"
    if(q$experiment=="cancellation") mode <- c("temporal")
    for(method in mode) {
      full <- st6_validate(x,method,directional=q$experiment=="cancellation" || case=="numerical",
                          sensitivity=q$experiment=="budget" && b==128L && q$replicate<=20L)
      label <- cbind(q,budget=b,method,driver,drawn=nrow(x$rows),eligible=z$eligible,
                      max_shapley_error=z$error)
      key <- paste(b,method)
      validations[[key]] <- list(scores=cbind(label,full$scores),
        importance=cbind(label,full$importance), penalties=cbind(label,full$penalties))
      if(q$experiment=="budget" && q$replicate<=12L && b==128L && method=="temporal") {
        for(comp in c("retuned","composition")) {
          a <- st6_validate(x,method,retune=comp=="retuned",structure=comp=="composition")
          validations[[paste(key,comp)]] <- list(
            scores=cbind(label,sensitivity_label=comp,a$scores),
            importance=cbind(label,sensitivity_label=comp,a$importance),penalties=NULL)
        }
      }
    }
  }
  ret <- lapply(c("scores","importance","penalties"),function(n) bind6(lapply(validations,`[[`,n)))
  c(setNames(ret,c("scores","importance","penalties")),
       list(risk=risk,budget_error=matched,allocation=allocation,cancellation_truth=truth))
}
ans <- work6(seq_len(nrow(settings)),make)
prefix <- if(nzchar(only)) paste0("main_",only,"_") else "main_"
for(n in names(ans[[1]])) {
  x <- bind6(lapply(ans,`[[`,n))
  if(nrow(x)) write6(x,paste0(prefix,n))
}
