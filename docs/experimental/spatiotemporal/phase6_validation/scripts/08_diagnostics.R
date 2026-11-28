source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
legacy <- read6("legacy_importance")
legacy <- subset(legacy,(process=="expansion" & predictor=="E1") |
                  (process%in%c("contraction","redistribution") & predictor=="E2"))
legacy$ranked_first <- legacy$rank==1
write6(aggregate(cbind(ranked_first,importance,improvement)~budget+process,legacy,mean),"summary_legacy_recovery")

# Cost of fitting/predicting a full coalition after nested hyperparameter tuning.
# The shared tuning cost is tracked separately in the validation tables.
sim <- st6_trajectory(4423,n=48,species=100,times=15)
z <- st6_data(sim,budget=512,draws=4,predictors=c("E1","E2","noise1"))
runtime <- lapply(st6_folds(z,"temporal"),function(f) {
  q <- st6_tune(f$inner,colnames(f$a),TRUE,processes=colnames(z$phi))
  d <- st6_prepared(f,colnames(f$a))
  n <- ncol(d$P)
  timed <- function(expr) {
    call <- substitute(expr)
    env <- parent.frame()
    system.time(for(i in 1:15) eval(call,env))[["elapsed"]]/15
  }
  endpoint <- timed(st6_ep(d,q$total))
  contrast <- timed(d$U%*%.st5_ridge(d$X,d$P-rowMeans(d$P),d$w,q$contrast))
  signed <- timed(lapply(unique(q$separate),function(l) {
    j <- which(q$separate==l)
    d$U%*%.st5_ridge(d$X,d$P[,j,drop=FALSE],d$w,l)
  }))
  dir <- timed(lapply(seq_len(n),function(j) st6_dir(d,j,q$direction[j])))
  data.frame(fold=f$label,train=nrow(d$X),test=nrow(d$U),
             component=c("endpoint","centered_ridge","separate_ridge","directional_models"),
             seconds=c(endpoint,contrast,signed,dir))
})
write6(bind6(runtime),"runtime_components")

s <- read6("main_scores")
base_case <- subset(s,experiment=="budget"&budget==128&is.na(sensitivity_label) &
                    estimand%in%c("signed","net","joint"))
f <- aggregate(cbind(loss,incompatible_endpoint,incompatible_process)~
     architecture+method+coalition+estimand+process,base_case,mean)
f$rmse <- sqrt(f$loss)
f$information_set <- c(`-3`="no change",`-2`="C: environment without baseline",
   `-1`="A: intercept and lag",`0`="B: baseline and lag",`7`="D: environment and baseline")[as.character(f$coalition)]
write6(f,"baseline_and_model_summary")

# Model selection data retain process-specific losses in the original diversity units.
e <- subset(read6("lake_scores"),estimand%in%c("signed","net","joint","homogenising","differentiating","gross"))
e$incompatible_endpoint[is.na(e$incompatible_endpoint)] <- 0
e <- aggregate(cbind(loss,incompatible_endpoint,incompatible_process)~
  dataset+response+design+architecture+estimand+process+coalition,e,mean)
e$rmse <- sqrt(e$loss)
write6(e,"lake_rmse_summary")
