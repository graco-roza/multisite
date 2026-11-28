source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
reps <- as.integer(Sys.getenv("ST6_REPS","100"))
scores <- read6("main_scores")
b <- subset(scores,experiment=="budget"&budget==2048&method=="temporal")
stopifnot(length(unique(b$replicate))==reps,all(b$drawn==1128*14),
    max(scores$max_shapley_error)<1e-10)
good <- scores$architecture%in%c("M0","M2_equal","M2_reliability")
stopifnot(all(scores$incompatible_endpoint[good]==0),
    all(read6("validation_checks")$pass))
imp <- read6("main_importance")
counts <- unique(imp[c("experiment","scenario","strength","replicate")])
stopifnot(all(table(counts$experiment,counts$scenario,counts$strength)%in%c(0L,reps)))
ref <- read6("reference_signal")
stopifnot(all(ref$signal_var>=0),all(ref$signal_fraction>=0 & ref$signal_fraction<=1,na.rm=TRUE))
stopifnot(length(Sys.glob(file.path(phase,"figures","*.pdf")))==10L,
          length(Sys.glob(file.path(phase,"figures","*.png")))==10L)
