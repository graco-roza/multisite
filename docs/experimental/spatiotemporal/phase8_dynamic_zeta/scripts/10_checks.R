source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
m <- read8("mathematical")
r <- read8("pair_benchmark")
stopifnot(sum(m$n)==52096L,all(as.matrix(m[c("additivity","quotient","permutation","crossed")])<1e-10),
          all(r$maximum_error<1e-10),all(r$phase8_undefined_only==0),
          all(read8("integration")$passed))
s <- read8("sim_skill")
n <- as.integer(Sys.getenv("ST8_REPS","100"))
i <- subset(s,cell%in%c("baseline","null","proxy09","numerical","numerical_null")&
               q==2 & target=="dynamic"&validation=="temporal"&!grouped&
               component=="gain_hom"&model=="independent"&feature=="E1"&
               metric==ifelse(cell%in%c("numerical","numerical_null"),"relative","incidence"))
stopifnot(length(unique(i$cell))==5L,all(i$records==n))
a <- read8("sim_prediction")
j <- subset(a,grepl("^reconciled",model)&target=="dynamic")
stopifnot(all(j$violation==0,na.rm=TRUE), all(j$overflow_or_unusable>=0))
f <- read8("fish_extraction")
stopifnot(f$sites==181,f$waterbodies==65)
m <- read8("moth_local")
stopifnot(all(m$n==253))
D <- read8("lake_joint_eligibility")
tot <- aggregate(eligible~dataset+metric+q+observations,D,sum)
stopifnot(max(abs(tot$eligible/choose(tot$observations,tot$q)-1))<1e-12)
stopifnot(length(Sys.glob(file.path(root,"figures","*.png")))==10L,
          length(Sys.glob(file.path(root,"figures","*.pdf")))==10L)
write8(data.frame(check=c("all 52096 observed configurations","all five decisive cells",
  "bounded reconciliation","fish extraction","moth local support","complete joint class sizes","ten figure pairs"),
  passed=TRUE),"acceptance_checks")
