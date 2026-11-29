source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
mean8 <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
sum8 <- function(x,key,y) {
  if(!nrow(x)) return(data.frame())
  select <- intersect(y,names(x))
  parts <- split(seq_len(nrow(x)),interaction(x[key],drop=TRUE))
  bind8(lapply(parts,function(i) {
    val <- lapply(x[i,select,drop=FALSE],mean8)
    data.frame(x[i[1],key,drop=FALSE],records=length(i),val,check.names=FALSE)
  }))
}
sim <- function(n) {
  x <- read8(paste0("sim_",n),TRUE)
  for(cell in c("incomplete","numerical_null")) {
    f <- file.path(root,"raw",paste0("sim_",cell,"_",n,".csv"))
    if(file.exists(f)) {
      y <- read8(paste0("sim_",cell,"_",n),TRUE)
      if(nrow(y)) x <- bind8(list(x[x$cell!=cell,],y))
    }
  }
  x
}
s <- sim("importance")
s$gainful_first <- as.numeric(s$rank==1&s$skill>0)
s$first <- as.numeric(s$rank==1)
write8(sum8(s,c("cell","study","q","metric","target","validation","grouped","model","component","feature"),
       c("first","gainful_first","skill","importance")),"sim_skill")
S <- sim("scores")
S$information <- ifelse(S$mask==0,"nuisance","full")
k <- c("cell","study","q","metric","target","validation","grouped","model","component","information")
scores <- sum8(S,k,c("loss","correlation","slope","violation","maximum_violation","overflow_or_unusable","n","extrapolation"))
scores$rmse <- sqrt(scores$loss)
write8(scores,"sim_prediction")
write8(sum8(sim("support"),c("cell","study","q","metric","response"),
  c("eligible","sampled","defined","mean","variance","mean_raw_zeta","mean_richness",
    "zero_sharing","mean_dissimilarity","mean_taxa")),"sim_support")
write8(sum8(sim("reference"),c("cell","q","metric","target","method","response","switch"),c("rms","signed_mean")),
       "intervention_reference")
j <- sim("joint_importance")
j$first <- as.numeric(j$rank==1)
write8(sum8(j,c("cell","q","metric","class","feature","weighting"),c("first","importance","skill")),"sim_joint_skill")

b <- read8("lake_importance",TRUE)
write8(b,"lake_importance")
j <- read8("lake_joint_importance",TRUE)
write8(j,"lake_joint_importance")
f <- read8("lake_scores",TRUE)
j <- read8("lake_joint_scores",TRUE)
j$loss <- j$mse
j$task <- "joint"; j$model <- "joint"; j$component <- j$class
j$reorganisation <- FALSE
f$weighting <- "period"
u <- bind8(list(f,j))
u$information <- with(u,ifelse(adjust,ifelse(mask==0,"M1","M3"),ifelse(mask==0,"M0","M2")))
k <- c("dataset","q","metric","validation","task","model","component","reorganisation","weighting")
model_summary <- sum8(u,c(k,"information"),c("loss","violation","maximum_violation","overflow_or_unusable","n","extrapolation"))
model_summary$rmse <- sqrt(model_summary$loss)
write8(model_summary,"lake_model_scores")
gap <- reshape(model_summary[,c(k,"information","loss")],idvar=k,timevar="information",direction="wide")
p <- function(a,b) ifelse(is.finite(b)&b>1e-14,1-a/b,NA_real_)
gap$environment <- p(gap$loss.M2,gap$loss.M0)
gap$environment_given_geography <- p(gap$loss.M3,gap$loss.M1)
gap$geography <- p(gap$loss.M1,gap$loss.M0)
gap$joint <- p(gap$loss.M3,gap$loss.M0)
write8(gap,"lake_geography_contrasts")

fish <- read8("fish_waterbodies")
fish_sum <- sum8(fish,c("q","metric","component"),c("mean","delta","candidate","defined"))
fish_sum$max_error <- vapply(seq_len(nrow(fish_sum)),function(i) {
  x <- fish$maximum_error[fish$q==fish_sum$q[i]&fish$metric==fish_sum$metric[i]&fish$component==fish_sum$component[i]]
  if(any(is.finite(x))) max(x,na.rm=TRUE) else NA_real_
},numeric(1))
write8(fish_sum,"fish_summary")


lat <- read.csv(file.path(base,"phase4_swedish_lakes/data/processed/lake_geography.csv"))
e <- read.delim(file.path(base,"phase4_swedish_lakes/data/raw/02_ClimateData.tsv"),check.names=FALSE)
x <- merge(e,lat[,c("EU_ID","latitude","longitude")],by="EU_ID")
write8(data.frame(surveys=nrow(x),lakes=length(unique(x$EU_ID)),
      temperature_latitude=cor(x[[4]],x$latitude,use="complete.obs"),
      temperature_longitude=cor(x[[4]],x$longitude,use="complete.obs")),
       "climate_geography")
