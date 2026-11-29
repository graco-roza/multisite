base <- "docs/experimental/spatiotemporal"
root <- file.path(base,"phase8_dynamic_zeta")
source(file.path(base,"phase6_joint_model/load.R"))
cache <- file.path(tempdir(),"st8-cpp")
dir.create(cache,showWarnings=FALSE)
st6_load(base,cache=cache)
for (f in c("components","model","simulate"))
  source(file.path(base,"phase7_dynamic_components/R",paste0(f,".R")))
Rcpp::sourceCpp(file.path(root,"R/account.cpp"),cacheDir=cache)
for(f in Sys.glob(file.path(root,"R/*.R"))) source(f)
write8 <- function(x,name,raw=FALSE) {
  d <- file.path(root,if(raw) "raw" else "results")
  dir.create(d,showWarnings=FALSE)
  data.table::fwrite(x,file.path(d,paste0(name,".csv")),na="NA")
}
read8 <- function(name,raw=FALSE) as.data.frame(data.table::fread(
  file.path(root,if(raw) "raw" else "results",paste0(name,".csv"))))
bind8 <- function(x) as.data.frame(data.table::rbindlist(x,fill=TRUE,use.names=TRUE))
work8 <- function(tasks,f) {
  n <- as.integer(Sys.getenv("ST8_WORKERS","6"))
  res <- if(n>1) parallel::mclapply(tasks,f,mc.cores=n,mc.preschedule=FALSE) else lapply(tasks,f)
  bad <- vapply(res,function(x) inherits(x,"try-error")||is.null(x),logical(1))
  if(any(bad)) stop(paste(res[[which(bad)[1]]],collapse="\n"))
  res
}
