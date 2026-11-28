base <- "docs/experimental/spatiotemporal"
phase <- file.path(base,"phase6_validation")
source(file.path(base,"phase5_model/load.R"))
cache <- file.path(phase,".cpp-cache")
dir.create(cache,showWarnings=FALSE)
st5_load(base,cache=cache)
for(f in Sys.glob(file.path(phase,"R/*.R"))) source(f)
write6 <- function(x,n) {
  path <- file.path(phase,"results",paste0(n,".csv"))
  if(grepl("^main_.*(scores|importance|penalties|risk|truth)$",n)) {
    out <- gzfile(paste0(path,".gz"),"wt",compression=6)
    on.exit(close(out))
  } else out <- path
  write.csv(x,out,row.names=FALSE)
}
read6 <- function(n) {
  path <- file.path(phase,"results",paste0(n,".csv"))
  read.csv(if(file.exists(paste0(path,".gz"))) paste0(path,".gz") else path)
}
bind6 <- function(x) data.table::rbindlist(x,use.names=TRUE,fill=TRUE)
work6 <- function(items,fun) {
  workers <- as.integer(Sys.getenv("ST6_WORKERS","5"))
  out <- if(workers>1L) parallel::mclapply(items,fun,mc.cores=workers,mc.preschedule=FALSE) else lapply(items,fun)
  bad <- vapply(out,inherits,logical(1),"try-error")
  if(any(bad)) stop(out[[which(bad)[1]]])
  out
}
