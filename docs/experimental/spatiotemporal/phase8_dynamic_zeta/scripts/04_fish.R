source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
dir.create(file.path(root,"raw"),showWarnings=FALSE)
archives <- c(code="https://zenodo.org/api/records/6618957/files/communityecologist/Rcodes-0.0.1.zip/content",
              data="https://idata.idiv.de/ddm/Data/DownloadZip/1873?version=5514")
paths <- setNames(c(Sys.getenv("ST8_FISH_CODE"),Sys.getenv("ST8_FISH_DATA")),names(archives))
for(n in names(paths)) if(!nzchar(paths[n])) {
  paths[n] <- file.path(root,"raw",paste0("fish_",n,".zip"))
  if(!file.exists(paths[n])) download.file(archives[n],paths[n],mode="wb",method="libcurl")
}
code <- unzip(paths["code"],list=TRUE)$Name
code <- code[grepl("\\.R$",code)]
stopifnot(unname(tools::md5sum(paths["code"]))=="8f5dab0570754af4cfa3b2817fd9cdbb")
files <- paste0("1873_2_RivFishTIME_",c("TimeseriesTable","SurveyTable"),".csv")
stopifnot(length(code)==1,all(files%in%unzip(paths["data"],list=TRUE)$Name))
wd <- getwd()
tmp <- tempfile("st8_fish"); dir.create(tmp)
unzip(paths["data"],files=files,exdir=tmp)
f <- unz(paths["code"],code)
src <- readLines(f); close(f)
stopifnot(length(grep("^# 01 Harrison",src))==1)
# Run the published extraction and formatting portion with original file names.
match <- grep("^# 01 Harrison",src)
e <- new.env(parent=globalenv())
tryCatch({setwd(tmp); eval(parse(text=src[seq_len(match-1L)]),e)},finally=setwd(wd))
groups <- split(seq_len(nrow(e$D1)),e$RPW)
summ <- list()
for(q in c(2,3,4,6)) for(metric in c("incidence","absolute","relative")) {
  available <- Filter(function(x) length(x)>=q,groups)
  if(!length(available)) next
  tab <- bind8(lapply(available,function(i) {
    a <- t(combn(i,q)); b <- a+nrow(e$D1)
    z <- st8_account(rbind(e$D1,e$D2),a,b,metric)
    re <- if(q==2) t(vapply(seq_len(nrow(a)),function(j) {
      x <- e$D1[a[j,],,drop=FALSE]; y <- e$D2[a[j,],,drop=FALSE]
      if(metric=="relative") {
        if(any(rowSums(x)==0|rowSums(y)==0)) return(rep(NA_real_,4))
        x <- x/rowSums(x); y <- y/rowSums(y)
      }
      unname(ecopart::ecopart.pair(x,y,if(metric=="incidence") "sorensen" else "bray-curtis","four"))
    },numeric(4))) else matrix(NA_real_,nrow(a),4)
    data.frame(component=st8_components,candidate=nrow(a),defined=colSums(is.finite(z$four)),
      mean=colMeans(z$four,na.rm=TRUE),delta=mean(z$delta,na.rm=TRUE),
      reference_common=colSums(is.finite(re)&is.finite(z$four)),
      maximum_error=apply(abs(re-z$four),2,function(x) if(any(is.finite(x))) max(x,na.rm=TRUE) else NA_real_)
    )
  }))
  tab$waterbody <- rep(names(available),each=4)
  summ[[paste(q,metric)]] <- data.frame(q,metric,tab)
}
write8(bind8(summ),"fish_waterbodies")
write8(data.frame(sites=nrow(e$D1),waterbodies=length(groups),
    data_md5=unname(tools::md5sum(paths["data"])),code_md5=unname(tools::md5sum(paths["code"]))),"fish_extraction")
