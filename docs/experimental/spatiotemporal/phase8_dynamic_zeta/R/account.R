st8_components <- c("loss_hom","loss_dif","gain_hom","gain_dif")
st8_sign <- c(-1,1,-1,1)
st8_cross_names <- c("turnover_loss","turnover_gain","nestedness_loss","nestedness_gain")

st8_account <- function(x, before, after, metric=c("incidence","relative","absolute"), crossed=FALSE) {
  metric <- match.arg(metric)
  before <- as.matrix(before)
  after <- as.matrix(after)
  if (!identical(dim(before),dim(after)) || ncol(before)<2L || !nrow(before) ||
      any(!is.finite(before) | before!=trunc(before) | before<1 | before>nrow(x)) ||
      any(!is.finite(after) | after!=trunc(after) | after<1 | after>nrow(x)) ||
      any(apply(before,1,anyDuplicated)>0) || any(apply(after,1,anyDuplicated)>0))
    stop("Use aligned matrices of distinct, observed community indices at a fixed order.")
  if (!is.matrix(x) || anyNA(x) || any(!is.finite(x) | x<0)) stop("Communities must be finite and nonnegative.")
  if (crossed && metric!="incidence") stop("Turnover/nestedness crossing requires incidence.")
  if (metric=="incidence") x <- (x>0)+0
  empty <- rowSums(x)==0
  if (metric=="relative") x <- x/ifelse(empty,1,rowSums(x))
  z <- st8_account_cpp(x,before,after,metric!="incidence",crossed)
  colnames(z$endpoint) <- c("D0","D1","Z0","Z1","alpha0","alpha1","T0","T1","N0","N1")
  colnames(z$four) <- colnames(z$taxa) <- st8_components
  colnames(z$cross) <- st8_cross_names
  if (metric=="relative") {
    e0 <- rowSums(matrix(empty[before],nrow(before)))>0
    e1 <- rowSums(matrix(empty[after],nrow(after)))>0
    z$endpoint[e0,c("D0","Z0","alpha0")] <- NA_real_
    z$endpoint[e1,c("D1","Z1","alpha1")] <- NA_real_
    z$four[e0|e1,] <- z$taxa[e0|e1,] <- NA_real_
  }
  z$delta <- z$endpoint[,"D1"]-z$endpoint[,"D0"]
  z
}

st8_local <- function(a,b,metric=c("incidence","relative","absolute")) {
  metric <- match.arg(metric)
  if (!is.matrix(a) || !identical(dim(a),dim(b)) || any(!is.finite(a)|a<0) || any(!is.finite(b)|b<0))
    stop("Use aligned, observed, nonnegative community matrices.")
  empty <- rowSums(a)==0 | rowSums(b)==0
  if(metric=="incidence") {a <- (a>0)+0; b <- (b>0)+0}
  if(metric=="relative") {a <- a/rowSums(a); b <- b/rowSums(b)}
  denom <- rowSums(a+b)
  out <- cbind(loss=.st_ratio(rowSums(pmax(a-b,0)),denom),
               gain=.st_ratio(rowSums(pmax(b-a,0)),denom))
  if (metric=="relative") out[empty,] <- NA_real_
  out
}
