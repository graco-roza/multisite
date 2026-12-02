with_png <- function(code) {
  f <- tempfile(fileext = ".png"); grDevices::png(f); on.exit({ grDevices::dev.off(); unlink(f) })
  force(code)
}
