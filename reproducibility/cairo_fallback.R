## Loaded through R_PROFILE_USER by run_all.sh: on R builds whose cairo module cannot be loaded (e.g. macOS without XQuartz)
## cairo_pdf() fails even though capabilities("cairo") is TRUE; then fall back to the standard pdf() device.
.cairo_ok <- tryCatch({ f <- tempfile(fileext = ".pdf"); suppressWarnings(grDevices::cairo_pdf(f)); grDevices::dev.off(); TRUE },
                      error = function(e) FALSE, warning = function(w) FALSE)
if (!.cairo_ok) {
  while (grDevices::dev.cur() > 1) grDevices::dev.off()
  cairo_pdf <- function(filename = "Rplot%03d.pdf", width = 7, height = 7, ...) grDevices::pdf(file = filename, width = width, height = height)
}
