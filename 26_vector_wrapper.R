# ============================================================
# 26_vector_wrapper.R
# 目的：拦截脚本中的 png/jpeg/tiff/ggsave/pheatmap 输出，改为矢量 PDF
# 用法：source("scripts/26_vector_wrapper.R"); source("scripts/xx.R")
# 输出目录：results/figures_vector/
# ============================================================
.libPaths(c("Rlibs", .libPaths()))
vec_dir <- "results/figures_vector"
dir.create(vec_dir, showWarnings = FALSE, recursive = TRUE)

.vpath <- function(f) {
  b <- basename(as.character(f))
  b <- sub("\\.(png|jpeg|jpg|tiff?)$", ".pdf", b, ignore.case = TRUE)
  file.path(vec_dir, b)
}
.vdev <- function(filename, width, height, units = c("px", "in", "cm", "mm"), pointsize = 12, bg = "white", res = NA, ...) {
  units <- match.arg(units)
  if (is.na(res) || is.null(res)) res <- 72
  w <- switch(units, px = width / res, `in` = width, cm = width / 2.54, mm = width / 25.4)
  h <- switch(units, px = height / res, `in` = height, cm = height / 2.54, mm = height / 25.4)
  grDevices::pdf(file = .vpath(filename), width = w, height = h,
                 pointsize = pointsize, bg = bg, onefile = FALSE, useDingbats = FALSE)
}
png <- function(filename = "Rplot%03d.png", width = 480, height = 480, units = "px",
                pointsize = 12, bg = "white", res = NA, ...) {
  .vdev(filename, width, height, units, pointsize, bg, res, ...)
}
jpeg <- function(filename = "Rplot%03d.jpeg", width = 480, height = 480, units = "px",
                 pointsize = 12, quality = 75, bg = "white", res = NA, ...) {
  .vdev(filename, width, height, units, pointsize, bg, res, ...)
}
tiff <- function(filename = "Rplot%03d.tiff", width = 480, height = 480, units = "px",
                 pointsize = 12, compression = c("none", "rle", "lzw", "jpeg", "zip"),
                 bg = "white", res = NA, ...) {
  .vdev(filename, width, height, units, pointsize, bg, res, ...)
}
ggsave <- function(filename, plot = ggplot2::last_plot(), device = NULL, path = NULL,
                   scale = 1, width = NA, height = NA,
                   units = c("in", "cm", "mm"), dpi = 300, limitsize = TRUE, bg = NULL, ...) {
  units <- match.arg(units)
  out <- .vpath(filename)
  ggplot2::ggsave(filename = out, plot = plot, device = grDevices::pdf,
                  scale = scale, width = width, height = height, units = units,
                  dpi = dpi, limitsize = limitsize, ...)
}
pheatmap <- function(..., filename = NA, width = NA, height = NA) {
  if (!is.na(filename)) filename <- .vpath(filename)
  pheatmap::pheatmap(..., filename = filename, width = width, height = height)
}
options(bitmapType = "cairo")
cat("[vector wrapper] outputs -> ", vec_dir, "\n", sep = "")
