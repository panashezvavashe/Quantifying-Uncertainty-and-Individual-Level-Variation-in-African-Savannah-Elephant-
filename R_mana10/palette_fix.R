### Colour palettes for 10 herds ###

# The course scripts colour elephants with ColorBrewer palettes that have only 8 (Dark2, Set2) or
# 9 (Set1) colours. With 10 herds, ggplot gives the extra herd(s) NA = a faint grey that is
# practically invisible (e.g. ID 4560 in the Session 1 maps).
# These versions of scale_color_brewer()/scale_fill_brewer() keep the original colours for the first
# 8-9 groups and add clearly distinct colours after that. Set1's pale yellow is replaced by gold so
# it is visible on light map backgrounds. Sequential/diverging palettes are passed through unchanged.

.qual_max <- c(Set1 = 9, Set2 = 8, Set3 = 12, Dark2 = 8, Paired = 12, Accent = 8, Pastel1 = 9, Pastel2 = 8)

.ext_cols <- function(palette) {
  base <- RColorBrewer::brewer.pal(.qual_max[[palette]], palette)
  base[base == "#FFFF33"] <- "#D4A017"  #Set1 yellow -> gold (visible on maps)
  extra <- c("#000000", "#17BECF", "#8B0000", "#000080", "#BCBD22", "#FF1493",
             "#2F4F4F", "#8B4513", "#00FF7F", "#4B0082", "#FF8C00", "#008080")
  unique(c(base, extra, grDevices::hcl.colors(60, "Dynamic")))
}

.brewer_or_ext <- function(fallback, ..., type = "seq", palette = 1, direction = 1, aesthetics) {
  if (is.character(palette) && palette %in% names(.qual_max)) {
    cols <- .ext_cols(palette)
    if (direction == -1) cols <- rev(cols[seq_len(.qual_max[[palette]])])
    args <- list(..., values = cols, aesthetics = aesthetics)
    if (!"guide" %in% names(args))  #thicker, opaque legend keys (thin map lines made every key look grey)
      args$guide <- ggplot2::guide_legend(override.aes = list(linewidth = 1.5, alpha = 1))
    do.call(ggplot2::scale_colour_manual, args)
  } else {
    fallback(..., type = type, palette = palette, direction = direction, aesthetics = aesthetics)
  }
}

scale_color_brewer <- function(..., type = "seq", palette = 1, direction = 1, aesthetics = "colour")
  .brewer_or_ext(ggplot2::scale_colour_brewer, ..., type = type, palette = palette,
                 direction = direction, aesthetics = aesthetics)
scale_colour_brewer <- scale_color_brewer
scale_fill_brewer <- function(..., type = "seq", palette = 1, direction = 1, aesthetics = "fill")
  .brewer_or_ext(ggplot2::scale_fill_brewer, ..., type = type, palette = palette,
                 direction = direction, aesthetics = aesthetics)
