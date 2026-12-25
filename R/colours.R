# Colour sets for lines and bars. The order was chosen so that neighbouring colours stay different
# for colour-blind readers.
PAL <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
PALETTES <- list(Vivid = PAL,
  "Journal (navy and green)" = c("#24579e", "#5b8c2a", "#7a5195", "#d98e04", "#c2577a", "#2f86b8", "#c0392b",
    "#1f9a8a"),
  "Colour-blind friendly" = c("#0072b2", "#d55e00", "#7a5aa6", "#8f5b00", "#cc79a7", "#e69f00", "#56b4e9",
    "#009e73"),
  "Energy (petrol and green)" = c("#007a9e", "#5e8c31", "#4f86c6", "#9b2c4d", "#e08e00", "#0f9480", "#6a4c93",
    "#c8553d"),
  "Earth (brown and plum)" = c("#99591a", "#7b4f8e", "#d0693a", "#3f6cb0", "#7d8c1f", "#a63d40", "#c08a1e",
    "#12856e"),
  "Jewel (purple and red)" = c("#5b3fa0", "#d1495b", "#c98a00", "#c2185b", "#1f77b4", "#4c8c2b", "#8e3b9e",
    "#0e8f7e"),
  "Greys, for print" = c("#1a1a1a", "#7a7a7a", "#b0b0b0", "#4d4d4d", "#969696", "#333333",
    "#c4c4c4", "#636363"))
# heatmaps from low to high: light to dark
HEAT <- list(Blue = c("#eef5fe", "#b6d5f8", "#6aabf1", "#257de0", "#1757ac", "#0e3d7e"),
  Green = c("#edf7ee", "#b9e0bd", "#76c081", "#35995a", "#13713d", "#074a26"),
  Teal = c("#e9f6f5", "#b0dedb", "#69bcb9", "#2a9593", "#0f6c6e", "#06474a"),
  Orange = c("#fff3e6", "#fdd2a5", "#f9a860", "#e87b26", "#b85510", "#7a3405"),
  Red = c("#fdefec", "#f8c4ba", "#ee8e80", "#d9534c", "#a92a2f", "#6e1420"),
  Purple = c("#f3effa", "#d3c5ec", "#ab94da", "#8262c0", "#5d3d98", "#3a2068"),
  Grey = c("#f4f4f4", "#d2d2d2", "#a6a6a6", "#777777", "#4a4a4a", "#1f1f1f"),
  "Viridis (yellow to purple)" = c("#fde725", "#7ad151", "#22a884", "#2a788e", "#414487", "#440154"),
  "Cividis (yellow to navy)" = c("#ffea46", "#cbba69", "#958f78", "#666970", "#31446b", "#00204d"))
# heatmaps from negative to positive: two colours with a neutral middle
DIVERGE <- list(
  "Blue to red" = c("#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f6b0b0", "#ec4647", "#8f1f20"),
  "Red to blue" = c("#8f1f20", "#ec4647", "#f6b0b0", "#efefef", "#9dc8f7", "#257de0", "#0e3d7e"),
  "Blue to orange" = c("#0b4f7d", "#2f86b8", "#a3cce3", "#efefef", "#f9cb9c", "#e08214", "#7f3b08"),
  "Purple to green" = c("#40004b", "#8b5aa3", "#cdb2d9", "#efefef", "#b3dcae", "#4a9e58", "#00441b"),
  "Brown to teal" = c("#543005", "#a9702a", "#e0c795", "#efefef", "#9fd6cd", "#2f918a", "#003c30"),
  "Red to green (not colour-blind safe)" = c("#7f1d1d", "#d9443f", "#f4b3ae", "#efefef", "#b0dcb4",
    "#2f9e55", "#0b5130"))
OWN <- "My own colours"
is_hex <- function(z) is.character(z) && length(z) > 0 && all(grepl("^#[0-9A-Fa-f]{6}$", z))
mix <- function(a, b, w) {
  q <- grDevices::col2rgb(a) * (1 - w) + grDevices::col2rgb(b) * w
  grDevices::rgb(q[1,], q[2,], q[3,], maxColorValue = 255)
}
# names of sets, or the user's own colours, as colour codes
pick_palette <- function(p) {
  if (is_hex(p)) return(rep_len(unique(c(p, setdiff(PAL, tolower(p)))), 8))
  if (identical(p, "Vivid (colour-blind checked)")) p <- "Vivid"
  if (length(p) != 1 || !p %in% names(PALETTES)) stop2("Unknown colours. Use one of: ",
    paste(names(PALETTES), collapse = "; "), ", or colour codes such as \"#1F4E8C\".")
  PALETTES[[p]]
}
pick_ramp <- function(p) {
  if (is_hex(p)) return(if (length(p) > 1) p else c(mix(p, "#ffffff", .92), mix(p, "#ffffff", .65),
    mix(p, "#ffffff", .35), p, mix(p, "#000000", .3), mix(p, "#000000", .55)))
  if (length(p) != 1 || !p %in% names(HEAT)) stop2("Unknown heatmap colours. Use one of: ",
    paste(names(HEAT), collapse = "; "), ", or a colour code such as \"#1F4E8C\".")
  HEAT[[p]]
}
pick_diverging <- function(p) {
  if (is_hex(p) && length(p) == 2) return(c(mix(p[1], "#000000", .4), p[1], mix(p[1], "#ffffff", .55), "#efefef",
    mix(p[2], "#ffffff", .55), p[2], mix(p[2], "#000000", .4)))
  if (length(p) != 1 || !p %in% names(DIVERGE)) stop2("Unknown colours for negative and positive. Use one of: ",
    paste(names(DIVERGE), collapse = "; "), ", or two colour codes.")
  DIVERGE[[p]]
}
ramp_fun <- function(cols) {
  f <- grDevices::colorRamp(cols, space = "Lab")
  function(x) {
    r <- rep(NA_character_, length(x))
    ok <- !is.na(x)
    if (any(ok)) r[ok] <- grDevices::rgb(f(pmin(1, pmax(0, x[ok]))), maxColorValue = 255)
    r
  }
}
# fill scales for heatmaps; the mark lets recolour() find them again
seq_scale <- function(name, ...) {
  s <- ggplot2::scale_fill_gradientn(name = name, colours = HEAT[[1]], na.value = "#e4e4e4", ...)
  s$cm_ramp <- "low"
  s
}
div_scale <- function(lim, name) {
  s <- ggplot2::scale_fill_gradientn(name = name, colours = DIVERGE[[1]], limits = c(-lim, lim),
    na.value = "#d0d0d0")
  s$cm_ramp <- "both"
  s
}
# change the colours of a finished chart
recolour <- function(g, palette = "Vivid", heat = "Blue", diverging = "Blue to red") {
  if (!inherits(g, "ggplot")) return(g)
  P <- pick_palette(palette)
  same <- identical(P, PAL)
  if (same && identical(heat, "Blue") && identical(diverging, "Blue to red")) return(g)
  L <- pick_ramp(heat)
  B <- pick_diverging(diverging)
  from <- c(PAL, "#1f3a5f", "#dceafb", "#e3eefc", "#b6d5f8", "#9dc8f7")
  to <- c(P, P[1], mix(P[1], "#ffffff", .84), mix(P[1], "#ffffff", .87), mix(P[1], "#ffffff", .66),
    mix(P[1], "#ffffff", .55))
  swap <- function(z) {
    if (same || !is.character(z)) return(z)
    k <- match(tolower(substr(z, 1, 7)), from)
    z[!is.na(k)] <- paste0(to[k[!is.na(k)]], substring(z[!is.na(k)], 8))
    z
  }
  h <- attr(g, "cm_height")
  g$layers <- lapply(g$layers, function(l) {
    a <- l$aes_params
    for (n in intersect(c("colour", "fill"), names(a))) a[[n]] <- swap(a[[n]])
    b <- l$geom_params
    for (n in grep("colour|fill", names(b), value = TRUE)) if (!is.null(b[[n]])) b[[n]] <- swap(b[[n]])
    ggplot2::ggproto(NULL, l, aes_params = a, geom_params = b)
  })
  sc <- g$scales$clone()
  sc$scales <- lapply(sc$scales, function(s) {
    if (!any(c("colour", "fill") %in% s$aesthetics)) return(s)
    m <- s$cm_ramp
    if (!is.null(m)) {
      n <- ggplot2::ggproto(NULL, s, palette = ramp_fun(if (m == "low") L else B))
      n$cm_ramp <- m
      return(n)
    }
    old <- s$palette
    if (!is.function(old)) return(s)
    ggplot2::ggproto(NULL, s, palette = function(...) {
      z <- old(...)
      z[] <- swap(z)
      z
    })
  })
  g$scales <- sc
  attr(g, "cm_height") <- h
  g
}
