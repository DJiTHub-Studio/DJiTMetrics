csv0 <- function(f) utils::read.csv(system.file(f, package = "DJiTMetrics"), encoding = "UTF-8")
wb_countries <- function() csv0("countries.csv")
wb_indicators <- function() csv0("indicators.csv")
WB_GROUPS <- list(
  "ECOWAS" = c("BEN", "CPV", "CIV", "GMB", "GHA", "GIN", "GNB", "LBR", "NGA", "SEN", "SLE", "TGO"),
  "SADC" = c("AGO", "BWA", "COM", "COD", "SWZ", "LSO", "MDG", "MWI", "MUS", "MOZ", "NAM", "SYC",
    "ZAF", "TZA", "ZMB", "ZWE"),
  "All African countries" = c("DZA", "AGO", "BEN", "BWA", "BFA", "BDI", "CPV", "CMR", "CAF", "TCD",
    "COM", "COD", "COG", "CIV", "DJI", "EGY", "GNQ", "ERI", "SWZ", "ETH", "GAB", "GMB", "GHA",
    "GIN", "GNB", "KEN", "LSO", "LBR", "LBY", "MDG", "MWI", "MLI", "MRT", "MUS", "MAR", "MOZ",
    "NAM", "NER", "NGA", "RWA", "STP", "SEN", "SYC", "SLE", "SOM", "ZAF", "SSD", "SDN", "TZA",
    "TGO", "TUN", "UGA", "ZMB", "ZWE"),
  "African oil exporters" = c("DZA", "AGO", "TCD", "COG", "EGY", "GNQ", "GAB", "GHA", "LBY", "NGA",
    "SSD"),
  "BRICS (first five members)" = c("BRA", "RUS", "IND", "CHN", "ZAF"),
  "G7" = c("CAN", "FRA", "DEU", "ITA", "JPN", "GBR", "USA"))

wb_get <- function(iso, ind, from, to, base) {
  out <- list()
  page <- 1
  repeat {
    u <- sprintf("%s/country/%s/indicator/%s?format=json&per_page=5000&date=%d:%d&page=%d", base,
      paste(iso, collapse = ";"), utils::URLencode(ind, TRUE), from, to, page)
    j <- NULL
    for (try in 1:2) {
      j <- tryCatch(
        {
          con <- url(u, encoding = "UTF-8")
          t <- paste(readLines(con, warn = FALSE), collapse = "")
          close(con)
          jsonlite::fromJSON(t, simplifyVector = FALSE)
        },
        error = function(e) NULL)
      if (!is.null(j)) break
    }
    if (is.null(j)) stop2(
      "The World Bank website could not be reached. Check your internet connection and try again.")
    if (!is.null(j[[1]]$message)) return(list(error = j[[1]]$message[[1]]$value))
    if (length(j) < 2 || is.null(j[[2]])) break
    out <- c(out, j[[2]])
    if (page >= j[[1]]$pages) break
    page <- page + 1
  }
  if (!length(out)) return(list(error = "No data were returned."))
  g <- function(f) vapply(out,
    function(r) {
      v <- f(r)
      if (is.null(v)) NA_character_ else as.character(v)
    },
    "")
  list(
    data = data.frame(country = g(function(r) r$country$value),
      year = as.integer(g(function(r) r$date)), value = as.numeric(g(function(r) r$value))),
    label = out[[1]]$indicator$value)
}

#' Download World Bank indicators
#' @param countries Country codes, such as "NGA".
#' @param indicators Indicator codes, such as "NY.GDP.MKTP.KD".
#' @param from First year.
#' @param to Last year.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' if (interactive()) cm_worldbank("NGA", "NY.GDP.MKTP.KD", 2000, 2020)
#' @export
cm_worldbank <- function(countries, indicators, from = 1990,
  to = as.integer(format(Sys.Date(), "%Y")) - 1L) {
  if (!length(countries) || !length(indicators)) stop2(
    "Choose at least one country and one indicator.")
  from <- as.integer(from)
  to <- as.integer(to)
  if (is.na(from) || is.na(to) || from < 1960 || to <= from) stop2(
    "Choose a start year from 1960 and a later end year.")
  if (length(indicators) > 20) stop2("Please download at most 20 indicators at a time.")
  countries <- toupper(countries)
  indicators <- trimws(indicators)
  base <- getOption("DJiTMetrics.worldbank", "https://api.worldbank.org/v2")
  I <- wb_indicators()
  D <- NULL
  note <- lab <- character()
  for (i in indicators) {
    r <- list(country = character())
    parts <- split(countries, (seq_along(countries) - 1) %/% 50)
    L <- lapply(parts, wb_get, ind = i, from = from, to = to, base = base)
    er <- Filter(function(z) !is.null(z$error), L)
    if (length(er)) {
      note <- c(note,
        paste0("Warning: ", i, " was skipped. The World Bank replied: ", er[[1]]$error))
      next
    }
    d <- do.call(rbind, lapply(L, `[[`, "data"))
    nm <- if (i %in% I$code) I$name[I$code == i] else clean_names(i)
    d <- d[!duplicated(d[1:2]),]
    if (all(is.na(d$value))) {
      note <- c(note,
        paste0("Warning: ", nm, " has no data for these countries and years, so it was skipped."))
      next
    }
    names(d)[3] <- nm
    lab <- c(lab, paste0(nm, " = ", L[[1]]$label, " (", i, ")"))
    D <- if (is.null(D)) d else merge(D, d, by = c("country", "year"), all = TRUE)
  }
  if (is.null(D)) stop2("Nothing could be downloaded. ", sub("^Warning: ", "", note[1]))
  names(D)[1:2] <- c("Country", "Year")
  D <- D[order(D$Country, D$Year),]
  rownames(D) <- NULL
  x <- new_cm(D)
  x <- add_note(x, "Downloaded from the World Bank on ", format(Sys.Date(), "%d %B %Y"), ": ",
    paste(lab, collapse = "; "), ".")
  for (n in note) x <- add_note(x, n)
  if (length(unique(D$Country)) > 1) return(cm_set_time(x, "Year", "Country"))
  u <- D$Country[1]
  x$data$Country <- x$flags$Country <- NULL
  cm_set_time(add_note(x, "Country: ", u, "."), "Year")
}
