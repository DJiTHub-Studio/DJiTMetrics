# ---------------------------------------------------------------------------
# The data object: a data frame plus its time index, a record of which cells
# were estimated rather than observed, and a plain-language history.
# flags: 0 observed, 1 interpolated, 2 extrapolated, 3 outlier adjusted,
#        4 converted from a lower frequency
# ---------------------------------------------------------------------------
FLAG_NAMES <- c("0" = "Observed", "1" = "Interpolated", "2" = "Extrapolated",
  "3" = "Outlier adjusted", "4" = "Converted from lower frequency")
FREQ_NAMES <- c("1" = "annual", "4" = "quarterly", "12" = "monthly")

# Results are reproducible, but the user's own random numbers are left untouched
fixed_seed <- function(seed = 123, env = parent.frame()) {
  old <- if (exists(".Random.seed", globalenv(), inherits = FALSE)) get(".Random.seed", globalenv())
  back <- function() if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else
    assign(".Random.seed", old, globalenv())
  do.call(on.exit, list(as.call(list(back)), add = TRUE), envir = env)
  set.seed(seed)
}
stop2 <- function(...) stop(paste0(...), call. = FALSE)

new_cm <- function(df, notes = character()) {
  structure(
    list(data = df, time = NULL, pid = NULL, ent = NULL, freq = 1L, dated = FALSE,
      idx = seq_len(nrow(df)),
      flags = as.data.frame(matrix(0L, nrow(df), ncol(df), dimnames = list(NULL, names(df)))),
      notes = notes),
    class = "cm_data")
}
add_note <- function(x, ...) {
  x$notes <- c(x$notes, paste0(...))
  x
}

#' @export
print.cm_data <- function(x, ...) {
  cat(sprintf("<DJiTMetrics data: %d rows, %d variables, %s>\n", nrow(x$data), ncol(x$data),
    if (x$dated) FREQ_NAMES[[as.character(x$freq)]] else "undated"))
  print(utils::head(x$data))
  invisible(x)
}

#' @export
as.data.frame.cm_data <- function(x, ...) x$data

period_label <- function(idx, freq) {
  if (!length(idx)) return(character())
  if (freq == 1) return(as.character(idx))
  yr <- idx %/% freq
  p <- idx %% freq + 1
  if (freq == 4) paste0(yr, "Q", p) else sprintf("%dM%02d", as.integer(yr), as.integer(p))
}
labels_of <- function(x) if (x$dated) period_label(x$idx, x$freq) else if (!is.null(x$time)) as.character(
  x$data[[x$time]]) else as.character(x$idx)
time_num <- function(x) if (x$dated) x$idx / x$freq else x$idx
num_vars <- function(x) {
  v <- names(x$data)[vapply(x$data, is.numeric, TRUE)]
  setdiff(v, c(x$time, x$pid))
}
need_num <- function(x, vars) {
  if (!length(vars)) stop2("Choose at least one variable.")
  bad <- setdiff(vars, names(x$data))
  if (length(bad)) stop2("Not found in the data: ", paste(bad, collapse = ", "), ".")
  bad <- setdiff(vars, num_vars(x))
  if (length(bad)) stop2(paste(bad, collapse = ", "),
    " is stored as text. Convert it to numbers first (tab 2).")
}
# replace one variable, or add it under a new name
put_var <- function(x, name, value, flag) {
  x$data[[name]] <- value
  x$flags[[name]] <- as.integer(flag)
  x
}
subset_rows <- function(x, keep) {
  x$data <- x$data[keep, , drop = FALSE]
  rownames(x$data) <- NULL
  x$flags <- x$flags[keep, , drop = FALSE]
  rownames(x$flags) <- NULL
  x$idx <- x$idx[keep]
  if (!is.null(x$ent)) x$ent <- x$ent[keep]
  x
}
# --- panel helpers: rows are sorted by unit then period, and every unit has the same periods
is_panel <- function(x) !is.null(x$pid)
units_of <- function(x) unique(x$ent)
n_periods <- function(x) length(unique(x$idx))
period_labels <- function(x) if (is_panel(x)) labels_of(x)[x$ent == x$ent[1]] else labels_of(x)
one_unit <- function(x, u) {
  z <- subset_rows(x, which(x$ent == u))
  z$pid <- z$ent <- z$bands <- NULL
  z$data <- z$data[, setdiff(names(z$data), x$pid), drop = FALSE]
  z$flags <- z$flags[, names(z$data), drop = FALSE]
  z$notes <- character()
  z
}
as_wide <- function(x, v) {
  m <- matrix(x$data[[v]], nrow = n_periods(x))
  dimnames(m) <- list(period_labels(x), units_of(x))
  m
}
# Apply a single-series step to every unit and put the panel back together.
# base: variable whose values are carried over for units where nothing had to change
per_unit <- function(x, f, base = NULL) {
  us <- units_of(x)
  err <- character()
  L <- lapply(us, function(u) {
    z <- one_unit(x, u)
    tryCatch(f(z), error = function(e) {
      err[[u]] <<- conditionMessage(e)
      z
    })
  })
  if (length(err) == length(us)) stop2(err[1])
  cols <- unique(unlist(lapply(L, function(z) names(z$data))))
  n <- nrow(L[[1]]$data)
  fix <- function(z, what) {
    d <- z[[what]]
    for (cc in setdiff(cols, names(d))) d[[cc]] <- if (!is.null(base)) d[[base]] else if (
      what == "flags") rep(0L, nrow(d)) else NA_real_
    d[, cols, drop = FALSE]
  }
  y <- x
  y$data <- do.call(rbind, lapply(L, fix, "data"))
  y$flags <- do.call(rbind, lapply(L, fix, "flags"))
  y$ent <- rep(us, vapply(L, function(z) nrow(z$data), 1L))
  y$idx <- unlist(lapply(L, `[[`, "idx"))
  y$time <- L[[1]]$time
  y$freq <- L[[1]]$freq
  y$dated <- L[[1]]$dated
  y$data <- cbind(setNames(data.frame(y$ent), x$pid), y$data)
  y$flags <- cbind(setNames(data.frame(rep(0L, length(y$ent))), x$pid), y$flags)
  rownames(y$data) <- rownames(y$flags) <- NULL
  bd <- Filter(length, setNames(lapply(L, `[[`, "bands"), us))
  y$bands <- NULL
  if (length(bd)) {
    off <- setNames((seq_along(us) - 1) * n, us)
    for (u in names(bd)) for (v in names(bd[[u]])) {
      b <- bd[[u]][[v]]
      b$row <- b$row + off[[u]]
      y$bands[[v]] <- rbind(y$bands[[v]], cbind(Unit = u, b))
    }
  }
  nt <- lapply(L, `[[`, "notes")
  a <- data.frame(u = rep(us, lengths(nt)), m = as.character(unlist(nt)))
  if (length(err)) a <- rbind(a, data.frame(u = names(err), m = paste0("Not changed: ", err)))
  for (m in unique(a$m)) {
    w <- a$u[a$m == m]
    W <- grepl("^Warning: ", m)
    y <- add_note(y, if (W) "Warning: ",
      if (length(w) == length(us)) "All units" else paste(w, collapse = ", "), ": ",
      sub("^Warning: ", "", m))
  }
  y
}
new_name <- function(x, base) make.unique(c(names(x$data), base), sep = "_")[ncol(x$data) + 1]

MISSING_CODES <- c("", "na", "n/a", "#n/a", "nan", "null", "..", "...", "-", "--", ".")

parse_number <- function(s, decimal = ".") {
  s <- trimws(as.character(s))
  s[is.na(s)] <- ""
  miss <- tolower(s) %in% MISSING_CODES
  t <- gsub("[$\u20ac\u00a3\u20a6%[:space:]\u00a0]", "", s)
  t <- sub("^\\((.*)\\)$", "-\\1", t)
  if (decimal == ",") t <- chartr(".,", ",.", t)
  plain <- grepl("^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$", t)
  thou <- grepl("^[-+]?[0-9]{1,3}(,[0-9]{3})+(\\.[0-9]*)?$", t)
  out <- rep(NA_real_, length(s))
  ok <- (plain | thou) & !miss
  out[ok] <- as.numeric(gsub(",", "", t[ok]))
  list(value = out, failed = !ok & !miss)
}

clean_names <- function(n) {
  n <- trimws(as.character(n))
  n[is.na(n) | n == ""] <- "var"
  n <- gsub("%", "pct", n, fixed = TRUE)
  n <- gsub("[^A-Za-z0-9]+", "_", iconv(n, to = "ASCII//TRANSLIT", sub = ""))
  n <- gsub("^_+|_+$", "", n)
  n[n == ""] <- "var"
  make.unique(make.names(n), sep = "_")
}

#' Import a CSV or Excel file
#' @param file Path of an Excel, CSV, Stata, SPSS or SAS file.
#' @param sheet Sheet number, for Excel files.
#' @param name Name shown for the data.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' f <- tempfile(fileext = ".csv")
#' write.csv(data.frame(Year = 2001:2010, Sales = 1:10), f, row.names = FALSE)
#' cm_set_time(cm_import(f), "Year")
#' @export
cm_import <- function(file, sheet = 1, name = basename(file)) {
  ext <- tolower(tools::file_ext(name))
  labels <- NULL
  if (ext %in% c("xls", "xlsx")) {
    df <- as.data.frame(readxl::read_excel(file, sheet = sheet, .name_repair = "minimal"))
  } else if (ext %in% c("csv", "txt", "tsv")) {
    first <- readLines(file, n = 1, warn = FALSE)
    cnt <- vapply(c(",", ";", "\t"),
      function(s) lengths(regmatches(first, gregexpr(s, first, fixed = TRUE))), 1L)
    df <- utils::read.table(file, sep = names(cnt)[which.max(cnt)], header = TRUE, quote = "\"",
      comment.char = "", check.names = FALSE, colClasses = "character", na.strings = character(),
      fill = TRUE, fileEncoding = "UTF-8-BOM")
  } else if (ext %in% c("dta", "sav", "zsav", "por", "sas7bdat")) {
    need_pkg("haven", "Stata, SPSS and SAS files")
    df <- tryCatch(
      as.data.frame(switch(ext, dta = haven::read_dta(file), por = haven::read_por(file),
        sas7bdat = haven::read_sas(file), haven::read_sav(file))),
      error = function(e) stop2("This file could not be read: ", conditionMessage(e)))
    if (!nrow(df) || !ncol(df)) stop2("This file has no data in it.")
    nm <- clean_names(names(df))
    lab <- lapply(df, attr, "label")
    val <- lapply(df, attr, "labels")
    names(lab) <- names(val) <- nm
    for (j in seq_along(df)) df[[j]] <- plain_column(df[[j]])
    labels <- list(var = Filter(function(z) is.character(z) && nzchar(z), lab),
      val = Filter(function(z) is.numeric(z) && length(z), val))
  } else stop2(
    "Please choose an Excel (.xlsx, .xls), CSV, Stata (.dta), SPSS (.sav) or SAS (.sas7bdat) file.")
  if (!nrow(df) || !ncol(df)) stop2("This file has no data in it.")
  old <- names(df)
  names(df) <- clean_names(old)
  df <- df[, vapply(df, function(v) !all(is.na(v) | trimws(as.character(v)) == ""), TRUE),
    drop = FALSE]
  df <- df[apply(df, 1, function(r) !all(is.na(r) | trimws(r) == "")), , drop = FALSE]
  rownames(df) <- NULL
  # Only convert automatically when the column is already unambiguous numbers
  for (v in names(df)) if (is.character(df[[v]])) {
    s <- trimws(df[[v]])
    s[is.na(s) | s == "NA"] <- ""
    if (all(s == "" | grepl("^[-+]?([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][-+]?[0-9]+)?$", s))) df[[v]] <-
      as.numeric(replace(s, s == "", NA))
  } else if (is.logical(df[[v]])) df[[v]] <- as.numeric(df[[v]])
  x <- new_cm(df)
  if (!is.null(labels)) x$labels <- list(var = labels$var[names(labels$var) %in% names(df)],
    val = labels$val[names(labels$val) %in% names(df)])
  add_note(x, "Imported ", name, ": ", nrow(df), " rows and ", ncol(df), " columns.",
    if (length(x$labels$val)) paste0(
      " Codes with names were kept as numbers; the names are used in tables."))
}
# display format of a Stata column, such as "%tq"; haven 2.6 and later keep it behind meta()
stata_format <- function(z) {
  f <- attr(z, "format.stata", exact = TRUE)
  if (is.null(f) && "meta" %in% getNamespaceExports("haven")) f <- tryCatch(
    attr(getExportedValue("haven", "meta")(z), "format", exact = TRUE), error = function(e) NULL)
  if (is.character(f)) f else NULL
}
# Stata, SPSS and SAS columns as plain numbers, text or dates
plain_column <- function(z) {
  f <- stata_format(z)
  if (inherits(z, c("Date", "POSIXct", "difftime"))) return(
    if (inherits(z, "difftime")) as.numeric(z) else format(as.Date(z)))
  if (is.character(z)) {
    z <- as.character(z)
    attributes(z) <- NULL
    return(z)
  }
  z <- as.numeric(unclass(haven::zap_labels(haven::zap_missing(z))))
  if (length(f) && grepl("^%-?tq", f)) z <- ifelse(is.na(z), NA,
    paste0(1960 + z %/% 4, "Q", z %% 4 + 1))
  if (length(f) && grepl("^%-?tm", f)) z <- ifelse(is.na(z), NA,
    sprintf("%d-%02d", as.integer(1960 + z %/% 12), as.integer(z %% 12 + 1)))
  z
}
value_names <- function(x, var, codes) {
  l <- x$labels$val[[var]]
  if (is.null(l)) return(as.character(codes))
  i <- match(suppressWarnings(as.numeric(codes)), l)
  ifelse(is.na(i), as.character(codes), names(l)[i])
}

# data sets of published papers, read from the package ConnectednessApproach when needed
PAPER_DATA <- list(dy2012 = "Diebold and Yilmaz (2012)", dy2009 = "Diebold and Yilmaz (2009)",
  cgs2021 = "Chatziantoniou, Gabauer and Stenfors (2021)",
  cgg2022 = "Chatziantoniou, Gabauer and Gupta (2023)",
  bgu2021 = "Balcilar, Gabauer and Umar (2021)", lw2021 = "Lastrapes and Wiesen (2021)",
  g2020 = "Gabauer (2020)")

#' Built-in example data
#' @param which Which data set to open.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' x <- cm_example("denmark")
#' x
#' @export
cm_example <- function(which = c("practice", "denmark", "investment", "employment", "stocks",
  "policy", "scholarship", "birthweight", names(PAPER_DATA))) {
  which <- match.arg(which)
  if (which %in% names(PAPER_DATA)) {
    need_pkg(OPTIONAL$Connectedness, "This example")
    e <- new.env()
    utils::data(list = which, package = "ConnectednessApproach", envir = e)
    z <- e[[which]]
    return(add_note(new_cm(data.frame(Date = as.character(stats::time(z)),
      as.data.frame(unclass(z)), row.names = NULL, check.names = FALSE)),
      "Loaded the data of ", PAPER_DATA[[which]], ", from the package ConnectednessApproach."))
  }
  if (which == "investment") {
    e <- new.env()
    utils::data("Grunfeld", package = "plm", envir = e)
    d <- e$Grunfeld
    d <- data.frame(Firm = paste("Firm", d$firm), Year = d$year, Investment = d$inv,
      Value = d$value, Capital = d$capital)
    return(add_note(new_cm(d), "Loaded the Grunfeld investment panel: 10 US firms, 1935 to 1954."))
  }
  if (which == "employment") {
    e <- new.env()
    utils::data("EmplUK", package = "plm", envir = e)
    d <- e$EmplUK
    d <- data.frame(Firm = paste("Firm", d$firm), Year = d$year, Employment = d$emp, Wage = d$wage,
      Capital = d$capital, Output = d$output)
    return(add_note(new_cm(d),
      "Loaded the Arellano and Bond (1991) employment panel: 140 UK firms, 1976 to 1984."))
  }
  if (which %in% c("policy", "scholarship")) {
    if (exists(".Random.seed", globalenv())) {
      old <- get(".Random.seed", globalenv())
      on.exit(assign(".Random.seed", old, globalenv()))
    }
    set.seed(2026)
    if (which == "policy") {
      n <- 40
      yr <- 2001:2016
      st <- rep(c(2007, 2010, 2013, Inf), c(10, 8, 6, 16))
      d <- expand.grid(Year = yr, i = 1:n)
      a <- stats::rnorm(n, 50, 6)
      tr <- cumsum(stats::rnorm(length(yr), .6, .5))
      d$Income <- round(20 + a[d$i] / 5 + .4 * (d$Year - 2001) + stats::rnorm(nrow(d), 0, 1), 2)
      e <- d$Year - st[d$i]
      d$Policy <- as.numeric(e >= 0)
      d$Enrolment <- round(
        a[d$i] + tr[d$Year - 2000] + .3 * d$Income + ifelse(e >= 0, 1.5 + .5 * pmin(e, 5), 0) +
          stats::rnorm(nrow(d), 0, 1.1),
        2)
      d <- data.frame(State = sprintf("State %02d", d$i),
        d[c("Year", "Enrolment", "Policy", "Income")])
      return(add_note(new_cm(d),
        "Loaded simulated practice data, not real statistics: 40 states, 24 of which start a school policy in 2007, 2010 or 2013. The true effect starts at 1.5 and grows to 4."))
    }
    n <- 2400
    s <- round(pmin(pmax(stats::rnorm(n, 52, 14), 0), 100), 1)
    f <- round(stats::rnorm(n, 40, 10), 1)
    a <- as.numeric(s >= 60)
    g <- as.numeric(stats::runif(n) < ifelse(a == 1, .85, .08))
    return(add_note(
      new_cm(data.frame(Entrance_score = s, Received_scholarship = g, Family_income = f,
        First_year_grade = round(30 + .35 * s + .1 * f + 6 * g + stats::rnorm(n, 0, 6), 1))),
      "Loaded simulated practice data, not real statistics: 2,400 students. A scholarship is offered from an entrance score of 60. Its true effect on the grade is 6."))
  }
  if (which == "birthweight") {
    d <- MASS::birthwt
    r <- new_cm(data.frame(Low_weight = d$low, Weight_g = d$bwt, Mother_age = d$age,
      Mother_weight = d$lwt, Smokes = d$smoke, Hypertension = d$ht, Irritability = d$ui,
      Earlier_preterm = pmin(d$ptl, 1), Doctor_visits = pmin(d$ftv, 3),
      Race = c("White", "Black", "Other")[d$race]))
    return(add_note(r,
      "Loaded the birth weight survey: 189 mothers in a US hospital, 1986 (Hosmer and Lemeshow, 1989). Low_weight is 1 for babies under 2.5 kg. Race is the group recorded in the original study."))
  }
  if (which == "stocks") {
    d <- datasets::EuStockMarkets
    r <- apply(d, 2, function(z) 100 * diff(log(z)))
    return(add_note(new_cm(data.frame(Day = seq_len(nrow(r)), r)),
      "Loaded daily returns (%) of four European stock indices, 1991 to 1998."))
  }
  if (which == "practice") {
    x <- cm_import(system.file("examples", "practice_data.csv", package = "DJiTMetrics"))
    return(add_note(x, "This is simulated practice data, not real statistics."))
  }
  d <- ARDL::denmark
  tt <- as.numeric(stats::time(d))
  df <- data.frame(Quarter = paste0(floor(tt + 1e-6), "Q", round((tt %% 1) * 4) %% 4 + 1),
    as.data.frame(d), row.names = NULL)
  add_note(new_cm(df),
    "Loaded the Danish money demand data (Johansen and Juselius, 1990), 1974Q1 to 1987Q3.")
}

guess_time <- function(df) {
  n <- names(df)
  hit <- grep("^(year|years|day|date|time|period|quarter|month|yr|observation_date)$", n,
    ignore.case = TRUE)
  if (length(hit)) return(n[hit[1]])
  for (v in n) if (is.numeric(df[[v]]) && !anyNA(df[[v]]) && all(
    df[[v]] >= 1700 & df[[v]] <= 2200 & df[[v]] %% 1 == 0) && !anyDuplicated(df[[v]])) return(v)
  ""
}

parse_dates <- function(s) {
  regular <- NULL
  for (f in c("%Y-%m-%d", "%Y/%m/%d", "%d/%m/%Y", "%m/%d/%Y", "%d-%m-%Y", "%m-%d-%Y", "%d %b %Y",
    "%b %d, %Y", "%d %B %Y")) {
    d <- as.Date(s, format = f)
    if (!anyNA(d) && all(format(d, "%Y") >= "1700")) {
      g <- diff(sort(as.numeric(d)))
      spread <- if (length(g)) stats::mad(g) + (max(g) - min(g)) / 1e4 else 0
      # 01/02/1990 is ambiguous: prefer the reading that gives monthly or longer steps
      if (length(g) && stats::median(g) < 28) spread <- spread + 100
      if (is.null(regular) || spread < regular$s) regular <- list(d = d, s = spread)
    }
  }
  # two-digit years and other styles only when nothing else fits
  if (is.null(regular)) for (f in c("%d.%m.%Y", "%d-%b-%Y", "%d-%b-%y", "%d %b %y", "%d.%m.%y", "%d/%m/%y",
    "%m/%d/%y", "%d-%m-%y", "%b %d %Y")) {
    d <- as.Date(s, format = f)
    if (anyNA(d) || any(format(d, "%Y") < "1700")) next
    g <- diff(sort(as.numeric(d)))
    spread <- if (length(g)) stats::mad(g) + (max(g) - min(g)) / 1e4 else 0
    if (is.null(regular) || spread < regular$s) regular <- list(d = d, s = spread)
  }
  regular$d
}

parse_time <- function(v) {
  if (inherits(v, "POSIXt")) v <- as.Date(v)
  if (is.numeric(v) && !inherits(v, "Date")) {
    if (anyNA(v)) stop2("The time column has empty cells.")
    if (all(v %% 1 == 0) && all(v >= 1000 & v <= 3000)) return(list(freq = 1L, idx = as.integer(v)))
    if (all(v %% 1 == 0) && all(v >= 100001 & v <= 300012) && all(v %% 100 %in% 1:12))
    return(list(freq = 12L, idx = as.integer(v %/% 100 * 12 + v %% 100 - 1)))
    if (all(v >= 1000 & v <= 3000) && all(abs(v * 4 - round(v * 4)) < 1e-6)) return(
      list(freq = 4L, idx = as.integer(round(v * 4))))
    return(NULL)
  }
  if (!inherits(v, "Date")) {
    s <- toupper(trimws(as.character(v)))
    if (anyNA(s) || any(s == "")) stop2("The time column has empty cells.")
    if (all(grepl("^[0-9]{4}$", s))) return(list(freq = 1L, idx = as.integer(s)))
    q1 <- "^([0-9]{4})[ :/.-]*Q([1-4])$"
    q2 <- "^Q([1-4])[ :/.-]*([0-9]{4})$"
    if (all(grepl(q1, s))) return(
      list(freq = 4L, idx = as.integer(sub(q1, "\\1", s)) * 4L + as.integer(sub(q1, "\\2", s)) - 1L))
    if (all(grepl(q2, s))) return(
      list(freq = 4L, idx = as.integer(sub(q2, "\\2", s)) * 4L + as.integer(sub(q2, "\\1", s)) - 1L))
    m1 <- "^([0-9]{4})[ :/.-]*M?(0?[1-9]|1[0-2])$"
    if (all(grepl(m1, s))) return(list(freq = 12L,
      idx = as.integer(sub(m1, "\\1", s)) * 12L + as.integer(sub(m1, "\\2", s)) - 1L))
    m2 <- "^([A-Z]{3})[A-Z]*[ :/.-]*([0-9]{4}|[0-9]{2})$"
    if (all(grepl(m2, s)) && all(sub(m2, "\\1", s) %in% toupper(month.abb))) {
      y <- as.integer(sub(m2, "\\2", s))
      y <- ifelse(y < 100, ifelse(y > 50, 1900L, 2000L) + y, y)
      return(list(freq = 12L,
        idx = as.integer(y * 12L + match(sub(m2, "\\1", s), toupper(month.abb)) - 1L)))
    }
    v <- parse_dates(trimws(as.character(v)))
    if (is.null(v)) return(NULL)
  }
  if (length(v) < 2) return(NULL)
  y <- as.integer(format(v, "%Y"))
  m <- as.integer(format(v, "%m"))
  gap <- stats::median(diff(sort(as.numeric(unique(v)))))
  if (gap > 350) list(freq = 1L, idx = y) else if (gap > 80 && gap < 100) list(freq = 4L,
    idx = y * 4L + (m - 1L) %/% 3L) else if (gap >= 28 && gap <= 31) list(freq = 12L,
      idx = y * 12L + m - 1L) else NULL
}

# full dates in a column, or NULL
day_dates <- function(v) {
  if (inherits(v, "POSIXt")) return(as.Date(v))
  if (inherits(v, "Date")) return(v)
  if (is.numeric(v)) {
    if (anyNA(v) || any(v %% 1 != 0) || any(v < 18000101 | v > 21001231)) return(NULL)
    d <- as.Date(sprintf("%.0f", v), "%Y%m%d")
    return(if (anyNA(d)) NULL else d)
  }
  d <- parse_dates(trimws(as.character(v)))
  if (is.null(d) || anyNA(d)) NULL else as.Date(d)
}
# dates of the periods when the data have full dates, or NULL
day_labels <- function(x) {
  if (x$dated || is.null(x$time)) return(NULL)
  l <- period_labels(x)
  if (all(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", l))) as.Date(l)
}

#' Tell DJiTMetrics which column holds the dates
#'
#' Sorts the data and inserts a blank row for any period missing from the file,
#' so that hidden gaps become visible.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param column Name of the time column.
#' @param id Name of the unit column, for panel data.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @examples
#' dk <- cm_set_time(cm_example("denmark"), "Quarter")
#' dk
#' @export
cm_set_time <- function(x, column, id = NULL) {
  if (!is.null(id) && nzchar(id)) return(set_panel(x, column, id))
  if (is_panel(x)) x$pid <- x$ent <- NULL
  if (!column %in% names(x$data)) stop2("Column ", column, " is not in the data.")
  p <- parse_time(x$data[[column]])
  if (is.null(p)) {
    x$time <- column
    x$dated <- FALSE
    x$freq <- 1L
    x$idx <- seq_len(nrow(x$data))
    d <- day_dates(x$data[[column]])
    if (!is.null(d)) {
      if (anyDuplicated(d)) stop2("Some dates appear more than once (for example ",
        format(d[duplicated(d)][1]), "). If you have several countries or firms, this is panel data. ",
        "Choose the country or firm column on tab 1 and set the time column again. ",
        "If the repeated rows are mistakes, remove duplicate rows on tab 2 and set the time column again.")
      o <- order(d)
      if (is.unsorted(d)) {
        x <- subset_rows(x, o)
        x$idx <- seq_along(o)
        x <- add_note(x, "Sorted the rows from the oldest to the newest date.")
      }
      d <- d[o]
      x$data[[column]] <- format(d)
      gap <- stats::median(diff(as.numeric(d)))
      return(add_note(x, "Time column: ", column, " (", if (gap < 5) "daily" else if (gap < 10)
        "weekly" else "irregular dates", ", ", format(d[1]), " to ", format(d[length(d)]),
        "). Rows are treated as evenly spaced, so weekends and holidays are skipped."))
    }
    return(add_note(x, "The dates in ", column,
      " are not annual, quarterly or monthly, so rows are treated as evenly spaced in file order."))
  }
  if (anyDuplicated(p$idx)) {
    d <- unique(period_label(p$idx[duplicated(p$idx)], p$freq))
    stop2("Some periods appear more than once (for example ", d[1],
      "). If you have several countries or firms, this is panel data. ",
      "Choose the country or firm column on tab 1 and set the time column again. ",
      "If the repeated rows are mistakes, remove duplicate rows on tab 2 and set the time column again.")
  }
  o <- order(p$idx)
  x <- subset_rows(x, o)
  idx <- p$idx[o]
  full <- seq(min(idx), max(idx))
  if (length(full) > 20 * length(idx) + 50) stop2(
    "The time column has very large jumps. Please check it for typing errors.")
  at <- match(full, idx)
  x$data <- x$data[at, , drop = FALSE]
  x$flags <- x$flags[at, , drop = FALSE]
  x$flags[is.na(x$flags)] <- 0L
  rownames(x$data) <- rownames(x$flags) <- NULL
  x$time <- column
  x$freq <- p$freq
  x$idx <- full
  x$dated <- TRUE
  x$data[[column]] <- if (p$freq == 1) full else period_label(full, p$freq)
  x$data <- x$data[, c(column, setdiff(names(x$data), column)), drop = FALSE]
  x$flags <- x$flags[, names(x$data), drop = FALSE]
  gone <- period_label(full[is.na(at)], p$freq)
  x <- add_note(x, "Time column: ", column, " (", FREQ_NAMES[[as.character(p$freq)]], ", ",
    period_label(full[1], p$freq), " to ", period_label(full[length(full)], p$freq), ").")
  if (length(gone)) x <- add_note(x, "Added ", length(gone),
    " blank row(s) for periods missing from the file: ",
    paste(utils::head(gone, 12), collapse = ", "), if (length(gone) > 12) " and others", ".")
  x
}

set_panel <- function(x, column, id) {
  for (cc in c(column, id)) if (!cc %in% names(x$data)) stop2("Column ", cc, " is not in the data.")
  if (column == id) stop2("The time column and the unit column must be different.")
  u <- trimws(as.character(x$data[[id]]))
  keep <- !is.na(u) & u != ""
  if (!all(keep)) {
    x <- subset_rows(x, keep)
    u <- u[keep]
    x <- add_note(x, "Removed ", sum(!keep), " row(s) with no name in ", id, ".")
  }
  if (length(unique(u)) < 2) stop2(id,
    " has only one value, so this is not a panel. Leave the unit column empty.")
  tv <- x$data[[column]]
  p <- parse_time(tv)
  if (is.null(p)) {
    dd <- day_dates(tv)
    if (!is.null(dd)) tv <- x$data[[column]] <- format(dd)
    lv <- if (is.character(tv)) {
      d <- parse_dates(trimws(tv))
      if (is.null(d)) unique(tv) else unique(tv[order(d)])
    } else sort(unique(tv))
    p <- list(freq = 1L, idx = match(tv, lv))
    x$dated <- FALSE
  } else {
    x$dated <- TRUE
    lv <- NULL
  }
  k <- paste(u, p$idx, sep = "\r")
  if (anyDuplicated(k)) {
    i <- which(duplicated(k))[1]
    stop2(u[i], " has more than one row for ",
      if (is.null(lv)) period_label(p$idx[i], p$freq) else lv[p$idx[i]],
      ". Remove the repeated rows on tab 2, or check that you chose the right columns.")
  }
  us <- unique(u)
  full <- seq(min(p$idx), max(p$idx))
  g <- expand.grid(i = full, u = us, stringsAsFactors = FALSE)
  if (nrow(g) > 20 * length(k) + 500) stop2(
    "The time column has very large jumps. Please check it for typing errors.")
  at <- match(paste(g$u, g$i, sep = "\r"), k)
  oth <- setdiff(names(x$data), c(id, column))
  d <- x$data[at, oth, drop = FALSE]
  f <- x$flags[at, oth, drop = FALSE]
  f[is.na(f)] <- 0L
  head <- setNames(
    data.frame(g$u,
      if (is.null(lv)) { if (p$freq == 1) g$i else period_label(g$i, p$freq) } else lv[g$i]),
    c(id, column))
  x$data <- cbind(head, d)
  x$flags <- cbind(setNames(data.frame(0L, rep(0L, nrow(g))), c(id, column)), f)
  rownames(x$data) <- rownames(x$flags) <- NULL
  x$pid <- id
  x$ent <- g$u
  x$time <- column
  x$freq <- p$freq
  x$idx <- as.integer(g$i)
  x$bands <- NULL
  l <- period_labels(x)
  x <- add_note(x, "Panel data: ", length(us), " units (", id, ") and ", length(l), " periods (",
    l[1], " to ", l[length(l)], ").")
  if (anyNA(at)) x <- add_note(x, "The panel is unbalanced: added ", sum(is.na(at)),
    " blank row(s) for unit-periods missing from the file.")
  x
}

guess_id <- function(df, time) {
  n <- setdiff(names(df), time)
  hit <- grep(
    "^(country|countries|country_name|firm|company|state|bank|region|entity|unit|id|code|iso3?c?|sector|household|panel_id|name)$",
    n, ignore.case = TRUE)
  cand <- c(n[hit], n[!vapply(df[n], is.numeric, TRUE)])
  if (!time %in% names(df) || !anyDuplicated(df[[time]])) return("")
  for (v in cand) if (!anyDuplicated(paste(df[[v]], df[[time]])) && length(unique(df[[v]])) > 1) return(
    v)
  ""
}

#' Keep some countries or firms only
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param units Names of the units, such as countries.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_keep_units <- function(x, units) {
  if (!is_panel(x)) stop2("This step needs panel data.")
  bad <- setdiff(units, units_of(x))
  if (!length(units) || length(bad)) stop2("Choose units that are in the data.")
  gone <- setdiff(units_of(x), units)
  x <- subset_rows(x, x$ent %in% units)
  if (length(units) == 1) {
    x$data[[x$pid]] <- x$flags[[x$pid]] <- NULL
    x$pid <- x$ent <- NULL
    return(add_note(x, "Kept ", units, " only, so the data are now a single time series."))
  }
  add_note(x, "Dropped units: ", paste(gone, collapse = ", "), ".")
}

#' Turn a file with years across the columns into rows
#'
#' World Bank and IMF downloads often have one column per year.
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param unit Column with the units.
#' @param series Column with the names of the series, if any.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_years_to_rows <- function(x, unit = "", series = "") {
  n <- names(x$data)
  y <- grepl("^X?(1[6-9]|20|21)[0-9]{2}(_YR[0-9]{4})?$", n)
  if (sum(y) < 3) stop2("No year columns were found.")
  yr <- as.integer(sub("^X?([0-9]{4}).*", "\\1", n[y]))
  d <- x$data
  val <- unlist(lapply(d[y], function(v) if (is.numeric(v)) v else parse_number(v)$value),
    use.names = FALSE)
  r <- rep(seq_len(nrow(d)), sum(y))
  U <- if (nzchar(unit)) trimws(as.character(d[[unit]])) else rep("All", nrow(d))
  S <- if (nzchar(series)) trimws(as.character(d[[series]])) else rep("Value", nrow(d))
  ok <- !is.na(U) & U != "" & !is.na(S) & S != ""
  sl <- unique(S[ok])
  L <- data.frame(U = U[r], S = S[r], Y = rep(yr, each = nrow(d)), v = val)[ok[r],]
  if (anyDuplicated(L[1:3])) stop2(
    "Some unit, variable and year combinations appear more than once. Check the columns you chose.")
  g <- expand.grid(Y = sort(unique(yr)), U = unique(U[ok]), stringsAsFactors = FALSE)
  out <- data.frame(Unit = g$U, Year = g$Y)
  nm <- clean_names(sl)
  for (i in seq_along(sl)) {
    z <- L[L$S == sl[i],]
    out[[nm[i]]] <- z$v[match(paste(g$U, g$Y), paste(z$U, z$Y))]
  }
  if (nzchar(unit)) names(out)[1] <- unit else out$Unit <- NULL
  add_note(new_cm(out, x$notes), "Changed the layout from years in columns to years in rows: ",
    length(sl), " variable(s), ", length(unique(U[ok])), " unit(s), ", min(yr), " to ", max(yr),
    ".")
}
