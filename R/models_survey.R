# ---------------------------------------------------------------------------
# Models for survey data: linear, logit, probit, ordered and Tobit
# ---------------------------------------------------------------------------
CHOICE <- c("Logit (yes/no outcome)" = "logit", "Probit (yes/no outcome)" = "probit",
  "Ordered logit (ranked outcome)" = "ologit", "Ordered probit (ranked outcome)" = "oprobit",
  "Tobit (many values at a limit)" = "tobit", "Linear regression" = "linear")
# sum of outer products of scores, by cluster if there is one, with the usual small-sample factor
meat_of <- function(S, g) {
  if (is.null(g)) crossprod(S) * nrow(S) / (nrow(S) - 1) else {
    A <- rowsum(S, as.character(g))
    crossprod(A) * nrow(A) / (nrow(A) - 1)
  }
}
auc_of <- function(y, p) {
  r <- rank(p)
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' Regression for survey data: logit, probit, ordered, Tobit and linear models
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param y Name of the dependent variable.
#' @param xvars Names of the explanatory variables.
#' @param model Model to estimate. The first choice is the default.
#' @param categories Variables whose values are groups; each group is compared with the first one.
#' @param cluster Name of the variable that defines clusters.
#' @param se Type of standard errors.
#' @param limit Lower limit, for the Tobit model.
#' @param skip_extrapolated Leave out extrapolated values? Interpolated values are always kept.
#' @return A \code{cm_result} object: a list with the tables, a plot, plain-language text,
#'   warnings, the settings used and the raw estimates (\code{raw}).
#' @export
cm_survey <- function(x, y, xvars,
  model = c("logit", "probit", "ologit", "oprobit", "tobit", "linear"), categories = character(),
  cluster = "", se = c("robust", "classic"), limit = 0, skip_extrapolated = TRUE) {
  model <- match.arg(model)
  se <- match.arg(se)
  xvars <- setdiff(xvars, categories)
  roles(y, xvars, categories)
  if (!length(c(xvars, categories))) stop2("Choose at least one explanatory variable.")
  need_num(x, c(y, xvars))
  miss <- setdiff(c(categories, cluster[nzchar(cluster)]), names(x$data))
  if (length(miss)) stop2("Not found in the data: ", paste(miss, collapse = ", "), ".")
  d <- x$data[unique(c(y, xvars, categories, cluster[nzchar(cluster)]))]
  fl <- x$flags[c(y, xvars)]
  if (skip_extrapolated) d[rowSums(fl == 2) > 0,] <- NA
  for (v in categories) {
    d[[v]] <- as.character(d[[v]])
    d[[v]][trimws(d[[v]]) == ""] <- NA
  }
  ok <- complete.cases(d)
  lost <- sum(!ok)
  d <- d[ok, , drop = FALSE]
  n <- nrow(d)
  if (n < 30) stop2("Only ", n, " complete rows. At least 30 are needed.")
  g <- if (nzchar(cluster)) d[[cluster]]
  if (!is.null(g)) {
    se <- "robust"
    if (length(unique(g)) < 2) stop2("The cluster column has only one value.")
  }
  Y <- d[[y]]
  u <- sort(unique(Y))
  w <- estimated_warning(fl[ok, , drop = FALSE])
  if (length(u) < 2) stop2(y, " never changes, so it cannot be explained.")
  if (model %in% c("logit", "probit") && !identical(as.numeric(u), c(0, 1))) stop2(y,
    " must contain only 0 and 1 for this model. ",
    if (length(u) == 2) paste0("It contains ", u[1], " and ", u[2], ". Recode it on tab 2.") else
      if (length(u) <= 10) "Use an ordered model if its values are ranked." else
      "Use linear regression or Tobit.")
  if (model %in% c("ologit", "oprobit") && (length(u) < 3 || length(u) > 12)) stop2(
    "An ordered model needs a dependent variable with 3 to 12 ranked values. ", y, " has ",
    length(u), ".")
  X <- as.matrix(d[xvars])
  src <- as.list(xvars)
  grp <- list()
  ref <- character()
  for (v in categories) {
    z <- suppressWarnings(as.numeric(d[[v]]))
    lv <- if (!anyNA(z)) as.character(sort(unique(z))) else sort(unique(d[[v]]))
    if (!anyNA(z)) d[[v]] <- as.character(z)
    if (length(lv) < 2) stop2(v, " has only one group.")
    if (length(lv) > 40) stop2(v, " has ", length(lv), " groups. That is too many for this option.")
    M <- vapply(lv[-1], function(l) as.numeric(d[[v]] == l), numeric(n))
    lb <- value_names(x, v, lv)
    colnames(M) <- paste0(v, ": ", lb[-1])
    X <- cbind(X, M)
    grp[[v]] <- colnames(M)
    ref[v] <- lb[1]
  }
  const <- apply(X, 2, function(z) length(unique(z)) == 1)
  if (any(const)) stop2(colnames(X)[const][1],
    " never changes in the rows that can be used. Leave it out.")
  if (qr(cbind(1, scale(X)))$rank <= ncol(X)) stop2(
    "Some explanatory variables are exact combinations of others. Leave one of them out.")
  if (n < 5 * ncol(X)) stop2("Too few rows for this many variables.")
  nx <- colnames(X)
  k <- ncol(X)
  sx <- apply(X, 2, sd)
  TT <- list()
  extra <- NULL
  P <- list()
  sm <- c(Observations = n)
  ordered <- model %in% c("ologit", "oprobit")
  FF <- if (model %in% c("logit", "ologit")) stats::plogis else stats::pnorm
  f <- if (model %in% c("logit", "ologit")) stats::dlogis else stats::dnorm
  nc <- NULL
  if (model == "linear") {
    Z <- cbind(Constant = 1, X)
    m <- lm.fit(Z, Y)
    b <- m$coefficients
    e <- m$residuals
    Bd <- chol2inv(qr.R(m$qr))
    V <- if (se == "classic") Bd * sum(e^2) / (n - k - 1) else Bd %*% meat_of(Z * e, g) %*% Bd *
      (if (is.null(g)) (n - 1) / n * n / (n - k - 1) else (n - 1) / (n - k - 1))
    r2 <- 1 - sum(e^2) / sum((Y - mean(Y))^2)
    sm["R-squared"] <- r2
    df <- if (is.null(g)) n - k - 1 else length(unique(g)) - 1
    names(b) <- colnames(Z)
    cf <- coef_df(b, V, df)
    foot <- paste0("R-squared = ", num(r2), "; adjusted = ",
      num(1 - (1 - r2) * (n - 1) / (n - k - 1)), ".")
  } else if (model %in% c("logit", "probit")) {
    Z <- cbind(Constant = 1, X)
    wn <- character()
    m <- withCallingHandlers(
      stats::glm.fit(Z, Y, family = stats::binomial(model),
        control = list(maxit = 100, epsilon = 1e-12)), warning = function(q) {
        wn <<- c(wn, conditionMessage(q))
        invokeRestart("muffleWarning")
      })
    b <- m$coefficients
    if (any(grepl("0 or 1", wn)) || !m$converged) {
      big <- names(b)[-1][abs(b[-1] * sx) > 8]
      if (!m$converged || length(big)) stop2(
        if (length(big)) paste(big, collapse = ", ") else "One variable", " predicts ", y,
        " perfectly, so the model has no finite estimate. Leave it out, or merge small groups.")
      w <- c(w, "Some rows are predicted almost perfectly. Check for very small groups.")
    }
    et <- drop(Z %*% b)
    p <- FF(et)
    H <- solve(crossprod(Z * sqrt(f(et)^2 / (p * (1 - p)))))
    if (model == "probit") {
      q <- 2 * Y - 1
      l <- q * f(et) / FF(q * et)
      H <- solve(crossprod(Z * sqrt(l * (l + et))))
      S <- Z * l
    } else S <- Z * (Y - p)
    V <- if (se == "classic") H else H %*% meat_of(S, g) %*% H
    ll <- sum(ifelse(Y == 1, log(p), log(1 - p)))
    ll0 <- n * (mean(Y) * log(mean(Y)) + (1 - mean(Y)) * log(1 - mean(Y)))
    cf <- coef_df(b, V, Inf)
    pred <- function(X, b) matrix(FF(drop(cbind(1, X) %*% b)), ncol = 1)
    lab <- NULL
  } else if (ordered) {
    yo <- factor(Y, u)
    wn <- NULL
    SX <- scale(X, scale = sx)
    m <- tryCatch(
      suppressWarnings(
        MASS::polr(yo ~ SX, method = if (model == "ologit") "logistic" else "probit", Hess = FALSE)),
      error = function(e) stop2(
        "The ordered model could not be estimated. Merge small groups or leave out variables."))
    J <- length(u)
    at <- match(Y, u)
    b <- c(m$coefficients / sx, m$zeta + sum(m$coefficients / sx * colMeans(X)))
    names(b) <- c(nx, paste0("Cut ", u[-J], " | ", u[-1]))
    sc <- c(sx, rep(1, J - 1))
    lls <- function(t) {
      th <- t / c(sx, rep(1, J - 1))
      e <- drop(X %*% th[1:k])
      z <- c(-Inf, th[-(1:k)], Inf)
      log(pmax(FF(z[at + 1] - e) - FF(z[at] - e), 1e-300))
    }
    t0 <- b * sc
    o <- stats::nlminb(t0, function(t) -sum(lls(t)),
      gradient = function(t) -colSums(num_grad(lls, t, rep(1e-5, length(t)))),
      control = list(rel.tol = 1e-14, x.tol = 1e-10, iter.max = 200))
    t0 <- o$par
    b <- setNames(t0 / sc, names(b))
    hs <- rep(1e-4, length(t0))
    Hs <- num_grad(function(t) colSums(num_grad(lls, t, hs)), t0, hs)
    H <- solve(-(Hs + t(Hs)) / 2)
    V <- if (se == "classic") H else H %*% meat_of(num_grad(lls, t0, hs), g) %*% H
    V <- V / outer(sc, sc)
    ll <- sum(lls(t0))
    pr <- as.numeric(table(yo)) / n
    ll0 <- n * sum(pr * log(pr))
    cf <- coef_df(b, V, Inf)
    pred <- function(X, b) {
      e <- drop(X %*% b[1:k])
      z <- c(-Inf, b[-(1:k)], Inf)
      vapply(1:J, function(j) FF(z[j + 1] - e) - FF(z[j] - e), numeric(nrow(X)))
    }
    lab <- paste0("P(", y, " = ", u, ")")
  } else {
    need_pkg("survival", "Tobit")
    cz <- Y <= limit
    if (!any(cz)) stop2("No value of ", y, " is at or below the limit ", limit,
      ", so Tobit is not needed. Use linear regression.")
    if (mean(cz) > .95) stop2("Almost all values are at the limit.")
    Z <- cbind(Constant = 1, scale(X))
    s0 <- sd(Y)
    m <- survival::survreg.fit(x = Z, y = cbind(ifelse(cz, limit, Y) / s0, 1, ifelse(cz, 2, 1)),
      weights = NULL, offset = NULL, init = NULL,
      controlvals = survival::survreg.control(maxiter = 200),
      dist = survival::survreg.distributions$gaussian, scale = 0, nstrat = 1, strata = 0,
      parms = NULL)
    t0 <- unname(m$coefficients)
    mx <- colMeans(X)
    lls <- function(t) {
      e <- drop(Z %*% t[1:(k + 1)])
      s <- exp(t[k + 2])
      ifelse(cz, stats::pnorm((limit / s0 - e) / s, log.p = TRUE),
        stats::dnorm((Y / s0 - e) / s, log = TRUE) - log(s))
    }
    hs <- rep(1e-4, k + 2)
    Hs <- num_grad(function(t) colSums(num_grad(lls, t, hs)), t0, hs)
    H <- solve(-(Hs + t(Hs)) / 2)
    V <- if (se == "classic") H else H %*% meat_of(num_grad(lls, t0, hs), g) %*% H
    A <- diag(k + 2)
    A[cbind(2:(k + 1), 2:(k + 1))] <- 1 / sx
    A[1, 2:(k + 1)] <- -mx / sx
    A <- A * s0
    sg <- exp(t0[k + 2]) * s0
    A[k + 2,] <- 0
    A[k + 2, k + 2] <- sg
    b <- drop(A[, 1:(k + 1)] %*% t0[1:(k + 1)])
    b[k + 2] <- sg
    names(b) <- c("Constant", nx, "Sigma")
    V <- A %*% V %*% t(A)
    cf <- coef_df(b[1:(k + 1)], V[1:(k + 1), 1:(k + 1)], Inf)
    ll <- sum(lls(t0)) - sum(!cz) * log(s0)
    z0 <- stats::optim(c(mean(Y), log(s0)),
      function(q) -sum(ifelse(cz, stats::pnorm((limit - q[1]) / exp(q[2]), log.p = TRUE),
        stats::dnorm(Y, q[1], exp(q[2]), log = TRUE))),
      control = list(reltol = 1e-12))
    ll0 <- -z0$value
    pred <- function(X, b) {
      e <- drop(cbind(1, X) %*% b[1:(k + 1)])
      s <- b[k + 2]
      q <- (e - limit) / s
      matrix(limit + (e - limit) * stats::pnorm(q) + s * stats::dnorm(q), ncol = 1)
    }
    lab <- NULL
  }
  if (model != "linear") {
    # average marginal effects; groups and 0/1 variables are switched from 0 to 1
    bin <- apply(X, 2, function(z) all(z %in% 0:1))
    ing <- unlist(lapply(names(grp), function(v) setNames(rep(v, length(grp[[v]])), grp[[v]])))
    one <- function(b, j) {
      A <- B <- X
      if (nx[j] %in% names(ing)) {
        A[, grp[[ing[[nx[j]]]]]] <- 0
        B <- A
        B[, j] <- 1
        h <- 1
      } else if (bin[j]) {
        A[, j] <- 0
        B[, j] <- 1
        h <- 1
      } else {
        h <- 1e-4 * sx[j]
        A[, j] <- X[, j] - h
        B[, j] <- X[, j] + h
        h <- 2 * h
      }
      colMeans(pred(B, b) - pred(A, b)) / h
    }
    ame <- function(b) as.vector(
      vapply(1:k, function(j) one(b, j), numeric(if (ordered) length(u) else 1)))
    a <- ame(b)
    hb <- pmax(sqrt(diag(V)) * 1e-3, 1e-9)
    Ja <- matrix(num_grad(ame, b, hb), ncol = length(b))
    Va <- Ja %*% V %*% t(Ja)
    sa <- sqrt(pmax(diag(Va), 0))
    pa <- 2 * stats::pnorm(-abs(a / sa))
    nJ <- if (ordered) length(u) else 1
    AM <- data.frame(Term = rep(nx, each = nJ),
      Outcome = rep(if (ordered) as.character(u) else y, k), Coefficient = a, Std_error = sa,
      t_value = a / sa, p_value = pa)
    lr <- 2 * (ll - ll0)
    r2 <- 1 - ll / ll0
    sm <- c(sm, `Pseudo R-squared` = r2, `Log-likelihood` = ll)
    foot <- paste0("LR chi-square(", k, ") = ", num(lr, 2), " (p = ",
      pnum(pchisq(lr, k, lower.tail = FALSE)), "); McFadden pseudo R-squared = ", num(r2),
      "; log-likelihood = ", num(ll, 2),
      if (model == "tobit") paste0("; sigma = ", num(b[k + 2]), " (", num(sqrt(V[k + 2, k + 2])),
        ")"),
      ".")
  }
  sn <- if (!is.null(g)) paste0("Standard errors clustered by ", cluster, " (", length(unique(g)),
    " clusters). ") else if (se == "robust") "Robust standard errors. " else
    "Ordinary standard errors. "
  rn <- if (length(ref)) paste0("Reference groups: ",
    paste0(names(ref), " = ", ref, collapse = ", "), ". ")
  TT[["Regression results"]] <- coef_table(cf, paste0(STAR_NOTE, " ", sn, rn, foot, " N = ", n, "."))
  pct <- model %in% c("logit", "probit") || ordered
  say <- NULL
  if (model != "linear") {
    if (ordered) {
      W <- AM[AM$Outcome == as.character(u[length(u)]),]
      M <- matrix(paste0(num(a, 4), stars(pa)), k, byrow = TRUE,
        dimnames = list(NULL, paste0(y, " = ", u)))
      M2 <- matrix(paste0("(", num(sa, 4), ")"), k, byrow = TRUE)
      D <- data.frame(Variable = as.vector(rbind(nx, "")), check.names = FALSE)
      for (j in seq_along(u)) D[[paste0(y, " = ", u[j])]] <- as.vector(rbind(M[, j], M2[, j]))
      TT[["Average marginal effects on each outcome"]] <- tbl(D,
        paste0("Change in the probability of each outcome. Each row adds up to zero. ", STAR_NOTE))
    } else {
      W <- AM
      TT[["Average marginal effects"]] <- coef_table(AM[names(AM) != "Outcome"],
        paste0(
          if (pct) paste0("Change in the probability that ", y, " = 1, averaged over all rows.") else
            paste0("Change in the expected value of ", y, ", including rows at the limit."),
          " For 0/1 variables and groups: the change from 0 to 1."))
    }
    sg <- W[W$p_value < .05,]
    say <- c(
      if (nrow(sg)) paste0(
        vapply(seq_len(nrow(sg)),
          function(i) {
            v <- sg$Term[i]
            gr <- v %in% names(ing)
            un <- if (gr) paste0("Being in group ", sub("^.*?: ", "", v), " of ", ing[[v]],
              ", instead of ", ref[[ing[[v]]]], ",") else if (bin[[v]]) paste0(v,
                " (1 instead of 0)") else paste0("One more unit of ", v)
            ef <- sg$Coefficient[i]
            paste0(un, if (ef > 0) " raises " else " lowers ",
              if (pct) paste0("the probability that ", y, " = ", if (ordered) u[length(u)] else 1,
                " by ", num(100 * abs(ef), 1), " percentage points") else paste0("expected ", y,
                  " by ", signif(abs(ef), 3)),
              ".")
          },
          ""),
        collapse = " "),
      if (nrow(sg)) "These are average associations.",
      if (any(W$p_value >= .05)) paste0("No significant effect at 5% is found for ",
        paste(W$Term[W$p_value >= .05], collapse = ", "), "."))
  } else say <- effect_text(cf, y, nx)
  if (model %in% c("logit", "ologit")) {
    i <- cf$Term %in% nx
    TT[["Odds ratios"]] <- tbl(
      data.frame(Variable = cf$Term[i],
        `Odds ratio` = paste0(num(exp(cf$Coefficient[i])), stars(cf$p_value[i])),
        `Lower 95%` = num(exp(cf$Coefficient[i] - 1.959964 * cf$Std_error[i])),
        `Upper 95%` = num(exp(cf$Coefficient[i] + 1.959964 * cf$Std_error[i])), check.names = FALSE),
      "Above 1 means higher odds, below 1 lower odds. Odds are not probabilities.")
  }
  if (model %in% c("logit", "probit")) {
    au <- auc_of(Y, p)
    hit <- mean((p >= .5) == (Y == 1))
    base <- max(mean(Y), 1 - mean(Y))
    br <- unique(quantile(p, seq(0, 1, .1)))
    gq <- cut(p, br, include.lowest = TRUE)
    hl <- if (length(br) > 4) {
      O <- tapply(Y, gq, sum)
      E <- tapply(p, gq, sum)
      N <- tapply(Y, gq, length)
      s <- sum((O - E)^2 / (E * (1 - E / N)))
      c(s, pchisq(s, length(N) - 2, lower.tail = FALSE))
    } else c(NA, NA)
    lk <- stats::coef(
      summary(suppressWarnings(stats::glm(Y ~ et + I(et^2), family = stats::binomial(model)))))
    lk <- if (nrow(lk) > 2) lk[3, 3:4] else c(NA, NA)
    TT[["Model fit"]] <- tbl(
      data.frame(
        Check = c("Correctly classified", "If always guessing the larger group",
          "Area under the ROC curve", "Hosmer-Lemeshow test", "Link test (functional form)"),
        Value = c(paste0(num(100 * c(hit, base), 1), "%"), num(au), num(hl[1]), num(lk[1])),
        `p-value` = c("", "", "", pnum(hl[2]), pnum(lk[2])),
        Result = c("", "", if (au >= .8) "Good" else if (au >= .7) "Acceptable" else "Weak",
          ifelse(is.na(hl[2]), "Not available", ifelse(hl[2] > .05, "Pass", "Problem")),
          ifelse(is.na(lk[2]), "Not available", ifelse(lk[2] > .05, "Pass", "Problem"))),
        check.names = FALSE),
      "Pass means the p-value is above 0.05.")
    o <- order(-p)
    P[["ROC curve"]] <- ggplot2::ggplot(
      data.frame(a = c(0, cumsum(Y[o] == 0) / sum(Y == 0)),
        b = c(0, cumsum(Y[o] == 1) / sum(Y == 1))),
      ggplot2::aes(.data$a, .data$b)) + ggplot2::geom_abline(colour = "grey60", linetype = "dashed") +
      ggplot2::geom_step(colour = PAL[1], linewidth = .9) + ggplot2::coord_equal() + theme_cm() +
      ggplot2::labs(x = "False alarms (share of zeros predicted as ones)",
        y = "Correct (share of ones found)", caption = paste0("Area = ", num(au)))
    w <- c(w,
      if (min(sum(Y), n - sum(Y)) < 10 * k) paste0("Only ", min(sum(Y), n - sum(Y)),
        " rows in the smaller group for ", k,
        " variables. A common rule asks for at least 10 per variable."),
      if (!is.na(lk[2]) && lk[2] < .05) "The link test suggests a wrong functional form. Consider logs, squares or missing variables.")
  }
  if (ordered) {
    bb <- vapply(2:length(u),
      function(j) {
        q <- as.numeric(Y >= u[j])
        r <- suppressWarnings(stats::glm.fit(cbind(1, X), q,
          family = stats::binomial(if (model == "ologit") "logit" else "probit")))
        r$coefficients[-1]
      },
      numeric(k))
    bb <- matrix(bb, k)
    TT[["Parallel lines check"]] <- tbl(
      data.frame(Variable = nx, `Ordered model` = num(b[1:k]),
        setNames(as.data.frame(matrix(num(bb), k)), paste0("Outcome of ", u[-1], " or more")),
        check.names = FALSE),
      "Separate yes/no models for each cut. The model assumes the effect is the same at every cut, so the numbers in a row should be similar.")
    flip <- nx[apply(sign(bb), 1, function(z) length(unique(z)) > 1) & cf$p_value[1:k] < .05]
    if (length(flip)) w <- c(w,
      paste0("The effect of ", paste(flip, collapse = ", "),
        " changes sign between cuts, so the ordered model may not fit."))
  }
  if (model == "tobit") foot <- paste0(round(100 * mean(cz)), "% of rows are at the limit.")
  V1 <- if (k > 1) {
    R <- tryCatch(diag(solve(cor(X))), error = function(e) NULL)
    if (!is.null(R)) R[R > 10]
  }
  bigP <- if (model == "linear") cf[cf$Term != "Constant",] else transform(W, Term = W$Term)
  w <- c(w,
    if (lost > .1 * (n + lost)) paste0(lost, " of ", n + lost,
      " rows were left out because of missing answers. Check that they do not differ from the others."),
    if (!is.null(g) && length(unique(g)) < 30) paste0("Only ", length(unique(g)),
      " clusters. About 30 or more are needed for reliable clustered errors."),
    if (is.null(g) && !is_panel(x)) "If people were sampled in groups (villages, schools, households), choose the cluster column.",
    if (is_panel(x) && is.null(g)) "The same units appear in several periods. Choose the unit column as the cluster.",
    if (length(V1)) paste0("Strong overlap between explanatory variables: ",
      paste(names(V1), collapse = ", "), " (VIF above 10)."),
    if (model == "linear" && identical(as.numeric(u), c(0, 1))) "The dependent variable is 0/1. Effects are changes in probability, and predictions can fall outside 0 to 1.",
    if (model == "tobit") "Tobit is valid only if the errors are normal with constant variance.")
  bigP$Term <- factor(bigP$Term, rev(unique(bigP$Term)))
  P <- c(
    list("Effects" = coef_plot(bigP) + ggplot2::labs(x = if (model == "linear") "Coefficient with 95% interval" else
        if (pct) paste0("Change in the probability",
          if (ordered) paste0(" that ", y, " = ", u[length(u)]), ", with 95% interval") else
        "Change in the expected value, with 95% interval")),
    P)
  new_result(
    paste0(sub(" \\(.*", "", names(CHOICE)[CHOICE == model]),
      if (model == "linear") "" else " model", " for ", y),
    c(paste0("The model uses ", n, " rows.", if (model == "tobit") paste0(" ", foot)), say), w, TT,
    P, cf, sm, y, NULL,
    raw = list(ame = if (model != "linear") AM, b = b, V = V, ll = if (model != "linear") ll))
}

#' Turn a column with groups into 0/1 variables
#' @param x A \code{cm_data} object, made by \code{\link{cm_import}} or \code{\link{cm_example}}.
#' @param var Name of the variable.
#' @param reference Reference category.
#' @return A \code{cm_data} object: the data with their time and unit columns, and a list of the
#'   changes made.
#' @export
cm_category_dummies <- function(x, var, reference = "") {
  if (!var %in% names(x$data)) stop2("Choose a column.")
  z <- x$data[[var]]
  if (is.numeric(z) && length(unique(z)) > 40) stop2(var,
    " has many different numbers, so it is not a group variable.")
  z <- trimws(as.character(z))
  z[z == ""] <- NA
  n <- suppressWarnings(as.numeric(z))
  lv <- unique(z[!is.na(z)])
  lv <- if (!anyNA(n[!is.na(z)])) lv[order(as.numeric(lv))] else sort(lv)
  if (length(lv) < 2) stop2(var, " has only one group.")
  if (length(lv) > 40) stop2(var, " has ", length(lv), " groups. Please use at most 40.")
  if (!nzchar(reference)) reference <- lv[1]
  if (!reference %in% lv) stop2("The reference group must be one of: ", paste(lv, collapse = ", "),
    ".")
  made <- character()
  for (l in setdiff(lv, reference)) {
    nm <- new_name(x, clean_names(paste(var, value_names(x, var, l), sep = "_")))
    x <- put_var(x, nm, as.numeric(z == l), integer(length(z)))
    made <- c(made, nm)
  }
  add_note(x, "Created ", paste(made, collapse = ", "), " from ", var, ". The reference group is ",
    value_names(x, var, reference), ".")
}
