# DJiTMetrics

**Point-and-click econometrics in R. No coding needed.** A product of DJiTHub Studio.

DJiTMetrics opens a window in your browser where you can open data, clean and transform them, draw
charts, run econometric methods and write a Word report. It runs established R packages for you,
explains the results in plain words, and shows the R code behind every click.

![Result page](vignettes/pictures/result.png)

## Install

You need [R](https://cran.r-project.org) (4.3 or newer is best) and
[RStudio](https://posit.co/download/rstudio-desktop). Paste this into the RStudio Console and press Enter:

```r
install.packages("DJiTMetrics", repos = c("https://djithub-studio.r-universe.dev", "https://cloud.r-project.org"))
```

Then open it from the **Addins** menu in RStudio, or with:

```r
DJiTMetrics::run_djitmetrics()
```

Some methods need one more R package. DJiTMetrics asks before it installs one.

Questions and problems: open an [issue](https://github.com/DJiTHub-Studio/DJiTMetrics/issues) or write to
mdasauki@gmail.com.

## The tabs

| Tab | Purpose |
|---|---|
| Guide | Your question becomes a step-by-step plan, with buttons for each step |
| 1. Data | Your own Excel, CSV, Stata, SPSS or SAS file, or example data for practice; panel columns; years-across-columns files; saved projects |
| 2. Clean and transform | Text to numbers, missing codes, outliers, logs, differences and returns, ratios, interactions, dummies, groups to 0/1, sample |
| 3. Fill gaps | Six interpolation methods, method comparison, conversion to a higher or lower frequency |
| 4. Extend | Six extrapolation methods, forward or backward, with 95% intervals |
| 5. Plots | 29 chart types, as levels, logs, differences or returns, multiple line graphs in one figure, a choice of colours, event shading, PNG, PDF, SVG and TIFF |
| 6. Choose method | Tests your data and suggests methods for your question |
| 7. Analyse | 39 analyses, teaching notes, robustness check |
| 8. Report | Word, LaTeX, Excel, R code, journal tables, reviewer check, save project |
| 9. Validation | Runs known examples and compares them with published values and other programs |

## Analyses

- **Describe and test:** descriptive statistics; ADF, PP, KPSS; Zivot-Andrews and Bai-Perron breaks; Granger and Toda-Yamamoto; time-varying Granger causality (forward, rolling and recursive evolving windows); LLC, IPS, Fisher and CIPS panel unit roots; Pedroni, Kao and Westerlund panel cointegration; cross-sectional dependence and slope homogeneity.
- **Time series:** OLS with robust errors, 2SLS, ARDL, NARDL, VAR, Johansen and VECM; local projections (series and panel).
- **Panel:** pooled, fixed, two-way and random effects with clustered or Driscoll-Kraay errors; difference and system GMM; PMG, MG, DFE and CS-ARDL; panel VAR.
- **Quantile and wavelet:** quantile regression (series and panel), panel quantile regression by the method of moments (MMQR), quantile-on-quantile, wavelet coherence.
- **Finance:** GARCH, GJR, EGARCH; DCC-GARCH with hedge ratios and portfolio weights; event study; connectedness (static, rolling, TVP-VAR) in generalised, extended joint, quantile, frequency, asymmetric and R-squared versions; all published versions of the ConnectednessApproach package, with the settings and data of the original papers.
- **Policy evaluation:** difference-in-differences (Callaway-Sant'Anna, two-way fixed effects, event study, Goodman-Bacon weights), simple two-period version, synthetic control, sharp and fuzzy regression discontinuity.
- **Survey data:** logit, probit, ordered logit and probit, Tobit and linear models, with marginal effects and clustered errors.
- **Forecasting:** naive, seasonal naive, drift, ETS, ARIMA, Theta, linear, lasso, random forest, gradient boosting, XGBoost, support vector machine, nearest neighbours, neural network, and their average.
- **Machine learning prediction:** ridge, lasso, elastic net, tree, random forest, gradient boosting, XGBoost, support vector machine, nearest neighbours and neural network, for numbers and yes/no outcomes.

## Which packages do the calculations

DJiTMetrics runs established R packages for you, without code. The package and its version are
shown under each result, and the Word report cites them. Examples: did, rdrobust, Synth,
ConnectednessApproach, rugarch, rmgarch, Westerlund, urca, vars, ARDL, plm and forecast.

DJiTMetrics' own code is used only where no suitable package was found: time-varying Granger
causality, panel VAR, MMQR, Pedroni and Kao tests, the Westerlund bootstrap, the PMG family,
wavelet coherence, quantile-on-quantile and the event study. Tab 9 lists every method.

Some packages are needed only for some methods. If one is missing, DJiTMetrics asks before
installing it.

## Quantile connectedness: read this first

The standard quantile connectedness method reports high values at extreme quantiles even for
unrelated series, because quantile residuals do not average zero away from the median. For every
analysis, DJiTMetrics therefore also shows a benchmark from shuffled (unrelated) series and a
version with centred residuals. Do not treat higher values in the tails as contagion unless the
centred version shows them too.

## Limits of this version

- Developed and tested on Linux with R 4.3. Version 0.2 was also run on a user's own computer.
- Some results differ from version 0.4: see NEWS.md.
- The connectedness methods need R 4.3 or newer.
- Panel quantile estimates (MMQR) in the tails are pulled towards the average in panels shorter than about 20 periods.
- Multi-date event studies, maps, DSGE and spatial models are not included.
- Difference-in-differences needs treatment that stays on once it starts. Sampling weights for survey data are not supported yet.
- Quantile-on-quantile estimates have no confidence bands.
- Daily data are treated as evenly spaced rows, so weekends are ignored.
- Open saved project files only from people you trust.

The window saves your last session only if you tick "Save my last session on this computer" on tab 1.

## Copyright and credit

Copyright (C) 2026 DJiTHub, for DJiTMetrics itself, under the GPL-3 licence. Written by Dasauki
Musa. The R packages that DJiTMetrics runs belong to their own authors. They are
installed separately and are not part of this copyright. In a paper, cite those packages and the
method as well as DJiTMetrics. Contact: mdasauki@gmail.com
