# DJiTMetrics 1.0.0

* First full release, prepared for submission to CRAN. Versions 0.x were development versions.
* Methods that use random numbers have a new argument `seed`. The default gives the same results as before;
  `NULL` uses the current state of R's random number generator.
* The description of the package names the main published methods.
* Removed the World Bank download (`cm_worldbank()`). Open your own data file, or practise with the
  example data. Files you downloaded from the World Bank yourself still open as before.

# DJiTMetrics 0.8.1

* Quarterly and monthly dates in Stata files are read correctly with haven 2.6 and later.

# DJiTMetrics 0.8.0

* Transformations: log, first and second difference, difference of the log, log return, simple return, change on
  a year earlier and a simple volatility measure. Several can be made at once, on tab 2.
* Plots can show the data as logs, differences or returns, at daily, weekly, monthly, quarterly or annual
  frequency. New charts: "Price and returns" and "Returns at different frequencies".
* Colours of charts can be changed: seven sets for lines and bars, nine for heatmaps, six for negative and
  positive values, or your own colours. This also works for result charts and the Word report.
* Conversion of data to a lower frequency, such as daily to monthly, on tab 3.
* Fixed: daily files that list the newest date first are now sorted. Earlier versions kept the order of the
  file, so returns had the wrong sign and time series models ran backwards.
* More date styles are recognised, such as 02.01.2020 and 02-Jan-20.

# DJiTMetrics 0.7.0

* New method "Connectedness: all published versions (Gabauer)": 15 versions, including TVP-VAR, extended joint,
  frequency, quantile, orthogonalised, joint, DCC-GARCH, LASSO, ridge, elastic net and LAD, with the
  settings, tables and plots (TCI, TO, FROM, NET, NPDC, PCI, INF) of the package ConnectednessApproach.
* Data of seven published connectedness papers can be opened as examples.
* Connectedness inside and between groups of variables, and the corrected total index.
* Clearer date labels in plots of daily data.

# DJiTMetrics 0.6.0

* New name: ClickMetrics is now DJiTMetrics, a product of DJiTHub Studio. Open it with
  `run_djitmetrics()`. Projects saved in ClickMetrics still open.
* Added the copyright holder (DJiTHub), credits for other packages and data, and a citation.

# clickmetrics 0.5.0

* Difference-in-differences, connectedness, GARCH, DCC-GARCH, synthetic control and the
  Westerlund statistics now run on the original R packages: did, ConnectednessApproach, rugarch,
  rmgarch, Synth and Westerlund.
* Each result shows which package did the calculation. The Word report cites the packages.
* Frequency connectedness now uses the band definition of ConnectednessApproach, where a length
  of 5 means half of a full cycle of 10 periods. Results by band differ from version 0.4.
* Standard errors of GARCH, EGARCH and DCC models now come from rugarch and rmgarch. They differ
  from version 0.4, and some significance levels can change.
* Packages for special methods are optional. The window asks before it installs one.
* The last session is saved only if the user agrees.
* Every function has its own help page. New tutorial: "Your first analysis, click by click".
