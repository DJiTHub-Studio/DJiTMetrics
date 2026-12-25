panel <- function(title, ...) div(class = "panel", tags$h2(title), ...)
help_p <- function(...) p(class = "help", ...)
go <- function(id, label) actionButton(id, label, class = "btn-primary w-100 mb-2")
two <- function(left, ...) div(class = "cmrow", div(left), div(...))
pick <- function(id, label, multiple = TRUE, ...) selectizeInput(id, label, choices = NULL,
  multiple = multiple,
  options = list(plugins = if (multiple) list("remove_button"), placeholder = "Click to choose"),
  ...)
msg <- function(type, ...) div(class = paste("msg", type), ...)
html_table <- function(d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  left <- vapply(d, function(z) !all(grepl("^$|^[-<]?[0-9.,]+[*]*$", z)), TRUE)
  left[1] <- TRUE
  cell <- function(v, l) tags$td(class = if (l) "l",
    if (v %in% "Problem") span(class = "bad", v) else if (v %in% c("Pass", "Best fit")) span(
      class = "ok", v) else v)
  div(class = "out",
    tags$table(class = "cm",
      tags$thead(tags$tr(
        lapply(seq_along(d), function(j) tags$th(class = if (left[j]) "l", trimws(names(d)[j]))))),
      tags$tbody(lapply(seq_len(nrow(d)),
        function(i) tags$tr(lapply(seq_along(d),
          function(j) cell(ifelse(is.na(d[[j]][i]), "", as.character(d[[j]][i])), left[j])))))))
}
code_arg <- function(v) paste(deparse(v, width.cutoff = 500L), collapse = "")
code_call <- function(fn, args) paste0(fn, "(",
  paste(c("dat", if (length(args)) paste(names(args), vapply(args, code_arg, ""), sep = " = ")),
    collapse = ", "),
  ")")

nm_pick <- function(id, label, multi = TRUE, ch = NULL, sel = NULL, ordered = FALSE) selectizeInput(
  id, label, choices = if (multi) ch else c("", ch), selected = sel, multiple = multi,
  options = list(
    plugins = if (multi) c(list("remove_button"), if (ordered) list("drag_drop")) else NULL,
    placeholder = "Click to choose"))

# colour choices, for the plots tab (p) and the result charts (r)
colour_panel <- function(id, title) {
  k <- function(z) paste0(id, "_", z)
  own <- c("#24579e", "#d98e04", "#5b8c2a", "#c0392b", "#7a5195", "#1f9a8a", "#c2577a", "#2f86b8")
  box <- function(i, w) tags$input(type = "color", value = own[i], title = paste("Colour", i), class = "ownc",
    `aria-label` = paste("Colour", i), onchange = sprintf("Shiny.setInputValue('%s', this.value)", k(paste0(w, i))))
  panel(title,
    selectInput(k("pal"), "Lines, bars and points", c(names(PALETTES), OWN)),
    conditionalPanel(sprintf("input['%s'] == '%s'", k("pal"), OWN),
      div(class = "owncs", lapply(1:8, box, w = "c")),
      help_p("Click a box to change it. The first box is for the first variable, and so on.")),
    uiOutput(k("sw1")),
    selectInput(k("heat"), "Heatmaps, low to high", c(names(HEAT), OWN)),
    conditionalPanel(sprintf("input['%s'] == '%s'", k("heat"), OWN), div(class = "owncs", box(1, "h"))),
    uiOutput(k("sw2")),
    selectInput(k("div"), "Heatmaps, negative to positive", c(names(DIVERGE), OWN)),
    conditionalPanel(sprintf("input['%s'] == '%s'", k("div"), OWN),
      div(class = "owncs", box(1, "d"), box(4, "d"))),
    uiOutput(k("sw3")),
    if (id == "r") help_p("Also used for the Word report and downloaded charts."))
}

cm_ui <- function() bslib::page_navbar(title = "DJiTMetrics", id = "tab",
  theme = bslib::bs_theme(version = 5, primary = "#1f3a5f"), fillable = FALSE,
  window_title = "DJiTMetrics",
  footer = div(class = "foot", paste0("DJiTMetrics ", utils::packageVersion("DJiTMetrics"),
    ". A product of DJiTHub Studio. Contact: mdasauki@gmail.com")),
  header = tagList(includeCSS(system.file("style.css", package = "DJiTMetrics")),
    div(class = "statusbar", uiOutput("status", class = "stat"),
      div(class = "teach", checkboxInput("teach", "Teaching mode", TRUE)), uiOutput("undo_ui"))),
  selected = "1. Data",
  bslib::nav_panel("Guide",
    two(
      panel("Your research question",
        radioButtons("g_goal", "What do you want to find out?", GOALS),
        pick("g_y", "Main (dependent) variable", FALSE), pick("g_x", "Other variables"),
        go("do_guide", "Make my plan"),
        help_p("Open your data on tab 1 first. The plan tests your data, puts the steps in order and shows what is still to do.")),
      uiOutput("guide_out"))),
  bslib::nav_panel("1. Data",
    two(
      tagList(uiOutput("resume"),
        panel("Open your data",
          fileInput("file", "Excel, CSV, Stata, SPSS or SAS file",
            accept = c(".csv", ".txt", ".tsv", ".xlsx", ".xls", ".dta", ".sav", ".zsav", ".por",
              ".sas7bdat")),
          uiOutput("sheet_ui"),
          help_p("Variable names in the first row, one row per period (and per country or firm for panels). Your data stay on this computer.")),
        panel("Time and panel columns", pick("time", "Which column holds the dates?", FALSE),
          pick("unit", "Which column holds the countries or firms? (panel data only)", FALSE),
          go("set_time", "Apply"),
          help_p("Works with 1990, 1990Q1, 1990-01, Jan 1990 and full dates."),
          actionButton("show_wide", "My years are across the columns",
            class = "btn-outline-primary w-100")),
        panel("Download from the World Bank",
          selectInput("wb_group", "Add a group of countries", c("", names(WB_GROUPS))),
          selectizeInput("wb_c", "Countries", NULL, multiple = TRUE,
            options = list(plugins = list("remove_button"), placeholder = "Type a name")),
          selectizeInput("wb_i", "Indicators (or type any World Bank code)", NULL, multiple = TRUE,
            options = list(plugins = list("remove_button"), create = TRUE,
              placeholder = "Type a word, e.g. GDP")),
          div(class = "pair", numericInput("wb_from", "From", 1990, 1960, 2100),
            numericInput("wb_to", "To", as.integer(format(Sys.Date(), "%Y")) - 1, 1961, 2100)),
          go("do_wb", "Download"),
          help_p("Needs internet. Only your country and indicator choices are sent.")),
        panel("Or try an example",
          selectInput("ex", NULL,
            c("Practice data with problems (simulated)" = "practice",
              "Denmark money demand (quarterly)" = "denmark",
              "European stock returns (daily)" = "stocks",
              "Firm investment (panel, 10 firms)" = "investment",
              "UK employment (panel, 140 firms)" = "employment",
              "School policy (panel, simulated)" = "policy",
              "Scholarship cutoff (students, simulated)" = "scholarship",
              "Birth weight survey (189 mothers)" = "birthweight",
              stats::setNames(names(PAPER_DATA), paste("Connectedness data:", unlist(PAPER_DATA))))),
          actionButton("do_ex", "Open example", class = "btn-outline-primary w-100")),
        panel("Keep my work",
          checkboxInput("keep", "Save my last session on this computer, so I can continue later",
            file.exists(consent_path())),
          help_p(
            "Off unless you tick it. Only the last session is kept. Clear the box to delete it.")),
        panel("Open a saved project",
          fileInput("proj", NULL, accept = ".cmproj", placeholder = "A .cmproj file"),
          help_p("Open project files only from people you trust."))),
      tagList(panel("Your data", div(class = "out", DT::DTOutput("grid"))), uiOutput("var_labels")))),
  bslib::nav_panel("2. Clean and transform",
    two(
      tagList(
        panel("Transform: logs, differences, returns",
          pick("tr_vars", "Variables"),
          checkboxGroupInput("tr_how", "Create", transform_choices(), "log"),
          go("do_tr", "Create variables"),
          help_p("New variables are added; your original ones stay. For returns, use prices or index values, not returns.")),
        panel("Fix text columns", pick("num_vars", "Text columns to convert to numbers"),
          radioButtons("dec", "Decimal mark in your file",
            c("Point (1,234.5)" = ".", "Comma (1.234,5)" = ","), inline = TRUE),
          go("do_num", "Convert to numbers")),
        panel("Missing-value codes", pick("miss_vars", "Variables"),
          numericInput("miss_val", "Number that means missing", -999),
          go("do_miss", "Set to missing")),
        panel("Outliers", pick("out_var", "Variable", FALSE), uiOutput("out_ui"),
          help_p("An outlier may be a real event, such as a crisis or a pandemic. Only change values you believe are mistakes.")),
        panel("Combine two variables", pick("cb_a", "First variable", FALSE),
          selectInput("cb_how", "Operation",
            c("Times (interaction)" = "times", "Divided by (ratio)" = "divide", "Plus" = "plus",
              "Minus" = "minus")),
          pick("cb_b", "Second variable", FALSE), textInput("cb_name", "New name (optional)"),
          go("do_cb", "Create variable")),
        panel("Dummy for a period", pick("du_from", "From", FALSE), pick("du_to", "To", FALSE),
          textInput("du_name", "Name", "crisis"), go("do_du", "Create dummy")),
        panel("Dummy for countries or firms (panel)",
          pick("dg_units", "Units that get the value 1"),
          textInput("dg_name", "Name", "treated_group"), go("do_dg", "Create dummy")),
        panel("Groups to 0/1 variables",
          pick("ct_var", "Column with groups (region, education...)", FALSE), uiOutput("ct_ui"),
          help_p("Survey regression on tab 7 can also use such columns directly.")),
        panel("Rename, drop, shorten", pick("ren_var", "Variable to rename", FALSE),
          textInput("ren_to", "New name"), go("do_ren", "Rename"),
          pick("drop_vars", "Variables to drop"), go("do_drop", "Drop variables"),
          pick("from", "Keep from", FALSE), pick("to", "to", FALSE),
          go("do_sample", "Shorten sample"),
          pick("keep_units", "Countries or firms to keep (panel)"),
          go("do_units", "Keep these units"),
          actionButton("do_dup", "Remove duplicate rows", class = "btn-outline-primary w-100"))),
      panel("Data check", div(class = "wide", uiOutput("check"))),
      panel("Look at a variable", pick("look", NULL, FALSE), plotOutput("look_plot", height = 320)))),
  bslib::nav_panel("3. Fill gaps",
    two(
      tagList(
        panel("Interpolate gaps inside a series", pick("fill_vars", "Variables with gaps"),
          selectInput("fill_m", "Method", INTERP),
          numericInput("fill_max", "Leave gaps longer than this unfilled (periods)", 3, min = 1),
          checkboxInput("fill_over", "Replace the original variable (otherwise a new one is added)",
            FALSE),
          go("do_fill", "Fill gaps"),
          actionButton("cmp_fill", "Compare methods on my data",
            class = "btn-outline-primary w-100")),
        panel("Convert to a higher frequency",
          selectInput("hf_to", "Convert to", c("Quarterly" = 4, "Monthly" = 12)),
          pick("hf_flow", "Variables that add up over the year (GDP, exports)"),
          pick("hf_last", "End-of-period variables (debt stock)"),
          help_p("All other variables are averaged (prices, rates). The converted values always match your original data."),
          go("do_hf", "Convert all variables")),
        panel("Convert to a lower frequency", uiOutput("lf_ui"))),
      panel("Interpolated values", uiOutput("fill_info"), plotOutput("fill_plot", height = 420)),
      uiOutput("fill_cmp"))),
  bslib::nav_panel("4. Extend",
    two(
      panel("Extrapolate beyond the observed data", pick("ext_vars", "Variables"),
        radioButtons("ext_dir", "Direction",
          c("Forward (end of series)" = "forward", "Backward (start of series)" = "backward")),
        numericInput("ext_n", "Extra periods to add beyond the current rows", 0, min = 0, max = 60),
        selectInput("ext_m", "Method", EXTRAP),
        checkboxInput("ext_over", "Replace the original variable (otherwise a new one is added)",
          FALSE),
        go("do_ext", "Extend series"),
        actionButton("cmp_ext", "Compare methods on my data",
          class = "btn-outline-primary w-100 mb-2"),
        help_p("With 0 extra periods, only missing values at the start or end are filled.")),
      panel("Extrapolated values", uiOutput("ext_info"), plotOutput("ext_plot", height = 420),
        uiOutput("ext_tab")),
      uiOutput("ext_cmp"))),
  bslib::nav_panel("5. Plots",
    two(
      tagList(
        panel("Chart", selectInput("pt", "Chart type", NULL), uiOutput("pt_help"),
          selectizeInput("pv", "Variables, in order", NULL, multiple = TRUE,
            options = list(plugins = list("remove_button", "drag_drop"),
              placeholder = "Click to choose")),
          conditionalPanel("input.pt == 'panels'",
            actionButton("pv_all", "Use all variables (up to 16)",
              class = "btn-outline-primary w-100 mb-2"),
            selectInput("p_cols", "Graphs side by side",
              c("Automatic" = 0, "1" = 1, "2" = 2, "3" = 3, "4" = 4)),
            checkboxInput("p_same", "Same vertical scale for all graphs"),
            checkboxInput("p_each", "Different colour for each graph"),
            checkboxInput("p_let", "Label graphs (a), (b), (c)")),
          conditionalPanel("['returns', 'retfreq'].indexOf(input.pt) >= 0",
            selectInput("p_rt", "Type of return", c("Log return (%)" = "none", "Simple return (%)" = "simple",
              "First difference" = "diff"))),
          conditionalPanel("['growth', 'index', 'returns', 'retfreq'].indexOf(input.pt) < 0",
            selectInput("p_tr", "Show the data as",
              c("They are (levels)" = "none", transform_choices(FALSE)))),
          uiOutput("p_every"), uiOutput("pt_panel")),
        colour_panel("p", "Colours"),
        panel("Text", textInput("p_title", "Title"), textInput("p_sub", "Subtitle"),
          textInput("p_src", "Source note"), textInput("p_y", "Vertical axis label")),
        panel("Options",
          textAreaInput("p_ev", "Shade periods, one per line",
            placeholder = "2008 to 2009: Financial crisis", rows = 2),
          checkboxInput("p_log", "Log scale"),
          checkboxInput("p_pts", "Show points (one graph per unit: free scales)"),
          checkboxInput("p_lab", "Name lines at their ends", TRUE),
          sliderInput("p_size", "Text size", 9, 20, 13, 1)),
        panel("Download",
          div(class = "pair", numericInput("p_w", "Width (inches)", 7, 3, 16, .5),
            numericInput("p_h", "Height (inches)", 4.5, 2, 16, .5)),
          div(class = "pair",
            selectInput("p_fmt", "Format",
              c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg", "TIFF" = "tiff")),
            numericInput("p_dpi", "Resolution (dpi)", 300, 72, 1200)),
          downloadButton("dl_plot", "Download chart", class = "btn-primary w-100 mb-2"),
          actionButton("add_plot", "Add chart to the report", class = "btn-outline-primary w-100"))),
      panel("Preview", uiOutput("p_wrap")))),
  bslib::nav_panel("6. Choose method",
    two(
      panel("What do you want to find out?", radioButtons("goal", NULL, GOALS),
        pick("adv_y", "Main (dependent) variable", FALSE), pick("adv_x", "Other variables"),
        go("do_adv", "Suggest methods"),
        help_p("DJiTMetrics tests your data and applies standard textbook rules. The final choice should also follow your theory and the literature.")),
      uiOutput("adv_out"))),
  bslib::nav_panel("7. Analyse",
    two(
      tagList(
        panel("Method", selectizeInput("method", NULL, NULL), uiOutput("form"), go("run", "Run"),
          actionButton("ex_m", "Load practice data for this method",
            class = "btn-outline-primary w-100")),
        uiOutput("res_list"), colour_panel("r", "Colours of the result charts")),
      uiOutput("teach_box"), uiOutput("res"))),
  bslib::nav_panel("8. Report",
    two(
      tagList(
        panel("Results to include", uiOutput("rep_pick"),
          textInput("title", "Report title", "Econometric results"),
          pick("rep_vars", "Variables to describe (up to 10)")),
        panel("Download",
          downloadButton("dl_word", "Word report", class = "btn-primary w-100 mb-2"),
          downloadButton("dl_tex", "Tables in LaTeX", class = "btn-outline-primary w-100 mb-2"),
          uiOutput("xlsx_ui"),
          downloadButton("dl_r", "R code", class = "btn-outline-primary w-100 mb-2"),
          downloadButton("dl_proj", "Save project", class = "btn-outline-primary w-100"),
          help_p(class = "mt-2", "Open a saved project on tab 1 to continue later."))),
      panel("Models side by side (journal table)", uiOutput("cmp_pick"), uiOutput("cmp_opt"),
        uiOutput("cmp_tab"), uiOutput("cmp_btn")),
      panel("Reviewer check",
        help_p("Lists what a referee may ask about your work, before you submit it."),
        actionButton("do_review", "Check my work", class = "btn-primary"), uiOutput("review_out")),
      panel("What was done to the data", uiOutput("notes")),
      panel("R code for your analysis", uiOutput("code")))),
  bslib::nav_panel("9. Validation",
    panel("Can I trust the results?",
      p("DJiTMetrics runs known examples on your computer and compares the results with published values and with other programs."),
      actionButton("do_valid", "Run the checks", class = "btn-primary"),
      help_p(class = "mt-2",
        "This takes about half a minute. You can add the table to your report, for example to show it to a reviewer.")),
    uiOutput("valid_out"), uiOutput("pkg_out")))

cm_server <- function(input, output, session) {
  session$onSessionEnded(stopApp)
  err <- function(m, d = 12) showNotification(m, type = "error", duration = d)
  say <- function(m) showNotification(m, duration = 6)
  rv <- reactiveValues(x = NULL, code = character(), hist = list(), R = list(), n = 0L, cur = NULL,
    fcmp = NULL, ecmp = NULL, adv = NULL, guide = NULL, rev = NULL, valid = NULL, want = NULL,
    pkg = 0, sheets = NULL, up = NULL, last_fill = NULL, last_ext = NULL, pre = NULL,
    stale = character())
  # nothing is installed without a click on the button in this question
  ask_install <- function(pkgs, feature) {
    rv$want <- pkgs
    many <- length(pkgs) > 1
    showModal(modalDialog(title = "Install now?",
      p(paste0("For this step, DJiTMetrics uses ", if (many) paste(length(pkgs), "R packages") else "an R package",
        " that you do not have yet:")),
      p(strong(paste(pkgs, collapse = ", "))),
      p(if (many) "They come" else "It comes", " from CRAN, the official R package store. ",
        "This needs internet and can take a few minutes."),
      footer = tagList(modalButton("Not now"),
        actionButton("do_install", "Yes, install", class = "btn-primary"))))
  }
  observeEvent(input$do_install, {
    removeModal()
    p <- rv$want
    left <- withProgress(message = "Installing packages...",
      detail = "Please wait. Do not close this window.", value = .5,
      tryCatch(cm_install_packages(p, ask = FALSE), error = function(e) p))
    rv$pkg <- rv$pkg + 1
    if (length(left)) err(
      paste0("Could not install: ", paste(left, collapse = ", "),
        ". Check your internet connection and try again."),
      20) else say("Installed. Please press the button again to continue.")
  })
  guard <- function(expr) tryCatch(expr,
    cm_missing_package = function(e) {
      ask_install(e$packages, e$feature)
      NULL
    }, error = function(e) {
      err(conditionMessage(e))
      NULL
    })
  set_x <- function(x, code) {
    old <- if (!is.null(rv$x)) length(rv$x$notes) else 0
    new <- if (old && length(x$notes) >= old) x$notes[-seq_len(old)] else x$notes
    W <- grepl("^Warning", new)
    more <- length(new) - 5
    new <- c(new[W], new[!W])
    for (m in utils::head(new, 5)) showNotification(
      if (nchar(m) > 400) paste0(substr(m, 1, 400), "...") else m,
      type = if (grepl("^Warning", m)) "warning" else "message",
      duration = if (grepl("^Warning", m)) 15 else 6)
    if (more > 0) say(paste(more, "more notes are on tab 8."))
    rv$hist <- utils::tail(
      c(rv$hist, list(list(x = rv$x, code = rv$code, R = rv$R, stale = rv$stale))), 20)
    rv$x <- x
    rv$code <- code
    rv$stale <- names(rv$R)
    rv$fcmp <- rv$ecmp <- rv$adv <- NULL
  }
  act <- function(fn, ...) {
    args <- list(...)
    if (is.null(rv$x)) {
      err("Open some data on tab 1 first.")
      return(invisible(FALSE))
    }
    x <- guard(withProgress(message = "Working...", do.call(fn, c(list(rv$x), args))))
    if (!is.null(x)) set_x(x, c(rv$code, paste0("dat <- ", code_call(fn, args))))
    invisible(!is.null(x))
  }
  start <- function(x, code, auto = TRUE) {
    if (is.null(x)) return(invisible())
    rv$x <- NULL
    rv$R <- list()
    rv$cur <- NULL
    rv$n <- 0L
    rv$last_fill <- rv$last_ext <- NULL
    for (i in c("p_title", "p_sub", "p_src", "p_y")) updateTextInput(session, i, value = "")
    updateTextAreaInput(session, "p_ev", value = "")
    set_x(x, code)
    rv$hist <- list()
    if (!auto) return(invisible())
    if (sum(grepl("^X?(1[6-9]|20|21)[0-9]{2}(_YR[0-9]{4})?$", names(x$data))) >= 3) return(
      wide_dialog())
    g <- guess_time(x$data)
    u <- if (nzchar(g)) guess_id(x$data, g) else ""
    if (nzchar(g)) {
      if (nzchar(u)) act("cm_set_time", column = g, id = u) else act("cm_set_time", column = g)
    } else showNotification(
      "No time column was found. Choose one on tab 1, or continue without one if each row is a person, household or firm seen once.",
      type = "message", duration = 12)
  }
  # --- data
  load_file <- function(sheet = NULL) {
    f <- rv$up
    a <- if (!is.null(sheet)) paste0(", sheet = ", code_arg(sheet)) else ""
    start(guard(cm_import(f$datapath, sheet = if (is.null(sheet)) 1 else sheet, name = f$name)),
      paste0("dat <- cm_import(", code_arg(f$name), a, ")"))
  }
  observeEvent(input$file, {
    rv$up <- input$file
    rv$sheets <- if (grepl("\\.xlsx?$", input$file$name, ignore.case = TRUE)) guard(
      readxl::excel_sheets(input$file$datapath))
    load_file(if (length(rv$sheets) > 1) rv$sheets[1])
  })
  output$sheet_ui <- renderUI(if (length(rv$sheets) > 1) tagList(
    selectInput("sheet", "Sheet", rv$sheets),
    actionButton("do_sheet", "Open this sheet", class = "btn-outline-primary w-100 mb-2")))
  observeEvent(input$do_sheet, load_file(input$sheet))
  open_ex <- function(e) {
    rv$sheets <- NULL
    start(guard(cm_example(e)), paste0("dat <- cm_example(", code_arg(e), ")"))
  }
  observeEvent(input$do_ex, open_ex(input$ex))
  observeEvent(input$set_time,
    if (!nzchar(input$time)) {
      if (is.null(rv$x$time)) say("The data are used without a time column.") else err(
        "Choose the time column. To use the data without one, open the file again.")
    } else if (nzchar(input$unit)) act("cm_set_time", column = input$time, id = input$unit) else
      act("cm_set_time", column = input$time))
  wide_dialog <- function() {
    n <- names(rv$x$data)
    tx <- n[!vapply(rv$x$data, is.numeric, TRUE)]
    k <- function(p) {
      h <- grep(p, tx, ignore.case = TRUE, value = TRUE)
      if (length(h)) h[1] else ""
    }
    showModal(modalDialog(title = "Years are across the columns",
      p("DJiTMetrics can turn them into rows."),
      selectInput("w_u", "Column with countries or firms", c("None" = "", tx),
        k("country.*name|^country|firm|unit")),
      selectInput("w_s", "Column with variable names", c("None" = "", tx),
        k("series.*name|indicator.*name|^series|variable")),
      footer = tagList(modalButton("Cancel"),
        actionButton("do_wide", "Convert", class = "btn-primary"))))
  }
  observeEvent(input$show_wide, if (is.null(rv$x)) err("Open some data first.") else wide_dialog())
  observeEvent(input$do_wide, {
    removeModal()
    if (isTRUE(act("cm_years_to_rows", unit = input$w_u, series = input$w_s))) {
      u <- if (nzchar(input$w_u) && length(unique(rv$x$data[[input$w_u]])) > 1) input$w_u else ""
      if (nzchar(u)) act("cm_set_time", column = "Year", id = u) else act("cm_set_time",
        column = "Year")
    }
  })
  WC <- wb_countries()
  WI <- wb_indicators()
  updateSelectizeInput(session, "wb_c", choices = setNames(WC$code, WC$name))
  updateSelectizeInput(session, "wb_i", choices = setNames(WI$code, WI$label))
  observeEvent(input$wb_group, if (nzchar(input$wb_group)) {
    updateSelectizeInput(session, "wb_c", selected = union(input$wb_c, WB_GROUPS[[input$wb_group]]))
    updateSelectInput(session, "wb_group", selected = "")
  })
  observeEvent(input$do_wb, {
    a <- list(countries = input$wb_c, indicators = input$wb_i, from = input$wb_from,
      to = input$wb_to)
    x <- guard(
      withProgress(message = "Downloading from the World Bank...", do.call(cm_worldbank, a)))
    start(x,
      paste0("dat <- cm_worldbank(",
        paste(names(a), vapply(a, code_arg, ""), sep = " = ", collapse = ", "), ")"),
      FALSE)
  })
  observeEvent(input$undo, {
    n <- length(rv$hist)
    if (!n) return()
    h <- rv$hist[[n]]
    rv$hist <- rv$hist[-n]
    lost <- length(setdiff(names(rv$R), names(h$R)))
    rv$x <- h$x
    rv$code <- h$code
    rv$R <- h$R
    rv$stale <- h$stale
    if (is.null(rv$cur) || !rv$cur %in% names(rv$R)) rv$cur <- utils::tail(names(rv$R), 1)
    if (!length(rv$cur)) rv$cur <- NULL
    rv$fcmp <- rv$ecmp <- rv$adv <- NULL
    say(paste0("Last data step undone.",
      if (lost) paste0(" ", lost, " result(s) made after it were removed.")))
  })
  output$status <- renderUI({
    x <- rv$x
    if (is.null(x)) return("No data yet. Open a file, download data or choose an example on tab 1.")
    l <- period_labels(x)
    e <- sum(unlist(x$flags) > 0)
    tagList(if (is_panel(x)) span(strong(length(units_of(x))), " units"),
      if (is.null(x$time)) span(strong(length(l)), " rows, no time column") else span(
        strong(length(l)), " periods, ", l[1], " to ", l[length(l)],
        if (x$dated) paste0(" (", FREQ_NAMES[[as.character(x$freq)]], ")")),
      span(strong(length(num_vars(x))), " number variables"), span(strong(e), " estimated values"))
  })
  output$undo_ui <- renderUI(if (length(rv$hist)) actionButton("undo", "Undo last data step",
    class = "btn-sm btn-outline-primary"))
  output$grid <- DT::renderDT({
    req(rv$x)
    d <- rv$x$data
    for (v in names(d)) if (is.numeric(d[[v]]) && !identical(v, rv$x$time)) d[[v]] <-
      signif(d[[v]], 7)
    DT::datatable(d, rownames = FALSE, selection = "none",
      options = list(pageLength = 15, dom = "ftip"))
  })
  # --- projects
  load_proj <- function(f) {
    p <- guard(cm_open_project(f))
    if (is.null(p)) return()
    rv$x <- NULL
    rv$hist <- list()
    rv$R <- p$results
    rv$n <- p$n
    rv$cur <- utils::tail(names(p$results), 1)
    if (!length(rv$cur)) rv$cur <- NULL
    rv$x <- p$x
    rv$code <- p$code
    rv$stale <- character()
    say("Project opened.")
  }
  observeEvent(input$proj, load_proj(input$proj$datapath))
  ap <- autosave_path()
  had <- file.exists(ap)
  resumed <- reactiveVal(FALSE)
  output$resume <- renderUI(if (had && !resumed() && is.null(rv$x)) panel("Continue",
    p(class = "help", "Your last session was saved on ",
      format(file.mtime(ap), "%d %B %Y at %H:%M"), "."),
    go("do_resume", "Continue last session")))
  observeEvent(input$do_resume, {
    load_proj(ap)
    resumed(TRUE)
  })
  save_state <- debounce(reactive(list(rv$x, rv$R)), 1500)  # the session is saved only if the user has ticked the box; clearing it deletes the saved session
  observeEvent(input$keep,
    {
      d <- dirname(ap)
      if (isTRUE(input$keep)) {
        dir.create(d, FALSE, TRUE)
        writeLines("The user agreed to keep the last session here.", consent_path())
      } else {
        unlink(c(consent_path(), ap))
        resumed(TRUE)
      }
    },
    ignoreInit = TRUE)
  observeEvent(list(save_state(), input$keep),
    if (!is.null(rv$x) && file.exists(consent_path())) tryCatch(
      { cm_save_project(ap, rv$x, rv$R, rv$code, rv$n) }, error = function(e) NULL))
  # --- choices follow the data
  upd <- function(id, ch, sel = NULL, blank = FALSE) {
    cur <- isolate(input[[id]])
    keep <- intersect(cur, ch)
    if (!length(keep)) keep <- sel
    updateSelectizeInput(session, id, choices = if (blank) c("None" = "", ch) else ch,
      selected = if (is.null(keep)) character(0) else keep)
  }
  observeEvent(rv$x, {
    x <- rv$x
    if (is.null(x)) return()
    nv <- num_vars(x)
    all <- names(x$data)
    updateSelectizeInput(session, "time",
      choices = c("None (each row is a separate person or firm)" = "", all),
      selected = if (is.null(x$time)) guess_time(x$data) else x$time)
    updateSelectizeInput(session, "unit", choices = c("None" = "", all),
      selected = if (is_panel(x)) x$pid else "")
    txt <- setdiff(all[!vapply(x$data, is.numeric, TRUE)], c(x$time, x$pid))
    upd("num_vars", txt, txt)
    for (i in c("miss_vars", "tr_vars", "hf_flow", "hf_last", "adv_x", "rep_vars")) upd(i, nv)
    for (i in c("out_var", "look", "adv_y", "cb_a", "cb_b", "g_y")) upd(i, nv, nv[1])
    upd("g_x", nv)
    upd("ct_var", {
      k <- setdiff(all, c(x$time, x$pid))
      k[vapply(k,
        function(z) {
          u <- length(unique(stats::na.omit(x$data[[z]])))
          u > 1 && u <= 40
        },
        TRUE)]
    })
    upd("ren_var", all, nv[1])
    upd("drop_vars", setdiff(all, c(x$time, x$pid)))
    r <- lapply(nv,
      function(v) if (is_panel(x)) max(apply(as_wide(x, v), 2, function(z) runs_na(z)$inner)) else
        runs_na(x$data[[v]])$inner)
    gap <- nv[unlist(r) > 0]
    updateSelectizeInput(session, "fill_vars", choices = gap, selected = gap)
    upd("ext_vars", nv)
    l <- period_labels(x)
    for (i in c("from", "du_from")) updateSelectizeInput(session, i, choices = l, selected = l[1],
      server = length(l) > 500)
    for (i in c("to", "du_to")) updateSelectizeInput(session, i, choices = l,
      selected = l[length(l)], server = length(l) > 500)
    for (i in c("keep_units", "dg_units")) updateSelectizeInput(session, i,
      choices = if (is_panel(x)) units_of(x) else character())
    pc <- plot_choices(is_panel(x))
    cp <- isolate(input$pt)
    updateSelectInput(session, "pt", choices = pc,
      selected = if (isTRUE(cp %in% unlist(pc))) cp else unlist(pc)[[1]])
    upd("pv", nv, nv[1])
    mc <- method_choices(is_panel(x))
    cm <- isolate(input$method)
    updateSelectizeInput(session, "method", choices = mc,
      selected = if (isTRUE(cm %in% unlist(mc))) cm else "summary")
  })
  observeEvent(rv$x$freq,
    updateSelectInput(session, "hf_to",
      choices = c("Quarterly" = 4, "Monthly" = 12)[c(4, 12) > rv$x$freq]))
  # --- clean
  observeEvent(input$do_num, act("cm_to_numeric", vars = input$num_vars, decimal = input$dec))
  observeEvent(input$do_miss, act("cm_set_missing", vars = input$miss_vars, value = input$miss_val))
  outl <- reactive({
    req(rv$x, input$out_var, input$out_var %in% num_vars(rv$x))
    cm_outliers(rv$x, input$out_var)
  })
  output$out_ui <- renderUI({
    o <- outl()
    if (!nrow(o)) return(help_p("No outliers detected in this variable."))
    o <- utils::head(o, 60)
    tagList(
      div(class = "scroll",
        checkboxGroupInput("out_p", "Possible outliers",
          setNames(o$Period,
            paste0(o$Period, ": ", sig(o$Value), " (neighbours suggest ", sig(o$Suggested), ")")))),
      selectInput("out_how", "For ticked periods",
        c("Set to missing, then interpolate on tab 3" = "missing",
          "Replace with the suggested value" = "replace")),
      go("do_out", "Apply"))
  })
  observeEvent(input$do_out,
    act("cm_treat_outliers", var = input$out_var, periods = input$out_p, how = input$out_how))
  observeEvent(input$do_tr, act("cm_transform", vars = input$tr_vars, how = input$tr_how))
  observeEvent(input$do_cb,
    act("cm_combine", a = input$cb_a, b = input$cb_b, how = input$cb_how, name = input$cb_name))
  observeEvent(input$do_du,
    act("cm_dummy", from = input$du_from, to = input$du_to, name = input$du_name))
  observeEvent(input$do_dg, act("cm_dummy_units", units = input$dg_units, name = input$dg_name))
  observeEvent(input$do_ren,
    if (nzchar(trimws(input$ren_to)) && act("cm_rename", from = input$ren_var, to = input$ren_to)) updateTextInput(
      session, "ren_to", value = ""))
  observeEvent(input$do_drop,
    if (length(input$drop_vars)) act("cm_select", vars = setdiff(names(rv$x$data), input$drop_vars)))
  observeEvent(input$do_dup, act("cm_drop_duplicates"))
  observeEvent(input$do_sample, act("cm_sample", from = input$from, to = input$to))
  observeEvent(input$do_units, act("cm_keep_units", units = input$keep_units))
  output$check <- renderUI({
    req(rv$x)
    d <- cm_check(rv$x)
    html_table(fmt_num_df(d[setdiff(names(d), c("Observed", "Missing", "Estimated"))]))
  })
  output$look_plot <- renderPlot(
    {
      req(rv$x, input$look, input$look %in% num_vars(rv$x))
      plot_series(rv$x, input$look)
    },
    res = 96)
  # --- fill
  gaps_in <- function(x, k) vapply(num_vars(x),
    function(v) if (is_panel(x)) sum(apply(as_wide(x, v), 2, function(z) {
      r <- runs_na(z)
      if (r$lead == length(z)) 0 else r[[k]]
    })) else runs_na(x$data[[v]])[[k]] + 0,
    1)
  observeEvent(input$do_fill, {
    before <- names(rv$x$data)
    v <- input$fill_vars
    mg <- if (is.na(input$fill_max)) Inf else input$fill_max
    if (isTRUE(act("cm_interpolate", vars = v, method = input$fill_m, max_gap = mg,
      overwrite = input$fill_over))) rv$last_fill <- if (input$fill_over) v else setdiff(
        names(rv$x$data), before)
  })
  observeEvent(input$cmp_fill, {
    v <- input$fill_vars
    if (!length(v)) return(err("Choose a variable first."))
    r <- guard(cm_compare_interpolation(rv$x, v[1]))
    if (!is.null(r)) rv$fcmp <- list(v = v[1], r = r)
  })
  cmp_table <- function(r) {
    d <- r[, 1:3]
    names(d) <- c("Method", "Typical error (RMSE)", "Average error (MAE)")
    d[2:3] <- lapply(d[2:3], function(z) formatC(z, digits = 4, format = "g"))
    tagList(html_table(d),
      if (!is.null(attr(r, "units"))) help_p(class = "mt-2", "Averaged over ", attr(r, "units"),
        " units. Errors are shares of each unit's standard deviation."))
  }
  output$fill_cmp <- renderUI({
    f <- rv$fcmp
    req(f)
    panel(paste("Method comparison for", f$v),
      help_p("Known values were hidden in turn (gaps of ", attr(f$r, "gap"), " period(s), ",
        attr(f$r, "tests"),
        " tests) and each method tried to recover them. Smaller errors are better; the best is first. Small differences do not matter."),
      cmp_table(f$r))
  })
  shown <- function(sel, last, flag) {
    nv <- num_vars(rv$x)
    v <- intersect(c(last, sel), nv)
    if (!length(v)) v <- nv[vapply(nv, function(z) any(rv$x$flags[[z]] == flag), TRUE)]
    utils::head(v, 6)
  }
  output$fill_info <- renderUI({
    req(rv$x, length(num_vars(rv$x)) > 0)
    g <- gaps_in(rv$x, "inner")
    if (all(g == 0)) msg("good", "There are no gaps left inside any series.") else msg("info",
      "Gaps remain in: ", paste0(names(g)[g > 0], " (", g[g > 0], ")", collapse = ", "), ".")
  })
  output$fill_plot <- renderPlot(
    {
      req(rv$x)
      v <- shown(input$fill_vars, rv$last_fill, 1L)
      validate(need(length(v) > 0, "Choose a variable to see it here."))
      plot_series(rv$x, v)
    },
    res = 96)
  observeEvent(input$do_hf, {
    both <- intersect(input$hf_flow, input$hf_last)
    if (length(both)) return(err(paste(both[1], "is in both lists. Choose one.")))
    act("cm_to_higher_frequency", to = as.numeric(input$hf_to), flows = as.character(input$hf_flow),
      last = as.character(input$hf_last))
  })
  # --- extend
  observeEvent(input$do_ext, {
    before <- names(rv$x$data)
    v <- input$ext_vars
    if (isTRUE(act("cm_extrapolate", vars = v, method = input$ext_m, direction = input$ext_dir,
      periods = input$ext_n, overwrite = input$ext_over))) {
      rv$last_ext <- if (input$ext_over) v else setdiff(names(rv$x$data), before)
      updateNumericInput(session, "ext_n", value = 0)
    }
  })
  observeEvent(input$cmp_ext, {
    v <- input$ext_vars
    if (!length(v)) return(err("Choose a variable first."))
    k <- if (input$ext_dir == "forward") "trail" else "lead"
    h <- if (is_panel(rv$x)) max(apply(as_wide(rv$x, v[1]), 2, function(z) runs_na(z)[[k]])) else
      runs_na(rv$x$data[[v[1]]])[[k]]
    h <- max(1, input$ext_n + h, na.rm = TRUE)
    r <- withProgress(message = "Testing methods...",
      guard(cm_compare_extrapolation(rv$x, v[1], h, input$ext_dir)))
    if (!is.null(r)) rv$ecmp <- list(v = v[1], r = r)
  })
  output$ext_cmp <- renderUI({
    f <- rv$ecmp
    req(f)
    panel(paste("Method comparison for", f$v),
      help_p("Each method predicted ", attr(f$r, "h"), " period(s) ahead from ", attr(f$r, "tests"),
        " earlier dates, and the predictions were compared with what happened. Smaller errors are better; the best is first."),
      cmp_table(f$r))
  })
  output$ext_info <- renderUI({
    req(rv$x, length(num_vars(rv$x)) > 0)
    a <- gaps_in(rv$x, "lead")
    b <- gaps_in(rv$x, "trail")
    a <- names(a)[a > 0]
    b <- names(b)[b > 0]
    msg("info", if (length(a)) paste0("Missing at the start: ", paste(a, collapse = ", "), ". "),
      if (length(b)) paste0("Missing at the end: ", paste(b, collapse = ", "), ". "),
      if (!length(c(a, b))) "No series has missing values at its start or end. ",
      "Extrapolated values are predictions, not data.")
  })
  output$ext_plot <- renderPlot(
    {
      req(rv$x)
      v <- shown(input$ext_vars, rv$last_ext, 2L)
      validate(need(length(v) > 0, "Choose a variable to see it here."))
      plot_series(rv$x, v, rv$x$bands)
    },
    res = 96)
  output$ext_tab <- renderUI({
    req(rv$x$bands)
    b <- rv$x$bands
    b <- b[names(b) %in% num_vars(rv$x)]
    tagList(lapply(names(b), function(v) {
      d <- utils::head(b[[v]][setdiff(names(b[[v]]), "row")], 60)
      for (i in c("Estimate", "Lower_95", "Upper_95")) d[[i]] <- sig(d[[i]])
      names(d) <- sub("_95", " 95%", names(d))
      tagList(strong(v), html_table(d))
    }))
  })
  # --- plots
  PT <- reactive({
    req(rv$x, input$pt)
    PLOTS[[input$pt]]
  })
  output$pt_help <- renderUI({
    n <- PT()[[3]]
    help_p(PT()[[4]], " Needs ",
      if (length(n) == 1) paste(n, if (n == 1) "variable." else "variables.") else paste(min(n),
        "to", max(n), "variables."))
  })
  output$pt_panel <- renderUI({
    x <- req(rv$x)
    if (!is_panel(x)) return(NULL)
    l <- period_labels(x)
    t <- req(input$pt)
    tagList(
      nm_pick("p_units", "Highlight or keep units (optional)", TRUE, units_of(x),
        isolate(input$p_units)),
      if (t %in% c("rank", "bubble", "dumbbell", "slope")) selectInput("p_p1",
        if (t %in% c("dumbbell", "slope")) "First period" else "Period",
        c(if (t == "rank") c("Average of all periods" = ""), l),
        if (t %in% c("dumbbell", "slope")) l[1] else if (t == "rank") "" else l[length(l)]),
      if (t %in% c("dumbbell", "slope")) selectInput("p_p2", "Second period", l, l[length(l)]))
  })
  output$p_every <- renderUI({
    ch <- lower_choices(req(rv$x))
    if (!length(ch) || identical(input$pt, "retfreq")) return(NULL)
    tagList(
      selectInput("p_ev2", "Frequency", c("As in my data" = "", ch), isolate(input$p_ev2)),
      conditionalPanel("input.p_ev2 != ''",
        selectInput("p_evh", "Value of each period",
          c("Last value (prices, indices)" = "last", "Average (rates)" = "average",
            "Sum (volumes)" = "sum"), isolate(input$p_evh))))
  })
  output$lf_ui <- renderUI({
    ch <- lower_choices(req(rv$x))
    if (!length(ch)) return(help_p(
      "For data with dates, such as daily to monthly or monthly to annual. Your data cannot be converted further."))
    nv <- num_vars(rv$x)
    tagList(selectInput("lf_to", "Convert to", ch),
      nm_pick("lf_avg", "Variables to average (interest rates)", TRUE, nv),
      nm_pick("lf_sum", "Variables to add up (trading volume)", TRUE, nv),
      help_p("All other variables take the last value of each period, as is usual for prices. Convert prices first, and create returns afterwards."),
      go("do_lf", "Convert all variables"))
  })
  observeEvent(input$do_lf, do.call(act, c(list("cm_to_lower_frequency", to = input$lf_to),
    if (length(input$lf_avg)) list(averages = input$lf_avg),
    if (length(input$lf_sum)) list(sums = input$lf_sum))))
  # --- colours
  colours <- function(id) {
    k <- function(z) input[[paste0(id, "_", z)]]
    own <- c("#24579e", "#d98e04", "#5b8c2a", "#c0392b", "#7a5195", "#1f9a8a", "#c2577a", "#2f86b8")
    g <- function(w, i) vapply(i, function(j) if (is.null(z <- k(paste0(w, j)))) own[j] else z, "")
    pal <- if (is.null(k("pal"))) "Vivid" else if (k("pal") == OWN) g("c", 1:8) else k("pal")
    heat <- if (is.null(k("heat"))) "Blue" else if (k("heat") == OWN) g("h", 1) else k("heat")
    dv <- if (is.null(k("div"))) "Blue to red" else if (k("div") == OWN) g("d", c(1, 4)) else k("div")
    a <- list()
    if (!identical(pal, "Vivid")) a$palette <- pal
    if (!identical(heat, "Blue")) a$heat <- heat
    if (!identical(dv, "Blue to red")) a$diverging <- dv
    a
  }
  swatch <- function(z, join = FALSE) div(class = "swatch", `aria-hidden` = "true",
    if (join) div(style = paste0("flex:1;background:linear-gradient(90deg,", paste(z, collapse = ","), ")")) else
      lapply(z, function(q) div(style = paste0("flex:1;margin-right:3px;background:", q))))
  lapply(c("p", "r"), function(id) {
    w <- function(n, d) if (is.null(z <- colours(id)[[n]])) d else z
    output[[paste0(id, "_sw1")]] <- renderUI(swatch(pick_palette(w("palette", "Vivid"))))
    output[[paste0(id, "_sw2")]] <- renderUI(swatch(pick_ramp(w("heat", "Blue")), TRUE))
    output[[paste0(id, "_sw3")]] <- renderUI(swatch(pick_diverging(w("diverging", "Blue to red")), TRUE))
  })
  rcol <- function(g) do.call(recolour, c(list(g), colours("r")))
  pargs <- reactive({
    x <- req(rv$x)
    t <- req(input$pt)
    n <- PLOTS[[t]][[3]]
    v <- intersect(input$pv, num_vars(x))
    validate(need(length(v) >= min(n),
      paste("Choose", if (min(n) == 1) "a variable." else paste("at least", min(n), "variables."))))
    v <- utils::head(v, max(n))
    a <- list(type = t, vars = v)
    if (is_panel(x)) {
      u <- intersect(input$p_units, units_of(x))
      if (length(u)) a$units <- u
      if (t %in% c("rank", "bubble", "dumbbell", "slope")) {
        l <- period_labels(x)
        if (isTRUE(input$p_p1 %in% l)) a$period <- input$p_p1
        if (t %in% c("dumbbell", "slope") && isTRUE(input$p_p2 %in% l)) a$period2 <- input$p_p2
      }
    }
    for (i in list(c("title", "p_title"), c("subtitle", "p_sub"), c("source", "p_src"),
      c("ylab", "p_y"), c("events", "p_ev"))) {
      z <- input[[i[2]]]
      if (!is.null(z) && nzchar(trimws(z))) a[[i[1]]] <- z
    }
    tr <- if (t %in% c("returns", "retfreq")) input$p_rt else if (!t %in% c("growth", "index")) input$p_tr
    if (length(tr) && !tr %in% c("", "none")) a$transform <- tr
    if (t != "retfreq" && isTRUE(input$p_ev2 %in% lower_choices(x))) {
      a$every <- input$p_ev2
      if (isTRUE(input$p_evh %in% c("average", "sum"))) a$every_how <- input$p_evh
    }
    if (isTRUE(input$p_log)) a$log_scale <- TRUE
    if (isTRUE(input$p_pts)) a$points <- TRUE
    if (!isTRUE(input$p_lab)) a$end_labels <- FALSE
    a <- c(a, colours("p"))
    if (input$p_size != 13) a$size <- input$p_size
    if (t == "panels") {
      if (!input$p_cols %in% c("", "0")) a$columns <- as.numeric(input$p_cols)
      if (isTRUE(input$p_same)) a$same_scale <- TRUE
      if (isTRUE(input$p_each)) a$colours <- TRUE
      if (isTRUE(input$p_let)) a$letters <- TRUE
    }
    a
  }) |> debounce(500)
  pobj <- reactive(tryCatch(do.call(cm_plot, c(list(rv$x), pargs())),
    shiny.silent.error = function(e) stop(e),
    error = function(e) validate(need(FALSE, conditionMessage(e)))))
  psz <- reactive({
    w <- input$p_w
    h <- input$p_h
    ok <- function(z, d) if (is.null(z) || is.na(z) || z < 2 || z > 16) d else z
    c(ok(w, 7), ok(h, 4.5))
  }) |> debounce(500)
  observeEvent(input$pv_all,
    updateSelectizeInput(session, "pv", selected = utils::head(num_vars(req(rv$x)), 16)))
  # multiple line graphs need a taller figure; other charts go back to the usual height
  auto_h <- reactiveVal(4.5)
  observeEvent(list(input$pt, length(input$pv), input$p_cols), {
    h <- if (identical(input$pt, "panels")) ceiling(
      2 * multi_layout(max(1, min(16, length(input$pv))), as.numeric(input$p_cols))[["height"]]) /
      2 else if (identical(input$pt, "retfreq")) 7.5 else if (identical(input$pt, "returns")) 5.5 else 4.5
    if (h != auto_h()) {
      auto_h(h)
      updateNumericInput(session, "p_h", value = h)
    }
  })
  output$p_wrap <- renderUI(div(class = "out",
    plotOutput("p_prev", width = paste0(psz()[1] * 110, "px"),
      height = paste0(psz()[2] * 110, "px"))))
  output$p_prev <- renderPlot(suppressWarnings(print(pobj())), res = 110)
  output$dl_plot <- downloadHandler(function() paste0("chart_", input$pt, ".", input$p_fmt),
    function(file) {
      f <- tempfile(fileext = paste0(".", input$p_fmt))
      cm_save_plot(pobj(), f, psz()[1], psz()[2], if (is.na(input$p_dpi)) 300 else input$p_dpi)
      file.copy(f, file, overwrite = TRUE)
    })
  observeEvent(input$add_plot, {
    g <- guard(pobj())
    a <- guard(pargs())
    if (!is.null(g)) {
      if (a$type == "panels") attr(g, "cm_height") <- min(9, 7 * psz()[2] / psz()[1])
      t <- if (nzchar(input$p_title)) input$p_title else PLOTS[[input$pt]][[1]]
      r <- new_result(paste("Chart:", t), plots = setNames(list(g), t),
        sample = period_labels(rv$x)[c(1, n_periods(rv$x))])
      r$method <- "plot"
      add_result(r, code_call("cm_plot", a), plot = TRUE)
      say("Chart added to the report.")
    }
  })
  output$ct_ui <- renderUI({
    x <- req(rv$x)
    v <- req(input$ct_var)
    req(v %in% names(x$data))
    z <- sort(unique(stats::na.omit(x$data[[v]])))
    z <- as.character(z)
    z <- z[nzchar(trimws(z))]
    tagList(selectInput("ct_ref", "Compare with this group", setNames(z, value_names(x, v, z))),
      go("do_ct", "Create variables"))
  })
  observeEvent(input$do_ct,
    act("cm_category_dummies", var = input$ct_var, reference = input$ct_ref))
  output$var_labels <- renderUI({
    l <- req(rv$x)$labels
    l <- l$var[names(l$var) %in% names(rv$x$data)]
    if (length(l)) panel("Variable descriptions",
      div(class = "scroll", html_table(data.frame(Variable = names(l), Description = unlist(l)))))
  })
  # --- guide
  observeEvent(input$do_guide, {
    if (is.null(rv$x)) return(err("Open some data on tab 1 first."))
    xs <- setdiff(input$g_x, input$g_y)
    a <- withProgress(message = "Testing your data...",
      guard(cm_advise(rv$x, input$g_y, xs, input$g_goal)))
    if (!is.null(a)) rv$guide <- list(y = input$g_y, x = xs, goal = input$g_goal, a = a)
  })
  guide <- reactive({
    g <- rv$guide
    if (is.null(g) || is.null(rv$x) || !all(c(g$y, g$x) %in% num_vars(rv$x))) return(NULL)
    tryCatch(cm_guide(rv$x, g$y, g$x, g$goal, rv$R[setdiff(names(rv$R), rv$stale)], g$a),
      error = function(e) NULL)
  })
  output$guide_out <- renderUI({
    S <- guide()
    if (is.null(S)) return(panel("Your plan",
      help_p("Choose your question and variables, then press Make my plan. You will get the steps in order, from checking the data to writing the report.")))
    nx <- which(!S$Done)[1]
    tagList(
      panel("Your plan", help_p(sum(S$Done), " of ", nrow(S), " steps done."),
        lapply(seq_len(nrow(S)),
          function(i) div(class = "sug",
            div(strong(paste0(i, ". ", S$Step[i])), " ",
              if (S$Done[i]) span(class = "ok", "Done") else if (i == nx) span(class = "bad",
                "Next"),
              p(class = "help", S$What[i])),
            if (nzchar(S$action[i])) tags$button(type = "button",
              class = paste("btn btn-sm", if (i == nx) "btn-primary" else "btn-outline-primary"),
              onclick = sprintf("Shiny.setInputValue('g_act','%s|%s',{priority:'event'})",
                S$action[i], S$id[i]),
              if (S$Done[i] && S$action[i] == "run") "Run again" else S$label[i])))),
      panel("What the tests found", html_table(rv$guide$a$facts)))
  })
  observeEvent(input$g_act, {
    k <- strsplit(input$g_act, "|", fixed = TRUE)[[1]]
    g <- rv$guide
    if (k[1] == "tab") return(bslib::nav_select("tab", k[2]))
    if (k[1] == "open") {
      rv$pre <- list(m = k[2], y = g$y, x = g$x)
      updateSelectizeInput(session, "method", selected = k[2])
      return(bslib::nav_select("tab", "7. Analyse"))
    }
    a <- default_args(k[2], rv$x, g$y, g$x)
    fn <- METHODS[[k[2]]]$fn
    r <- withProgress(message = "Estimating...", detail = METHODS[[k[2]]]$label, value = .5,
      guard(suppressWarnings(cm_run(rv$x, fn, a))))
    if (!is.null(r)) {
      add_result(r, paste0("cm_run(dat, \"", fn, "\", ", code_arg(a), ")"))
      say(paste0(r$title, " is ready on tab 7. ", if (length(r$text)) r$text[1]))
    }
  })
  # --- adviser
  observeEvent(input$do_adv, {
    if (is.null(rv$x)) return(err("Open some data on tab 1 first."))
    a <- withProgress(message = "Testing your data...",
      guard(cm_advise(rv$x, input$adv_y, setdiff(input$adv_x, input$adv_y), input$goal)))
    if (!is.null(a)) rv$adv <- c(a, list(y = input$adv_y, x = setdiff(input$adv_x, input$adv_y)))
  })
  output$adv_out <- renderUI({
    a <- rv$adv
    if (is.null(a)) return(panel("Suggestions",
      help_p("Choose your question and variables, then press Suggest methods.")))
    m <- a$methods
    tagList(
      panel("Suggested methods",
        lapply(seq_len(nrow(m)),
          function(i) div(class = "sug",
            div(strong(m$Method[i]), " ",
              span(class = if (m$Fit[i] == "Best fit") "ok" else "help", m$Fit[i]),
              p(class = "help", m$Why[i])),
            actionButton(paste0("use_", m$id[i]), "Use", class = "btn-sm btn-outline-primary",
              onclick = sprintf("Shiny.setInputValue('use_m','%s',{priority:'event'})", m$id[i]))))),
      panel("What the tests found", html_table(a$facts)))
  })
  observeEvent(input$use_m, {
    rv$pre <- list(m = input$use_m, y = rv$adv$y, x = rv$adv$x)
    updateSelectizeInput(session, "method", selected = input$use_m)
    bslib::nav_select("tab", "7. Analyse")
  })
  # --- analyse: the form is built from the registry
  fid <- function(m, a) paste0("m_", m, "_", a)
  output$form <- renderUI({
    x <- req(rv$x)
    m <- req(input$method)
    S <- METHODS[[m]]
    req(S)
    nv <- num_vars(x)
    l <- period_labels(x)
    pre <- rv$pre
    use <- !is.null(pre) && pre$m == m
    fr <- as.character(x$freq)
    auto <- list(control = if (!x$dated) 20 else c("1" = 5, "4" = 8, "12" = 12)[[fr]],
      max_lag = c("1" = if (m %in% c("granger", "var", "johansen")) 3 else 2,
        "4" = if (m %in% c("granger", "var", "johansen")) 6 else 4,
        "12" = if (m %in% c("ardl", "nardl")) 6 else 12)[[fr]])
    if (!x$dated) auto$max_lag <- 5
    lapply(S$inputs, function(i) {
      id <- fid(m, i$arg)
      old <- isolate(input[[id]])
      lab <- i$label
      switch(i$k,
        vars = {
          sel <- intersect(old, nv)
          if (use) sel <- if (i$arg == "y") pre$y else if (i$arg == "vars") c(pre$y, pre$x) else
            if (i$arg %in% c("xvars", "asym")) pre$x else if (i$arg %in% names(pre)) pre[[i$arg]] else
            if (i$arg == "cause") utils::head(pre$x, 1) else if (i$arg == "effect") pre$y else
            if (i$arg == "shock") utils::tail(pre$x, 1) else if (i$arg == "xvar") utils::head(
              pre$x, 1) else if (i$arg == "returns") pre$y else sel
          nm_pick(id, lab, i$multi, nv, sel, isTRUE(i$ordered))
        },
        select = selectInput(id, lab, i$ch, old),
        checks = checkboxGroupInput(id, lab, i$ch, if (is.null(old)) i$def else old),
        num = numericInput(id, lab,
          if (!is.null(old) && !is.na(old)) old else if (identical(i$def, "auto")) auto[[i$arg]] else
            i$def,
          i$min, i$max, i$step),
        check = checkboxInput(id, lab, if (is.null(old)) i$def else old),
        text = textInput(id, lab, if (is.null(old)) i$def else old),
        cols = nm_pick(id, lab, i$multi, setdiff(names(x$data), x$time),
          if (use && i$arg %in% names(pre)) pre[[i$arg]] else intersect(old, names(x$data))),
        unit = nm_pick(id, lab, isTRUE(i$multi), if (is_panel(x)) units_of(x), old),
        period = if (isTRUE(i$opt)) selectizeInput(id, lab, c("Not needed" = "", l),
          if (is.null(old)) "" else old) else if (length(l) > 1000) textInput(id,
            paste(lab, "(as in the time column)"), if (is.null(old)) "" else old) else
          selectizeInput(id, lab, l, if (is.null(old)) l[ceiling(length(l) * .7)] else old))
    })
  })
  form_args <- function(m) {
    a <- list()
    for (i in METHODS[[m]]$inputs) {
      v <- input[[fid(m, i$arg)]]
      if (i$k %in% c("vars", "cols")) {
        v <- v[nzchar(v)]
        if (!length(v)) {
          if (i$req) stop2("Please choose: ", i$label, ".")
          next
        }
      } else if (i$k %in% c("unit", "period")) {
        v <- v[nzchar(v)]
        if (!length(v)) {
          if (isTRUE(i$opt)) next
          stop2("Please choose: ", i$label, ".")
        }
      } else if (i$k == "checks") { if (!length(v)) stop2("Please choose: ", i$label, ".") } else
        if (i$k == "select") {
        if (isTRUE(i$num)) v <- as.numeric(v)
        if (isTRUE(i$logical)) v <- v == "TRUE"
      } else if (i$k == "num") {
        if (is.null(v) || is.na(v)) stop2("Please fill in: ", i$label, ".")
      } else if (i$k == "text") {
        if (is.null(v) || !nzchar(trimws(v))) next
        if (identical(i$parse, "string")) {
          a[[i$arg]] <- trimws(v)
          next
        }
        z <- strsplit(trimws(v), "[,; ]+")[[1]]
        v <- suppressWarnings(as.numeric(z))
        if (anyNA(v)) stop2(i$label, ": please type numbers separated by commas.")
      }
      a[[i$arg]] <- v
    }
    a
  }
  add_result <- function(r, code, plot = FALSE) {
    rv$n <- rv$n + 1L
    id <- paste0("r", rv$n)
    r$id <- id
    rv$R[[id]] <- r
    if (!plot) rv$cur <- id
    rv$code <- c(rv$code, paste0(id, " <- ", code))
    id
  }
  observeEvent(input$run, {
    if (is.null(rv$x)) return(err("Open some data on tab 1 first."))
    m <- input$method
    fn <- METHODS[[m]]$fn
    a <- guard(form_args(m))
    if (is.null(a)) return()
    r <- withProgress(message = "Estimating...", detail = METHODS[[m]]$label, value = .5,
      guard(suppressWarnings(cm_run(rv$x, fn, a))))
    if (!is.null(r)) {
      rv$pre <- NULL
      add_result(r, paste0("cm_run(dat, \"", fn, "\", ", code_arg(a), ")"))
    }
  })
  observeEvent(input$ex_m,
    showModal(modalDialog(title = "Load practice data?",
      p("This replaces the data that are open now, and clears your results. Save your project on tab 8 first if you need them."),
      footer = tagList(modalButton("Cancel"),
        actionButton("ex_ok", "Load practice data", class = "btn-primary")))))
  observeEvent(input$ex_ok, {
    removeModal()
    m <- input$method
    if (is.null(m) || is.null(METHODS[m][[1]])) return(err("Choose a method first."))
    e <- METHODS[[m]]$example
    open_ex(e)
    if (e == "employment") act("cm_transform", vars = c("Employment", "Wage", "Capital", "Output"),
      how = "log")
    P <- list(dy2012 = list("SP500", c("R_10Y", "DJUBSCOM", "USDX")), denmark = list("LRM", c("LRY", "IBO")), stocks = list("DAX", c("SMI", "CAC", "FTSE")),
      investment = list("Investment", c("Value", "Capital")),
      employment = list("ln_Employment", c("ln_Wage", "ln_Capital")),
      policy = list("Enrolment", if (m == "pvar") "Income" else character()),
      scholarship = list("First_year_grade",
        if (m == "ml") c("Entrance_score", "Received_scholarship", "Family_income") else character()),
      birthweight = list("Low_weight", c("Mother_age", "Mother_weight", "Smokes", "Hypertension")))[[
        e]]
    if (m == "did2") {
      act("cm_dummy", from = "2010", to = "2016", name = "After")
      act("cm_keep_units", units = sprintf("State %02d", c(11:18, 25:40)))
      act("cm_dummy_units", units = sprintf("State %02d", 11:18), name = "Group")
    }
    rv$pre <- c(list(m = m, y = P[[1]], x = P[[2]]),
      list(did = list(treat = "Policy"), did2 = list(group = "Group", post = "After"),
        rdd = list(running = "Entrance_score", treat = "Received_scholarship"),
        survey = list(categories = "Race"))[[m]])
  })
  output$res_list <- renderUI({
    if (!length(rv$R)) return(NULL)
    n <- names(rv$R)
    panel("Results so far",
      radioButtons("cur", NULL,
        setNames(n,
          vapply(n,
            function(i) paste0(rv$R[[i]]$title,
              if (i %in% rv$stale) " (before the last data change)" else ""),
            "")),
        rv$cur),
      actionButton("del", "Remove this result", class = "btn-sm btn-outline-primary"))
  })
  observeEvent(input$cur, rv$cur <- input$cur)
  observeEvent(input$del, {
    i <- rv$cur
    rv$R[[i]] <- NULL
    rv$code <- rv$code[!startsWith(rv$code, paste0(i, " <- "))]
    rv$cur <- utils::tail(names(rv$R), 1)
    if (!length(rv$cur)) rv$cur <- NULL
  })
  output$teach_box <- renderUI({
    m <- input$method
    if (!isTRUE(input$teach) || is.null(rv$x) || !nzchar(m)) return(NULL)
    S <- METHODS[[m]]
    panel(S$label,
      div(class = "teachgrid",
        lapply(
          list(c("What it does", S$what), c("When to use it", S$when), c("How to read it", S$read),
            c("Common mistake", S$mistake)),
          function(z) div(strong(z[1]), p(z[2])))))
  })
  cur <- reactive({
    i <- rv$cur
    if (is.null(i)) NULL else rv$R[[i]]
  })
  vd <- c(good = "good", warn = "warn")
  # separate ids for tall and normal charts, so each output keeps one size
  tall <- function(n) grepl(
    "Time-varying causality|Impulse|network|map|slopes|coherence|Net trans|other choices", n)
  output$res <- renderUI({
    r <- cur()
    if (is.null(rv$x)) return(panel("Results", help_p("Open some data on tab 1 first.")))
    if (is.null(r)) return(
      panel("Results", help_p("Choose a method and variables, then press Run.")))
    n <- names(r$plots)
    rb <- !is.null(r$fn) && !is.null(ROBUST[[r$fn]])
    tagList(
      panel(r$title, if (!is.null(r$sample)) help_p("Sample: ", r$sample[1], " to ", r$sample[2]),
        if (length(r$text)) tagList(
          if (!is.null(r$verdict)) msg(vd[[r$verdict]], r$text[1]) else p(r$text[1]),
          lapply(r$text[-1], p)),
        if (!is.null(r$engine)) help_p(engine_text(r$engine)),
        if (rb) actionButton("robust", "Check robustness", class = "btn-primary btn-sm"),
        if (rb) span(class = "help", " Re-estimates with other samples, lags and options.")),
      if (length(r$warnings)) panel("Check before you use these results",
        lapply(r$warnings, function(w) msg("warn", w))),
      lapply(names(r$tables),
        function(k) panel(k, html_table(r$tables[[k]]$data),
          if (!is.null(r$tables[[k]]$note)) help_p(class = "mt-2", r$tables[[k]]$note))),
      lapply(seq_along(n),
        function(i) panel(n[i],
          if (tall(n[i])) plotOutput(paste0("rpl", i), height = 480) else if (
            !is.null(ch <- attr(r$plots[[i]], "cm_height"))) plotOutput(paste0("rps", i),
              height = 100 * ch) else plotOutput(paste0("rps", i), height = 330),
          downloadButton(paste0("rd", i), "Download chart",
            class = "btn-sm btn-outline-primary mt-2"))))
  })
  lapply(1:20, function(i) {
    for (k in c("rps", "rpl")) output[[paste0(k, i)]] <- renderPlot(
      {
        r <- req(cur())
        req(length(r$plots) >= i)
        suppressWarnings(print(rcol(r$plots[[i]])))
      },
      res = 96)
    output[[paste0("rd", i)]] <- downloadHandler(function() paste0("figure_", i, ".png"),
      function(file) {
        f <- tempfile(fileext = ".png")
        ch <- attr(cur()$plots[[i]], "cm_height")
        cm_save_plot(rcol(cur()$plots[[i]]), f, 7, if (is.null(ch)) 4.8 else ch, 300)
        file.copy(f, file, overwrite = TRUE)
      })
  })
  observeEvent(input$robust, {
    r <- cur()
    req(r)
    if (r$id %in% rv$stale) return(
      err("The data changed after this result. Run the method again first."))
    q <- withProgress(message = "Trying other versions...", value = .5,
      guard(suppressWarnings(cm_robustness(rv$x, r))))
    if (!is.null(q)) add_result(q, paste0("cm_robustness(dat, ", r$id, ")"))
  })
  # --- report
  labs <- reactive({
    n <- names(rv$R)
    setNames(n,
      vapply(n,
        function(i) paste0(rv$R[[i]]$title,
          if (i %in% rv$stale) " (before the last data change)" else ""),
        ""))
  })
  output$rep_pick <- renderUI(if (length(rv$R)) checkboxGroupInput("rep_r", NULL, labs(),
    setdiff(names(rv$R), rv$stale)) else help_p(
      "No results yet. The report will describe the data only."))
  chosen <- reactive({
    i <- if (is.null(input$rep_r)) character() else intersect(names(rv$R), input$rep_r)
    rv$R[i]
  })
  output$cmp_pick <- renderUI({
    n <- names(Filter(function(r) !is.null(r$coefs), rv$R))
    if (length(n) < 2) return(
      help_p("Estimate at least two models to compare them here, as in a journal table."))
    checkboxGroupInput("cmp_r", NULL, labs()[match(n, labs())], utils::tail(n, 4))
  })
  cmpL <- reactive({
    i <- intersect(names(rv$R), input$cmp_r)
    if (length(i) < 2) return(NULL)
    L <- rv$R[i]
    names(L) <- paste0("(", seq_along(L), ")")
    L
  })
  output$cmp_tab <- renderUI({
    L <- cmpL()
    req(L)
    t <- tryCatch(do.call(compare_table, c(list(L), cmp_args())), error = function(e) e)
    if (inherits(t, "error")) return(msg("warn", conditionMessage(t)))
    tagList(help_p(paste0(names(L), " ", vapply(L, `[[`, "", "title"), collapse = "; "), "."),
      html_table(t$data), help_p(class = "mt-2", t$note))
  })
  output$cmp_btn <- renderUI(if (!is.null(cmpL())) actionButton("add_cmp",
    "Add this table to the report", class = "btn-outline-primary"))
  observeEvent(input$add_cmp, {
    L <- cmpL()
    req(L)
    ca <- cmp_args()
    r <- guard(do.call(cm_compare, c(list(L), ca)))
    if (is.null(r)) return()
    r$text <- paste0(names(L), " ", vapply(L, `[[`, "", "title"), collapse = "; ")
    keep <- rv$cur
    add_result(r,
      paste0("cm_compare(",
        paste0("`", names(L), "` = ", vapply(L, `[[`, "", "id"), collapse = ", "),
        if (length(ca)) paste0(", ",
          paste(names(ca), vapply(ca, code_arg, ""), sep = " = ", collapse = ", ")),
        ")"),
      plot = TRUE)
    say("Table added to the report.")
  })
  output$cmp_opt <- renderUI({
    L <- cmpL()
    if (is.null(L)) return(NULL)
    tm <- unique(unlist(lapply(L, function(r) r$coefs$Term)))
    k <- function(id, d) {
      z <- isolate(input[[id]])
      if (is.null(z)) d else z
    }
    tagList(
      div(class = "pair",
        selectInput("jt_show", "Under each coefficient",
          c("Standard errors" = "se", "t-statistics" = "t", "p-values" = "p",
            "95% intervals" = "ci", "Nothing" = "none"),
          k("jt_show", "se")),
        selectInput("jt_star", "Stars",
          c("10%, 5%, 1%" = "econ", "5%, 1%, 0.1%" = "strict", "No stars" = "none"),
          k("jt_star", "econ"))),
      div(class = "pair", numericInput("jt_dig", "Decimals", k("jt_dig", 3), 1, 8),
        nm_pick("jt_drop", "Leave out", TRUE, tm, intersect(k("jt_drop", character()), tm))),
      textAreaInput("jt_lab", "New names for variables, one per line", k("jt_lab", ""), rows = 2,
        placeholder = "LRY = Real income"),
      checkboxInput("jt_dep", "Show the dependent variables", k("jt_dep", TRUE)),
      checkboxInput("jt_con", "Show the constant", k("jt_con", TRUE)),
      if (any(vapply(L, function(r) !is.null(r$raw$ame), TRUE))) checkboxInput("jt_ame",
        "Marginal effects instead of coefficients (logit, probit, Tobit)", k("jt_ame", FALSE)))
  })
  cmp_args <- reactive({
    a <- list()
    d <- input$jt_dig
    a$digits <- if (is.null(d) || is.na(d)) 3 else min(8, max(1, d))
    if (!is.null(input$jt_show) && input$jt_show != "se") a$show <- input$jt_show
    if (!is.null(input$jt_star) && input$jt_star != "econ") a$stars <- input$jt_star
    if (length(input$jt_drop)) a$drop <- input$jt_drop
    if (!is.null(input$jt_lab) && nzchar(trimws(input$jt_lab))) {
      z <- strsplit(strsplit(input$jt_lab, "\n")[[1]], "=", fixed = TRUE)
      z <- Filter(function(q) length(q) >= 2 && nzchar(trimws(q[1])), z)
      if (length(z)) a$labels <- setNames(
        vapply(z, function(q) trimws(paste(q[-1], collapse = "=")), ""),
        vapply(z, function(q) trimws(q[1]), ""))
    }
    if (!isFALSE(input$jt_dep)) a$depvar <- TRUE
    if (isFALSE(input$jt_con)) a$constant <- FALSE
    if (isTRUE(input$jt_ame)) a$marginal <- TRUE
    a
  }) |> debounce(400)
  # --- reviewer check and validation
  observeEvent(input$do_review, rv$rev <- guard(cm_review(req(rv$x), rv$R, rv$stale)))
  observeEvent(list(rv$x, rv$R), rv$rev <- NULL)
  output$review_out <- renderUI({
    d <- rv$rev
    if (is.null(d)) return(NULL)
    tagList(
      p(class = "mt-2", strong(sum(d$Level == "Important")), " important point(s) and ",
        strong(sum(d$Level == "Advice")), " piece(s) of advice."),
      html_table(d),
      help_p(class = "mt-2",
        "The list covers common questions. It cannot judge your theory, your data source or your writing."))
  })
  observeEvent(input$do_valid, {
    r <- withProgress(message = "Running known examples...", value = .5, guard(cm_validate()))
    rv$valid <- r
  })
  output$valid_out <- renderUI({
    r <- rv$valid
    if (is.null(r)) return(NULL)
    tagList(msg(if (r$verdict == "good") "good" else "warn", r$text[1]),
      if (length(r$warnings)) msg("warn", r$warnings), p(r$text[2]), p(r$text[3]),
      lapply(names(r$tables),
        function(k) panel(k, html_table(r$tables[[k]]$data),
          help_p(class = "mt-2", r$tables[[k]]$note))),
      actionButton("add_valid", "Add these tables to the report", class = "btn-outline-primary"))
  })
  output$pkg_out <- renderUI({
    rv$pkg
    miss <- optional_packages()[!is_installed(optional_packages())]
    D <- data.frame(Feature = names(OPTIONAL),
      Packages = vapply(OPTIONAL, paste, "", collapse = ", "),
      Status = vapply(OPTIONAL,
        function(p) {
          m <- p[!is_installed(p)]
          if (length(m)) paste("Missing:", paste(m, collapse = ", ")) else "Installed"
        },
        ""))
    panel("Optional packages",
      help_p("DJiTMetrics runs established R packages for you. These are needed only for the features beside them."),
      html_table(D),
      if (length(miss)) actionButton("inst_all", "Install all missing packages",
        class = "btn-outline-primary mt-2"))
  })
  observeEvent(input$inst_all,
    ask_install(optional_packages()[!is_installed(optional_packages())], "All features together"))
  observeEvent(input$add_valid, {
    if (is.null(rv$x)) return(err("Open some data on tab 1 first."))
    add_result(rv$valid, "cm_validate()", plot = TRUE)
    say("Validation tables added to the report.")
  })
  rep_vars <- reactive({
    v <- intersect(input$rep_vars, num_vars(rv$x))
    if (!length(v)) for (r in chosen()) v <- c(v,
      intersect(
        unlist(r$args[c("y", "vars", "xvars", "endogenous", "exogenous", "asym", "controls", "xvar",
          "returns", "market")]),
        num_vars(rv$x)))
    utils::head(unique(v), 10)
  })
  script <- reactive({
    req(rv$x)
    i <- names(chosen())
    c("# Put this file in the same folder as your data file, then run it.", "library(DJiTMetrics)",
      rv$code, if (length(i)) paste0("results <- list(", paste(i, collapse = ", "), ")"),
      if (length(i)) "for (r in results) if (inherits(r, \"cm_result\")) print(r)",
      paste0('cm_report(dat, "report.docx"', if (length(i)) ", results = results",
        if (length(rep_vars())) paste0(", vars = ", code_arg(rep_vars())),
        paste(vapply(names(colours("r")), function(n) paste0(", ", n, " = ",
          code_arg(colours("r")[[n]])), ""), collapse = ""), ")"))
  })
  output$notes <- renderUI({
    req(rv$x)
    tags$ol(lapply(rv$x$notes, tags$li))
  })
  output$code <- renderUI(tags$pre(class = "code", paste(script(), collapse = "\n")))
  output$dl_word <- downloadHandler("DJiTMetrics report.docx",
    function(file) withProgress(message = "Writing Word report...", value = .5, {
      f <- tempfile(fileext = ".docx")
      do.call(cm_report, c(list(req(rv$x), f, chosen(), rep_vars(),
        if (nzchar(input$title)) input$title else "Econometric results", script()),
        colours("r")))
      file.copy(f, file, overwrite = TRUE)
    }))
  output$dl_tex <- downloadHandler("DJiTMetrics tables.tex",
    function(file) cm_latex(if (length(chosen())) chosen() else cm_summary(req(rv$x)), file))
  output$dl_xlsx <- downloadHandler("DJiTMetrics data and tables.xlsx", function(file) {
    x <- req(rv$x)
    fl <- x$flags
    for (v in num_vars(x)) {
      fl[[v]] <- unname(FLAG_NAMES[as.character(fl[[v]])])
      fl[[v]][is.na(x$data[[v]])] <- "Missing"
    }
    for (v in c(x$pid, x$time)) fl[[v]] <- x$data[[v]]
    S <- list(Data = x$data, `Observed or estimated` = fl,
      History = data.frame(Step = seq_along(x$notes), Description = x$notes))
    k <- 0
    for (r in chosen()) for (n in names(r$tables)) {
      k <- k + 1
      d <- r$tables[[n]]$data
      names(d) <- make.unique(trimws(names(d)), " ")
      S[[paste("Table", k)]] <- rbind(
        setNames(as.data.frame(as.list(c(paste0(r$title, ": ", n), rep("", ncol(d) - 1)))),
          names(d)),
        d)
    }
    writexl::write_xlsx(S, file)
  })
  output$xlsx_ui <- renderUI({
    rv$pkg
    if (is_installed("writexl")) downloadButton("dl_xlsx", "Data and tables (Excel)",
      class = "btn-outline-primary w-100 mb-2") else actionButton("need_xlsx",
        "Data and tables (Excel)", class = "btn-outline-primary w-100 mb-2")
  })
  observeEvent(input$need_xlsx, ask_install("writexl", "Excel download"))
  output$dl_r <- downloadHandler("DJiTMetrics code.R",
    function(file) writeLines(script(), file, useBytes = TRUE))
  output$dl_proj <- downloadHandler(
    function() paste0("DJiTMetrics project ", format(Sys.Date(), "%Y-%m-%d"), ".cmproj"),
    function(file) cm_save_project(file, req(rv$x), rv$R, rv$code, rv$n))
}

#' Open the DJiTMetrics window
#' @param ... Passed to \code{\link[shiny]{runApp}}, for example \code{launch.browser}.
#' @return No return value. Called to open the window.
#' @examples
#' if (interactive()) run_djitmetrics()
#' @export
run_djitmetrics <- function(...) {
  old <- options(shiny.maxRequestSize = 100 * 1024^2)
  on.exit(options(old))
  a <- list(...)
  if (is.null(a$launch.browser)) a$launch.browser <- TRUE
  do.call(runApp, c(list(shinyApp(cm_ui(), cm_server)), a))
}
