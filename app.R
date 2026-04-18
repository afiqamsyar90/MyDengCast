#
#    https://shiny.posit.co/
#
library(shiny)
library(dlnm)
library(DT)

# =========================
# 1. Load model objects
# =========================
obj <- readRDS("pooled_dengue_models.rds")

models <- obj$models
LAG_MAX <- obj$lag_max
ARGLAG <- obj$arglag
OI_KNOTS <- obj$oi_knots
LI_KNOTS <- obj$li_knots
OI_BOUNDS <- obj$oi_bounds
LI_BOUNDS <- obj$li_bounds
DISTRICT_LEVELS <- obj$district_levels
MAX_TIME_INDEX <- obj$max_time_index

# =========================
# 2. Helper functions
# =========================
make_constant_history <- function(value, lag_max = 12) {
  rep(as.numeric(value), lag_max + 1)
}

make_cb_row <- function(history_vec, lag_max, argvar, arglag) {
  cb <- crossbasis(
    x = history_vec,
    lag = lag_max,
    argvar = argvar,
    arglag = arglag
  )
  out <- as.data.frame(cb[nrow(cb), , drop = FALSE])
  out
}

predict_one_model <- function(model,
                              population,
                              last_week_cases,
                              time_index,
                              cb_oi_row = NULL,
                              cb_li_row = NULL) {
  
  newdata <- data.frame(
    time_index = time_index,
    district = factor(DISTRICT_LEVELS[1], levels = DISTRICT_LEVELS),
    case_lag1_log = log(last_week_cases + 1),
    offset_log_pop = log(population)
  )
  
  # safer: inspect coefficient names instead of names(model$model)
  coef_names <- names(stats::coef(model))
  
  if (!is.null(cb_oi_row)) {
    oi_names <- grep("^cb_oi", coef_names, value = TRUE)
    
    if (length(oi_names) == 0) {
      stop("No OI crossbasis terms found in fitted model coefficients.")
    }
    
    if (ncol(cb_oi_row) != length(oi_names)) {
      stop(
        paste0(
          "Mismatch in OI basis columns: cb_oi_row has ", ncol(cb_oi_row),
          " columns but model expects ", length(oi_names), "."
        )
      )
    }
    
    colnames(cb_oi_row) <- oi_names
    newdata <- cbind(newdata, cb_oi_row)
  }
  
  if (!is.null(cb_li_row)) {
    li_names <- grep("^cb_li", coef_names, value = TRUE)
    
    if (length(li_names) == 0) {
      stop("No LI crossbasis terms found in fitted model coefficients.")
    }
    
    if (ncol(cb_li_row) != length(li_names)) {
      stop(
        paste0(
          "Mismatch in LI basis columns: cb_li_row has ", ncol(cb_li_row),
          " columns but model expects ", length(li_names), "."
        )
      )
    }
    
    colnames(cb_li_row) <- li_names
    newdata <- cbind(newdata, cb_li_row)
  }
  
  pr <- predict(
    model,
    newdata = newdata,
    type = "link",
    se.fit = TRUE,
    exclude = "s(district)"
  )
  
  if (length(pr$fit) == 0 || length(pr$se.fit) == 0) {
    stop("Prediction returned empty fit/se.fit. Check newdata column names and factor levels.")
  }
  
  fit_link <- pr$fit[1]
  se_link  <- pr$se.fit[1]
  
  data.frame(
    predicted_cases = exp(fit_link),
    lower_95 = exp(fit_link - 1.96 * se_link),
    upper_95 = exp(fit_link + 1.96 * se_link)
  )
}

make_prediction_table <- function(population, last_week_cases, oi_now, li_now) {
  
  if (is.na(population) || population <= 0) {
    stop("Population must be greater than 0.")
  }
  
  if (is.na(last_week_cases) || last_week_cases < 0) {
    stop("Last week's dengue cases must be 0 or more.")
  }
  
  if (is.na(oi_now) || oi_now < 0) {
    stop("Current OI must be 0 or more.")
  }
  
  if (is.na(li_now) || li_now < 0) {
    stop("Current LI must be 0 or more.")
  }
  
  oi_now <- min(max(oi_now, OI_BOUNDS[1]), OI_BOUNDS[2])
  
  li_now_log1p <- log(li_now + 1)
  li_now_log1p <- min(max(li_now_log1p, LI_BOUNDS[1]), LI_BOUNDS[2])
  
  oi_hist <- make_constant_history(oi_now, lag_max = LAG_MAX)
  li_hist <- make_constant_history(li_now_log1p, lag_max = LAG_MAX)
  
  cb_oi_row <- make_cb_row(
    history_vec = oi_hist,
    lag_max = LAG_MAX,
    argvar = list(fun = "ns", knots = OI_KNOTS, Boundary.knots = OI_BOUNDS),
    arglag = ARGLAG
  )
  
  cb_li_row <- make_cb_row(
    history_vec = li_hist,
    lag_max = LAG_MAX,
    argvar = list(fun = "ns", knots = LI_KNOTS, Boundary.knots = LI_BOUNDS),
    arglag = ARGLAG
  )
  
  out <- list()
  
  for (h in c(1, 3)) {
    pred <- predict_one_model(
      model = models[[paste0("oi_h", h)]],
      population = population,
      last_week_cases = last_week_cases,
      time_index = MAX_TIME_INDEX + h,
      cb_oi_row = cb_oi_row,
      cb_li_row = NULL
    )
    pred$model <- "OI"
    pred$horizon_week <- h
    out[[length(out) + 1]] <- pred
  }
  
  for (h in c(1, 3)) {
    pred <- predict_one_model(
      model = models[[paste0("li_h", h)]],
      population = population,
      last_week_cases = last_week_cases,
      time_index = MAX_TIME_INDEX + h,
      cb_oi_row = NULL,
      cb_li_row = cb_li_row
    )
    pred$model <- "LI"
    pred$horizon_week <- h
    out[[length(out) + 1]] <- pred
  }
  
  for (h in c(1, 3)) {
    pred <- predict_one_model(
      model = models[[paste0("combo_h", h)]],
      population = population,
      last_week_cases = last_week_cases,
      time_index = MAX_TIME_INDEX + h,
      cb_oi_row = cb_oi_row,
      cb_li_row = cb_li_row
    )
    pred$model <- "Combination"
    pred$horizon_week <- h
    out[[length(out) + 1]] <- pred
  }
  
  result <- do.call(rbind, out)
  
  result$predicted_cases <- round(result$predicted_cases, 2)
  result$lower_95 <- round(result$lower_95, 2)
  result$upper_95 <- round(result$upper_95, 2)
  
  result <- result[order(result$model, result$horizon_week), ]
  rownames(result) <- NULL
  
  result
}

# =========================
# 3. UI
# =========================
ui <- fluidPage(
  tags$head(
    tags$style(HTML("
    .top-header {
      display: flex;
      align-items: center;
      justify-content: space-between;
      margin-bottom: 20px;
      margin-top: 10px;
    }

    .left-logo-group {
      display: flex;
      align-items: center;
      gap: 10px;
      width: 320px;
    }

    .right-logo-group {
      width: 180px;
      text-align: right;
    }

    .top-title {
      flex: 1;
      text-align: center;
      font-size: 32px;
      font-weight: 700;
      color: #1f3b5b;
      line-height: 1.3;
    }
  "))
  ),
  
  div(
    class = "top-header",
    
    div(
      class = "left-logo-group",
      imageOutput("kkm_logo", height = "80px"),
      imageOutput("mydencast_logo", height = "100px")
    ),
    
    div(
      class = "top-title",
      "Malaysia Dengue Forecasting Dashboard (MyDengCast)"
    ),
    
    div(
      class = "right-logo-group",
      imageOutput("usm_logo", height = "80px")
    )
  ),
  
  sidebarLayout(
    sidebarPanel(
      numericInput("population", "Population:", value = 100000, min = 1),
      numericInput("last_week_cases", "Last week's dengue cases:", value = 10, min = 0),
      numericInput("oi_now", "Current Ovitrap Index (OI):", value = 50, min = 0),
      numericInput("li_now", "Current Larval Index (LI):", value = 200, min = 0),
      actionButton("go", "Predict")
    ),
    
    mainPanel(
      h3("Predicted dengue case counts"),
      DTOutput("pred_table"),
      br(),
      h3("Interpretation"),
      verbatimTextOutput("interpretation"),
      br(),
      h3("Disclaimer"),
      verbatimTextOutput("Disclaimer")
    )
  )
)

# =========================
# 4. Server
# =========================
server <- function(input, output, session) {
  
  output$kkm_logo <- renderImage({
    list(
      src = normalizePath("www/KKM.png"),
      contentType = "image/png",
      width = 120,
      height = 90,
      alt = "KKM logo"
    )
  }, deleteFile = FALSE)
  
  output$mydencast_logo <- renderImage({
    list(
      src = normalizePath("www/logo.png"),
      contentType = "image/png",
      width = 200,
      height = 150,
      alt = "MyDenCast logo"
    )
  }, deleteFile = FALSE)
  
  output$usm_logo <- renderImage({
    list(
      src = normalizePath("www/usm.png"),
      contentType = "image/png",
      width = 150,
      height = 90,
      alt = "USM logo"
    )
  }, deleteFile = FALSE)
  
  preds <- eventReactive(input$go, {
    tryCatch(
      {
        make_prediction_table(
          population = input$population,
          last_week_cases = input$last_week_cases,
          oi_now = input$oi_now,
          li_now = input$li_now
        )
      },
      error = function(e) {
        data.frame(
          model = "Error",
          horizon_week = NA,
          predicted_cases = NA,
          lower_95 = NA,
          upper_95 = NA,
          message = e$message
        )
      }
    )
  })
  
  output$pred_table <- renderDT({
    datatable(
      preds(),
      rownames = FALSE,
      options = list(pageLength = 9, dom = "t")
    )
  })
  
  output$interpretation <- renderText({
    p <- preds()
    
    if ("message" %in% names(p)) {
      return(p$message)
    }
    
    combo <- p[p$model == "Combination", ]
    
    paste0(
      "Based on the pooled combination model:\n",
      "- 1-week ahead predicted cases: ", combo$predicted_cases[combo$horizon_week == 1], "\n",
      "- 3-week ahead predicted cases: ", combo$predicted_cases[combo$horizon_week == 3], "\n"
    )
  })
  
  output$Disclaimer <- renderText({
    paste0(
      "This general calculator uses current OI, current LI, population, and last week's dengue cases.\n",
      "For practical use, the app assumes current OI and LI remain constant across the recent ",
      LAG_MAX + 1,
      "-week lag window.\n",
      "LI is transformed internally as log(LI + 1) to match the fitted larval DLNM model.\n"
    )
  })
}

shinyApp(ui = ui, server = server)