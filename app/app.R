library(shiny)
library(ggplot2)
library(patchwork)

rho_pair <- 0.5

draw_paired_normals <- function(n_pairs, mu_ctrl, sd_ctrl, mu_exp, sd_exp, rho = rho_pair) {
  z1 <- rnorm(n_pairs)
  z2 <- rnorm(n_pairs)
  u_ctrl <- z1
  u_exp <- rho * z1 + sqrt(1 - rho^2) * z2
  list(
    ctrl = mu_ctrl + sd_ctrl * u_ctrl,
    exp = mu_exp + sd_exp * u_exp
  )
}

ui <- fluidPage(
  titlePanel("Sampling Distribution of the Mean of Difference Scores"),
  sidebarLayout(
    sidebarPanel(
      numericInput("mu_ctrl", "Control mean", value = 50, step = 1),
      numericInput("sd_ctrl", "Control SD", value = 15, min = 0.001, step = 1),
      numericInput("mu_exp", "Experimental mean", value = 50, step = 1),
      numericInput("sd_exp", "Experimental SD", value = 15, min = 0.001, step = 1),
      textInput("n_text", "Sample size (n pairs)", value = "30"),
      textInput("obs_diff_text", "Observed difference (live)", value = "5"),
      textInput("seed_text", "Set seed (optional)", value = "42"),
      helpText("Paired draws use rho = 0.5."),
      actionButton("step_one", "Animate 1 sample"),
      actionButton("draw_5", "Draw 5 samples"),
      actionButton("draw_10", "Draw 10 samples"),
      actionButton("draw_100", "Draw 100 samples"),
      actionButton("draw_500", "Draw 500 samples"),
      actionButton("draw_1000", "Draw 1000 samples"),
      actionButton("draw_10000", "Draw 10000 samples"),
      actionButton("draw_100000", "Draw 100000 samples"),
      actionButton("reset_sim", "Reset")
    ),
    mainPanel(
      uiOutput("n_warning"),
      plotOutput("sim_plot", height = "1180px")
    )
  )
)

server <- function(input, output, session) {
  rv <- reactiveValues(
    last_ctrl = numeric(0),
    last_exp = numeric(0),
    diffs = numeric(0)
  )
  
  parse_n <- function(txt) {
    val <- suppressWarnings(as.integer(trimws(txt)))
    if (length(val) != 1 || is.na(val) || val < 2 || val > 10000) return(NA_integer_)
    val
  }
  
  parse_seed <- function(txt) {
    trimmed <- trimws(txt)
    if (!nzchar(trimmed)) return(NA_integer_)
    if (!grepl("^-?[0-9]+$", trimmed)) return(NA_integer_)
    val <- suppressWarnings(as.integer(trimmed))
    if (length(val) != 1 || is.na(val)) return(NA_integer_)
    val
  }
  
  valid_n <- reactive({
    parse_n(input$n_text)
  })
  
  valid_seed <- reactive({
    parse_seed(input$seed_text)
  })
  
  obs_diff_val <- reactive({
    val <- suppressWarnings(as.numeric(trimws(input$obs_diff_text)))
    if (length(val) != 1 || !is.finite(val)) return(NA_real_)
    val
  })
  
  output$n_warning <- renderUI({
    n_val <- parse_n(input$n_text)
    seed_val <- parse_seed(input$seed_text)
    msgs <- character(0)
    if (is.na(n_val)) {
      msgs <- c(msgs, "Enter valid integer (2 to 10000) for sample size.")
    }
    if (is.na(seed_val)) {
      msgs <- c(msgs, "Enter valid integer seed.")
    }
    if (is.na(obs_diff_val())) {
      msgs <- c(msgs, "Enter finite numeric observed difference.")
    }
    if (length(msgs) == 0) NULL else div(style = "color: #B2182B; font-weight: bold;", paste(msgs, collapse = " "))
  })
  
  observeEvent(list(
    input$mu_ctrl, input$sd_ctrl, input$mu_exp, input$sd_exp,
    input$n_text, input$seed_text, input$reset_sim
  ), {
    rv$last_ctrl <- numeric(0)
    rv$last_exp <- numeric(0)
    rv$diffs <- numeric(0)
    seed_val <- valid_seed()
    if (!is.na(seed_val)) set.seed(seed_val)
  }, ignoreInit = TRUE)
  
  add_samples <- function(reps) {
    n_val <- valid_n()
    seed_val <- valid_seed()
    req(!is.na(n_val), !is.na(seed_val))
    req(is.finite(input$sd_ctrl), input$sd_ctrl > 0, is.finite(input$sd_exp), input$sd_exp > 0)
    
    set.seed(seed_val + length(rv$diffs))
    
    total_pairs <- n_val * reps
    draws <- draw_paired_normals(
      n_pairs = total_pairs,
      mu_ctrl = input$mu_ctrl,
      sd_ctrl = input$sd_ctrl,
      mu_exp = input$mu_exp,
      sd_exp = input$sd_exp,
      rho = rho_pair
    )
    
    mat_ctrl <- matrix(draws$ctrl, nrow = n_val, ncol = reps)
    mat_exp <- matrix(draws$exp, nrow = n_val, ncol = reps)
    
    new_diffs <- colMeans(mat_exp) - colMeans(mat_ctrl)
    
    rv$last_ctrl <- mat_ctrl[, reps]
    rv$last_exp <- mat_exp[, reps]
    rv$diffs <- c(rv$diffs, new_diffs)
  }
  
  observeEvent(input$step_one, { add_samples(1) })
  observeEvent(input$draw_5, { add_samples(5) })
  observeEvent(input$draw_10, { add_samples(10) })
  observeEvent(input$draw_100, { add_samples(100) })
  observeEvent(input$draw_500, { add_samples(500) })
  observeEvent(input$draw_1000, { add_samples(1000) })
  observeEvent(input$draw_10000, { add_samples(10000) })
  observeEvent(input$draw_100000, { add_samples(100000) })
  
  output$sim_plot <- renderPlot({
    req(is.finite(input$sd_ctrl), input$sd_ctrl > 0, is.finite(input$sd_exp), input$sd_exp > 0)
    n_val <- valid_n()
    seed_val <- valid_seed()
    n_label <- if (!is.na(n_val)) n_val else "?"
    
    if (!is.na(seed_val)) set.seed(seed_val)
    
    # Row 1: Populations (shared x-axis)
    pop_draws <- draw_paired_normals(
      n_pairs = 20000,
      mu_ctrl = input$mu_ctrl,
      sd_ctrl = input$sd_ctrl,
      mu_exp = input$mu_exp,
      sd_exp = input$sd_exp,
      rho = rho_pair
    )
    rng_shared <- range(c(pop_draws$ctrl, pop_draws$exp), na.rm = TRUE)
    
    p_pop_ctrl <- ggplot(data.frame(x = pop_draws$ctrl), aes(x = x)) +
      geom_histogram(bins = 30, fill = "#2C445F", colour = "white") +
      coord_cartesian(xlim = rng_shared) +
      labs(title = paste0("Control population (mean=", input$mu_ctrl, ", SD=", input$sd_ctrl, ")"),
           x = NULL, y = "Count") +
      theme_minimal()
    p_pop_exp <- ggplot(data.frame(x = pop_draws$exp), aes(x = x)) +
      geom_histogram(bins = 30, fill = "#89BFD7", colour = "white") +
      coord_cartesian(xlim = rng_shared) +
      labs(title = paste0("Experimental population (mean=", input$mu_exp, ", SD=", input$sd_exp, ")"),
           x = NULL, y = "Count") +
      theme_minimal()
    row1 <- p_pop_ctrl | p_pop_exp
    
    # Row 2: Latest paired samples (same shared x-axis)
    p_samp_ctrl <- if (length(rv$last_ctrl) > 0) {
      mean_ctrl <- mean(rv$last_ctrl)
      ggplot(data.frame(x = rv$last_ctrl), aes(x = x)) +
        geom_histogram(bins = 15, fill = "#2C445F", colour = "white") +
        coord_cartesian(xlim = rng_shared) +
        labs(
          title = paste0("Latest control sample (n=", n_label, ", mean=", round(mean_ctrl, 2), ")"),
          x = NULL, y = "Count"
        ) +
        theme_minimal()
    } else {
      ggplot() + labs(title = "Latest control sample (click button)") + theme_void()
    }
    p_samp_exp <- if (length(rv$last_exp) > 0) {
      mean_exp <- mean(rv$last_exp)
      ggplot(data.frame(x = rv$last_exp), aes(x = x)) +
        geom_histogram(bins = 15, fill = "#89BFD7", colour = "white") +
        coord_cartesian(xlim = rng_shared) +
        labs(
          title = paste0("Latest experimental sample (n=", n_label, ", mean=", round(mean_exp, 2), ")"),
          x = NULL, y = "Count"
        ) +
        theme_minimal()
    } else {
      ggplot() + labs(title = "Latest experimental sample (click button)") + theme_void()
    }
    row2 <- p_samp_ctrl | p_samp_exp
    
    # Row 3: Sampling distribution of mean difference (exp - ctrl)
    breaks_seq <- if (length(rv$diffs) > 1) {
      rng <- range(rv$diffs, na.rm = TRUE)
      if (diff(rng) == 0) seq(rng[1] - 0.5, rng[2] + 0.5, length.out = 31)
      else seq(rng[1], rng[2], length.out = 31)
    } else {
      NULL
    }
    
    row3 <- if (length(rv$diffs) > 0) {
      last_diff <- tail(rv$diffs, 1)
      g3 <- ggplot(data.frame(diff = rv$diffs), aes(x = diff))
      if (!is.null(breaks_seq)) {
        g3 <- g3 + geom_histogram(breaks = breaks_seq, fill = "#3C82B3", colour = "white")
      } else {
        g3 <- g3 + geom_histogram(bins = 30, fill = "#3C82B3", colour = "white")
      }
      g3 +
        labs(
          title = paste0(
            "Sampling distribution of mean diff (exp - ctrl, reps=", length(rv$diffs),
            ", last diff=", round(last_diff, 2), ")"
          ),
          x = "Mean difference", y = "Count"
        ) +
        theme_minimal()
    } else {
      ggplot() + labs(title = "Sampling distribution of mean diff (0 replications)") + theme_void()
    }
    
    # Row 4: Theoretical normal alpha = 0.05 two-tailed bounds
    mu_diff <- input$mu_exp - input$mu_ctrl
    var_diff <- input$sd_exp^2 + input$sd_ctrl^2 - 2 * rho_pair * input$sd_exp * input$sd_ctrl
    se_diff <- if (!is.na(n_val)) sqrt(max(var_diff, 1e-12) / n_val) else NA_real_
    
    row4 <- if (!is.na(n_val) && length(rv$diffs) > 1) {
      z_crit <- qnorm(0.975)
      cuts <- c(mu_diff - z_crit * se_diff, mu_diff + z_crit * se_diff)
      
      h <- hist(rv$diffs, breaks = breaks_seq, plot = FALSE)
      hist_df <- data.frame(
        xmin = head(h$breaks, -1),
        xmax = tail(h$breaks, -1),
        count = h$counts
      )
      
      split_points <- sort(unique(c(hist_df$xmin, hist_df$xmax, cuts[1], cuts[2])))
      seg_df <- do.call(rbind, lapply(seq_len(length(split_points) - 1), function(i) {
        s_min <- split_points[i]
        s_max <- split_points[i + 1]
        mid <- (s_min + s_max) / 2
        parent_idx <- which(hist_df$xmin <= mid & hist_df$xmax >= mid)[1]
        if (is.na(parent_idx)) return(NULL)
        cnt <- hist_df$count[parent_idx]
        tail_grp <- if (mid <= cuts[1] || mid >= cuts[2]) {
          "Rejection (alpha = 0.05 two-tailed)"
        } else {
          "Central 95%"
        }
        data.frame(xmin = s_min, xmax = s_max, count = cnt, tail = tail_grp)
      }))
      
      ggplot(seg_df) +
        geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count, fill = tail), colour = NA) +
        geom_rect(data = hist_df, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count),
                  fill = NA, colour = "white") +
        geom_vline(xintercept = cuts, linetype = "dashed", colour = "#4D4D4D", linewidth = 0.8) +
        scale_fill_manual(values = c(
          "Central 95%" = "#3C82B3",
          "Rejection (alpha = 0.05 two-tailed)" = "#D3D3D3"
        )) +
        labs(
          title = paste0(
            "Theoretical normal alpha = 0.05 bounds (",
            round(cuts[1], 2), ", ", round(cuts[2], 2), ")"
          ),
          x = "Mean difference", y = "Count", fill = NULL
        ) +
        theme_minimal()
    } else {
      ggplot() + labs(title = "Theoretical alpha = 0.05 plot (need valid n and >= 2 reps)") + theme_void()
    }
    
    # Row 5: Null-centred (0) histogram with observed difference and two-tailed p-value shading
    obs_d <- obs_diff_val()
    row5 <- if (!is.na(n_val) && !is.na(obs_d) && length(rv$diffs) > 1) {
      null_diffs <- rv$diffs - mu_diff
      rng_null <- range(null_diffs, na.rm = TRUE)
      breaks_null <- if (diff(rng_null) == 0) seq(rng_null[1] - 0.5, rng_null[2] + 0.5, length.out = 31)
      else seq(rng_null[1], rng_null[2], length.out = 31)
      
      h5 <- hist(null_diffs, breaks = breaks_null, plot = FALSE)
      hist5_df <- data.frame(
        xmin = head(h5$breaks, -1),
        xmax = tail(h5$breaks, -1),
        count = h5$counts
      )
      
      lo_cut <- -abs(obs_d)
      hi_cut <- abs(obs_d)
      p_val <- 2 * pnorm(-abs(obs_d) / se_diff)
      
      split5 <- sort(unique(c(hist5_df$xmin, hist5_df$xmax, lo_cut, hi_cut)))
      seg5_df <- do.call(rbind, lapply(seq_len(length(split5) - 1), function(i) {
        s_min <- split5[i]
        s_max <- split5[i + 1]
        mid <- (s_min + s_max) / 2
        parent_idx <- which(hist5_df$xmin <= mid & hist5_df$xmax >= mid)[1]
        if (is.na(parent_idx)) return(NULL)
        cnt <- hist5_df$count[parent_idx]
        tail_grp <- if (mid <= lo_cut || mid >= hi_cut) {
          "Two-tailed p-value"
        } else {
          "Interior"
        }
        data.frame(xmin = s_min, xmax = s_max, count = cnt, tail = tail_grp)
      }))
      
      ggplot(seg5_df) +
        geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count, fill = tail), colour = NA) +
        geom_rect(data = hist5_df, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = count),
                  fill = NA, colour = "white") +
        geom_vline(xintercept = c(lo_cut, hi_cut), linetype = "dashed", colour = "#4D4D4D", linewidth = 0.8) +
        scale_fill_manual(values = c(
          "Interior" = "#3C82B3",
          "Two-tailed p-value" = "#D3D3D3"
        )) +
        labs(
          title = paste0(
            "Null (0) distribution | obs diff = ", round(obs_d, 2),
            " | two-tailed p = ", signif(p_val, 3)
          ),
          x = "Null-centred mean difference", y = "Count", fill = NULL
        ) +
        theme_minimal()
    } else {
      ggplot() + labs(title = "Null p-value plot (need valid n, obs diff, >= 2 reps)") + theme_void()
    }
    
    row1 / row2 / row3 / row4 / row5
  })
}

shinyApp(ui, server)