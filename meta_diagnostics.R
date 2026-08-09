
# Standard meta-analysis diagnostics, computed directly (no model
# fit required) so they sit next to bootstrap results.
#   * meta_diagnostics() : per-group Q, Q p-value, I^2, tau^2, Egger's test
#   * funnel_plot()      : funnel plot with pseudo-95% region for one group
#
# =============================================================================

# Heterogeneity + small-study-effect table
meta_diagnostics <- function(data, num_var = "LRR", var_col = "var",
                             group_var = "variable") {

  groups <- unique(data[[group_var]])
  out <- lapply(groups, function(g) {
    d  <- data[which(data[[group_var]] == g), , drop = FALSE]
    y  <- d[[num_var]]; v <- d[[var_col]]
    ok <- is.finite(y) & is.finite(v) & v > 0
    y  <- y[ok]; v <- v[ok]
    k  <- length(y)

    if (k < 3)
      return(data.frame(group = g, k = k, Q = NA, Q_p = NA, I2 = NA,
                        tau2 = NA, egger_intercept = NA, egger_p = NA))

    w     <- 1 / v
    wmean <- sum(w * y) / sum(w)
    Q     <- sum(w * (y - wmean)^2)
    df    <- k - 1
    Q_p   <- pchisq(Q, df, lower.tail = FALSE)
    I2    <- max(0, (Q - df) / Q) * 100
    Cconst<- sum(w) - sum(w^2) / sum(w)
    tau2  <- max(0, (Q - df) / Cconst)

    # Egger's regression: standard normal deviate ~ precision; test intercept
    se   <- sqrt(v)
    egg  <- tryCatch(summary(lm((y / se) ~ I(1 / se))), error = function(e) NULL)
    egg_int <- if (is.null(egg)) NA else coef(egg)[1, "Estimate"]
    egg_p   <- if (is.null(egg)) NA else coef(egg)[1, "Pr(>|t|)"]

    data.frame(group = g, k = k,
               Q = round(Q, 2), Q_p = signif(Q_p, 3),
               I2 = round(I2, 1), tau2 = signif(tau2, 3),
               egger_intercept = round(egg_int, 3), egger_p = signif(egg_p, 3))
  })
  do.call(rbind, out)
}

# Funnel plot for a single group
funnel_plot <- function(data, num_var = "LRR", var_col = "var",
                        group_var = "variable", group = NULL) {
  d <- if (is.null(group)) data else data[which(data[[group_var]] == group), , drop = FALSE]
  y  <- d[[num_var]]; se <- sqrt(d[[var_col]])
  ok <- is.finite(y) & is.finite(se) & se > 0
  y  <- y[ok]; se <- se[ok]

  w     <- 1 / se^2
  wmean <- sum(w * y) / sum(w)
  se_seq <- seq(0, max(se), length.out = 100)
  ci_df  <- data.frame(se = se_seq,
                       lower = wmean - 1.96 * se_seq,
                       upper = wmean + 1.96 * se_seq)

  ggplot() +
    geom_line(data = ci_df, aes(x = lower, y = se), linetype = "dashed") +
    geom_line(data = ci_df, aes(x = upper, y = se), linetype = "dashed") +
    geom_vline(xintercept = wmean, linetype = "dotted") +
    geom_point(data = data.frame(y = y, se = se), aes(x = y, y = se),
               alpha = 0.6, size = 2) +
    scale_y_reverse() +
    labs(x = "Log response ratio (LRR)", y = "Standard error",
         title = if (!is.null(group)) paste("Funnel plot:", group) else "Funnel plot") +
    theme_classic(base_size = 14)
}

