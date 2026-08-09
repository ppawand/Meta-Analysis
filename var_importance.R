# =============================================================================
# var_importance()
# -----------------------------------------------------------------------------
# Changes vs. the original (Strobl et al. 2007 BMC Bioinformatics; 2008):
#   1. replace = FALSE  -> subsampling instead of bootstrap sampling, which
#      removes the bias toward high-cardinality / correlated predictors.
#   2. conditional = TRUE -> conditional permutation importance, so correlated
#      moderators (aridity, pH, irrigation, ecosystem...) don't steal credit.
#   3. Seeded and averaged over `nstab` re-seeded runs, with SD error bars, so
#      the ranking is shown with its run-to-run stability rather than as a
#      single noisy draw.
#
# Returns a ggplot (so `var_importance(df) + ggtitle(...)` and
# attaches the numeric table as attr(p, "importance_table").
#
# ** IMPORTANT for your main script **  You currently relabel the axis with
#    scale_x_discrete(labels = c("Ecosystem type", ...))
# which assumes a FIXED predictor order. Conditional importance can reorder the
# predictors, so a positional label vector may mislabel bars. Relabel by NAME
# instead, e.g.:
#    pred_labels <- c(env.type = "Climate region", pH.level = "Soil pH",
#                     ecosystem = "Ecosystem type", irrigation.status = "Irrigation",
#                     magnitude.of.warming = "Warming magnitude",
#                     warming.duration = "Warming duration",
#                     Warming.technique = "Warming methods")
#    p + scale_x_discrete(labels = pred_labels)
#
# NOTE: conditional = TRUE is SLOW. For quick iteration set conditional = FALSE
# and/or lower nstab; switch back on for the final figure.
# =============================================================================

var_importance <- function(data, seed = 1234, conditional = TRUE,
                           nstab = 20, ntree = 1000) {

  ctrl <- cforest_control(ntree = ntree, replace = FALSE)  # subsample, not bootstrap

  run_vi <- function(s) {
    set.seed(s)
    cf <- cforest(LRR ~ env.type + pH.level + ecosystem + irrigation.status +
                    magnitude.of.warming + warming.duration + Warming.technique,
                  data = data, controls = ctrl)
    varimp(cf, conditional = conditional)
  }

  vi_main <- run_vi(seed)
  preds   <- names(vi_main)

  # stability: repeat with shifted seeds, align by predictor name
  stab_mat <- sapply(seq_len(nstab), function(i) run_vi(seed + i)[preds])
  if (is.null(dim(stab_mat))) stab_mat <- matrix(stab_mat, nrow = length(preds),
                                                 dimnames = list(preds, NULL))

  ranked <- data.frame(predictor = preds,
                       index = rowMeans(stab_mat),
                       sd    = apply(stab_mat, 1, sd),
                       row.names = NULL)
  ranked <- ranked[order(ranked$index), ]                 # ascending for coord_flip
  ranked$predictor <- factor(ranked$predictor, levels = ranked$predictor)

  ranked_plot <- ggplot(ranked, aes(x = predictor, y = index)) +
    geom_bar(stat = "identity", fill = "grey30", col = "black") +
    geom_errorbar(aes(ymin = index - sd, ymax = index + sd), width = 0.2) +
    coord_flip() +
    labs(y = "Conditional importance (mean \u00b1 SD over runs)", x = NULL) +
    theme_bw()

  attr(ranked_plot, "importance_table") <- ranked[order(-ranked$index), ]
  return(ranked_plot)
}
