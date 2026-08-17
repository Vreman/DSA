### PDSA generalized functions ###
### Reusable building blocks extracted from PDSA.R's nested-loop workflow:
### outer loop = parameter x percentile scenario, inner loop = PSA draws per scenario.

### ---------------------------- Data loading ------------------------------ ###

#' Read and stack multiple PSA output CSVs
#' @param files character vector of file paths
#' @param row_range optional integer index to subset rows from each file before stacking
#'   (e.g. to drop a stray header/index row, as PDSA.R did with [2:504001,])
load_psa_files <- function(files, sep = ";", dec = ",", row_range = NULL) {
  dat_list <- lapply(files, function(f) {
    d <- read.csv2(f, header = TRUE, sep = sep, dec = dec)
    if (!is.null(row_range)) d <- d[row_range, ]
    d
  })
  do.call(rbind, dat_list)
}

#' Null out rows where a column exceeds (or falls below) a threshold
exclude_outliers <- function(df, col, threshold, direction = c("above", "below")) {
  direction <- match.arg(direction)
  idx <- if (direction == "above") which(df[[col]] > threshold) else which(df[[col]] < threshold)
  df[idx, ] <- NA
  df
}

### ------------------------- Scenario bookkeeping -------------------------- ###

#' Percentile grid for the outer sweep, e.g. 21 points at step 0.05: 0.025..0.475, 0.5, 0.525..0.975
#' Kept as a two-sided sequence (half-step around the median) to match how these grids are conventionally built.
percentile_grid <- function(step = 0.05, tail_prob = 0.025) {
  lower <- seq(tail_prob, 0.5 - step / 2, by = step)
  upper <- seq(0.5 + step / 2, 1 - tail_prob, by = step)
  c(lower, 0.5, upper)
}

#' Repeat a percentile grid across parameters, in row order (grid varies fastest)
percentile_grid_full <- function(grid, n_params) rep(grid, n_params)

#' Build the scenario id (parval) that identifies one (parameter, scenario) block
#' across n_params * n_scenarios blocks, each block repeated n_draws times, whole thing repeated n_files times
assign_scenario_id <- function(n_params, n_scenarios, n_draws, n_files = 1) {
  rep(rep(seq_len(n_params * n_scenarios), each = n_draws), n_files)
}

### ------------------------------ Aggregation ------------------------------ ###

#' Collapse inner-loop PSA draws to one mean (or other summary) row per scenario id
aggregate_by_scenario <- function(df, scenario_col, value_cols, fun = mean, ...) {
  aggregate(df[value_cols], by = list(scenario = df[[scenario_col]]), FUN = fun, ...)
}

### ------------------------------ Outcomes --------------------------------- ###

calc_icer <- function(IncrC, IncrQ) IncrC / IncrQ
calc_inmb <- function(IncrQ, IncrC, wtp) IncrQ * wtp - IncrC
calc_rel_outcome <- function(x, basecase) x - basecase

#' Center an outcome on each parameter's OWN base-case scenario (not the global base case).
#' Matches by parameter name rather than row position/order, unlike the original rep()-based centering.
center_by_parameter <- function(df, param_col, value_col, scenario_col, base_scenario) {
  is_base <- df[[scenario_col]] == base_scenario
  base_lookup <- setNames(df[[value_col]][is_base], as.character(df[[param_col]][is_base]))
  df[[value_col]] - base_lookup[as.character(df[[param_col]])]
}

### ------------------------------ Dominance -------------------------------- ###

#' Dominance label per scenario (kept separate from alpha weighting, unlike PDSA.R's within() block
#' which accidentally overwrote the label with a numeric alpha value)
flag_dominance <- function(IncrC, IncrQ) {
  out <- rep(NA_character_, length(IncrC))
  out[IncrC <= 0 & IncrQ > 0]  <- "Dominates"
  out[IncrC > 0  & IncrQ <= 0] <- "Dominated"
  out
}

#' Plot alpha/opacity weights by dominance status
flag_alpha <- function(IncrC, IncrQ, alpha_dominant = 0.45, alpha_dominated = 0.8, alpha_other = 0.5) {
  out <- rep(alpha_other, length(IncrC))
  out[IncrC <= 0 & IncrQ > 0] <- alpha_dominant
  out[IncrC > 0  & IncrQ <= 0] <- alpha_dominated
  out
}

### ------------------------------- Ordering -------------------------------- ###

#' Factor levels for a parameter column, ordered by absolute outcome range (for tornado plots)
order_params_by_range <- function(df, param_col, value_col) {
  ranges <- tapply(df[[value_col]], df[[param_col]], function(x) abs(diff(range(x, na.rm = TRUE))))
  factor(df[[param_col]], levels = names(sort(ranges)))
}

### -------------------------------- Plots ----------------------------------- ###

library(ggplot2)
library(forcats)

#' Generic tornado/DSA bar plot, parameterized by column names instead of copy-pasted per script
build_dsa_tornado <- function(df, param_col, value_col, fill_col, order_col,
                               y_label, breaks, limits, labels,
                               alpha_col = NULL, basecase_line = NULL) {
  aes_bar <- aes(x = fct_reorder(.data[[param_col]], .data[[order_col]], .desc = FALSE))
  if (!is.null(alpha_col)) aes_bar$alpha <- as.name(alpha_col)

  p <- ggplot(df, aes(x = .data[[param_col]], y = .data[[value_col]], fill = .data[[fill_col]])) +
    geom_bar(stat = "identity", position = "dodge", aes_bar) +
    scale_y_continuous(name = y_label, breaks = breaks, limits = limits, labels = labels) +
    scale_x_discrete(name = "Parameter") +
    theme(axis.ticks.y = element_blank(), panel.grid = element_blank(),
          panel.grid.major.x = element_line(colour = "grey80"),
          panel.grid.minor.x = element_line(colour = "grey80"),
          legend.title = element_blank(), legend.position = "bottom") +
    coord_flip()

  if (!is.null(alpha_col)) p <- p + scale_alpha(range = c(0.6, 1.0), guide = "none")
  if (!is.null(basecase_line)) p <- p + geom_hline(yintercept = basecase_line, color = "grey50")
  p + geom_hline(yintercept = 0, color = "grey50", linetype = "dashed")
}

#' Generic outcome-by-percentile line plot (one line per parameter across its scenario grid)
build_decile_lineplot <- function(df, x_col, y_col, group_col, y_label,
                                   breaks, limits, labels,
                                   x_breaks, x_labels, x_limits = c(0, 1)) {
  ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], group = .data[[group_col]])) +
    geom_line(aes(color = .data[[group_col]])) +
    geom_point(aes(color = .data[[group_col]])) +
    scale_y_continuous(name = y_label, breaks = breaks, limits = limits, labels = labels) +
    scale_x_continuous(name = "Percentile of parameter distribution",
                        breaks = x_breaks, labels = x_labels, limits = x_limits) +
    geom_hline(yintercept = 0, color = "grey50", linetype = "dashed") +
    theme(legend.title = element_blank(), legend.position = "right")
}

### -------------------------- End of pdsa_functions.R ----------------------- ###
