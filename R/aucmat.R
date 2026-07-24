# ==============================================================================
# aucmat() — Matrix-first biomarker screening with direction-preserving AUC
# ==============================================================================

#' Screen a biomarker matrix against a binary outcome
#'
#' Computes direction-preserving raw AUC, discrimination strength, and
#' inferential statistics for every biomarker in a numeric matrix against
#' a binary outcome.  The package will never silently reverse a biomarker
#' to force its reported AUC above 0.5.
#'
#' @param X Numeric matrix or data.frame. Samples in rows, biomarkers in
#'   columns.  Column names must be unique and non-empty.
#' @param y Binary outcome vector.  Logical (`TRUE` = positive), numeric
#'   `0/1` (`1` = positive), factor, or character with exactly two
#'   observed levels.
#' @param positive Positive class label.  Required when `y` is a character
#'   or factor with ambiguous ordering.  Ignored for logical and numeric
#'   `0/1` outcomes.
#' @param ci Confidence interval method: `"delong"` (default),
#'   `"bootstrap"`, or `"none"`.  Note: `"none"` disables all inference
#'   (standard errors, confidence intervals, and p-values), so multiplicity
#'   adjustment will produce `NA` q-values.
#' @param conf_level Confidence level in (0, 1).  Default 0.95.
#' @param alternative Alternative hypothesis: `"two.sided"` (default),
#'   `"greater"`, or `"less"`.
#' @param adjust Multiplicity adjustment: `"BH"` (default), `"holm"`,
#'   `"bonferroni"`, or `"none"`.
#' @param na_action `"featurewise"` (default) uses all subjects with
#'   observed values for each biomarker independently.  `"complete"` uses
#'   only subjects with complete observations across all biomarkers.
#' @param boot_n Number of bootstrap replicates when `ci = "bootstrap"`.
#'   Must be an integer of at least 2.
#' @param seed Optional integer seed for bootstrap reproducibility.
#' @param retain_data If `TRUE`, retain `X` and `y` in the result object
#'   for interactive plotting.  Default `FALSE`.
#' @param feature_metadata Optional data.frame with metadata about
#'   biomarkers (rownames must match column names of `X`).
#'
#' @return An object of class `aucmat_screen`, a list with components:
#'   `results`, `sample_summary`, `settings`, `call`, and optionally
#'   `feature_metadata`, `X`, `y`.
#'
#' @export
#' @importFrom stats p.adjust pnorm qnorm sd var complete.cases
#' @importFrom rlang .data
#'
#' @examples
#' set.seed(42)
#' X <- matrix(rnorm(100 * 20), nrow = 100)
#' colnames(X) <- paste0("bm", 1:20)
#' y <- rep(c(0, 1), each = 50)
#' fit <- aucmat(X, y)
#' print(fit)
#' head(as.data.frame(fit))
aucmat <- function(X,
                   y,
                   positive       = NULL,
                   ci             = c("delong", "bootstrap", "none"),
                   conf_level     = 0.95,
                   alternative    = c("two.sided", "greater", "less"),
                   adjust         = c("BH", "holm", "bonferroni", "none"),
                   na_action      = c("featurewise", "complete"),
                   boot_n         = 2000,
                   seed           = NULL,
                   retain_data    = FALSE,
                   feature_metadata = NULL) {

  ci         <- match.arg(ci)
  alternative <- match.arg(alternative)
  adjust    <- match.arg(adjust)
  na_action <- match.arg(na_action)

  # ---- 0. Validate scalar arguments ----
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      is.na(conf_level) || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1)
    stop("conf_level must be a single value in (0, 1).")
  if (!is.numeric(boot_n) || length(boot_n) != 1L ||
      is.na(boot_n) || !is.finite(boot_n) ||
      boot_n != floor(boot_n) || boot_n < 2L)
    stop("boot_n must be a single integer >= 2.")
  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L ||
       is.na(seed) || !is.finite(seed) || seed != floor(seed) ||
       seed < 0 || seed > .Machine$integer.max))
    stop("seed must be a single integer between 0 and ",
         .Machine$integer.max, ", or NULL.")
  if (!is.logical(retain_data) || length(retain_data) != 1L || is.na(retain_data))
    stop("retain_data must be TRUE or FALSE.")

  # ---- 1. Validate and normalise inputs ----
  if (!is.matrix(X) && !is.data.frame(X))
    stop("X must be a numeric matrix or data.frame.")
  X <- as.matrix(X)
  if (!is.numeric(X))
    stop("All columns of X must be numeric.")
  if (nrow(X) == 0L)
    stop("X has 0 rows.")
  cn <- colnames(X)
  if (is.null(cn) || anyDuplicated(cn) || any(cn == ""))
    stop("Column names of X must be unique and non-empty.")
  if (any(is.infinite(X)))
    stop("X contains infinite values. Columns: ",
         paste(cn[apply(X, 2, function(v) any(is.infinite(v)))], collapse = ", "))

  if (!is.null(feature_metadata)) {
    if (!is.data.frame(feature_metadata))
      stop("feature_metadata must be a data.frame or NULL.")
    fm_nms <- rownames(feature_metadata)
    if (is.null(fm_nms) || anyDuplicated(fm_nms) ||
        length(fm_nms) != length(cn) || !setequal(fm_nms, cn))
      stop("rownames(feature_metadata) must exactly match column names of X.")
    feature_metadata <- feature_metadata[cn, , drop = FALSE]
  }

  if (length(y) != nrow(X))
    stop("Length of y (", length(y), ") must match nrow(X) (", nrow(X), ").")

  n_original <- nrow(X)
  n_missing_original <- colSums(is.na(X))

  # Normalise outcome
  y_norm <- .normalize_binary_y(y, positive)

  # Remove observations with missing outcomes
  keep_y <- !is.na(y_norm)
  if (!all(keep_y)) {
    X <- X[keep_y, , drop = FALSE]
    y_norm <- y_norm[keep_y]
  }
  if (nrow(X) == 0L)
    stop("All rows removed because y was entirely NA.")

  pos <- y_norm == levels(y_norm)[2L]
  neg <- !pos

  if (sum(pos) < 1L || sum(neg) < 1L)
    stop("y must contain at least one positive and one negative observation.")

  # ---- 2. Missing-data masks ----
  n_excluded_complete <- 0L

  if (na_action == "complete") {
    complete_mask <- stats::complete.cases(X)
    if (!all(complete_mask)) {
      n_excluded_complete <- sum(!complete_mask)
      X       <- X[complete_mask, , drop = FALSE]
      pos     <- pos[complete_mask]
      neg     <- neg[complete_mask]
      y_norm  <- y_norm[complete_mask]  # keep y consistent for retain_data
    }
  }

  missing_fraction <- n_missing_original / n_original
  n_analysis <- nrow(X)

  # ---- 3. Matrix AUC computation ----
  results <- .compute_matrix_auc(X, pos, neg)

  # ---- 3b. Precision-Recall AUC ----
  prauc_df <- .compute_matrix_prauc(X, pos, neg)
  results$prauc <- prauc_df$prauc

  results$n_total          <- n_original
  results$n_missing        <- n_missing_original
  results$missing_fraction <- missing_fraction

  # ---- 4. Inference ----
  results <- with_seed(
    seed,
    .apply_inference(
      results, X, pos, neg,
      ci = ci, conf_level = conf_level,
      boot_n = boot_n, alternative = alternative
    )
  )

  # ---- 5. Multiplicity adjustment ----
  results$q_value <- .adjust_pvalues(results$p_value, method = adjust)

  # ---- 6. Rank by auc_strength descending ----
  ord <- order(results$auc_strength, decreasing = TRUE, na.last = TRUE)
  results <- results[ord, , drop = FALSE]
  results$rank <- seq_len(nrow(results))
  rownames(results) <- NULL

  # ---- 7. Feature warnings ----
  results$warning <- NA_character_
  lo_pos <- results$n_pos < 10L & results$status == "ok"
  lo_neg <- results$n_neg < 10L & results$status == "ok"
  results$warning[lo_pos & lo_neg] <- "small_class_counts"
  results$warning[lo_pos & !lo_neg] <- "small_positive"
  results$warning[!lo_pos & lo_neg] <- "small_negative"
  hi_miss <- results$missing_fraction > 0.5 & results$status == "ok"
  results$warning[hi_miss] <- ifelse(
    is.na(results$warning[hi_miss]),
    "high_missingness",
    paste(results$warning[hi_miss], "high_missingness", sep = ";")
  )

  # ---- 8. Assemble result object ----
  sample_summary <- list(
    n_original           = n_original,
    n_excluded_missing_y = sum(!keep_y),
    n_excluded_complete  = n_excluded_complete,
    n_analysis           = n_analysis,
    n_positive           = sum(pos),
    n_negative           = sum(neg),
    positive_class       = levels(y_norm)[2L],
    negative_class       = levels(y_norm)[1L]
  )

  settings <- list(
    ci          = ci,
    conf_level  = conf_level,
    alternative = alternative,
    adjust      = adjust,
    na_action   = na_action,
    boot_n      = boot_n
  )

  out <- list(
    results          = results,
    sample_summary   = sample_summary,
    settings         = settings,
    call             = match.call(),
    feature_metadata = feature_metadata
  )

  if (isTRUE(retain_data)) {
    out$X <- X
    out$y <- y_norm
  }

  class(out) <- "aucmat_screen"
  out
}
