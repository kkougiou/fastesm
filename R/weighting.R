# Per-split metrics are kept on their original scale until after averaging.
#' @noRd
.fesm_fold_metric <- function(y, prediction, weighting) {
  switch(weighting,
    somers_d = .fastesm_auc(y, prediction),
    max_tss = .fastesm_max_tss(y, prediction)$max_tss,
    cbi = .fastesm_cbi(prediction[y == 1L], prediction[y == 0L])$cbi,
    equal = 1.0
  )
}

#' @noRd
.fesm_mean_fold_weight <- function(scores, weighting) {
  if (weighting == "equal") return(1.0)
  score <- mean(scores, na.rm = TRUE)
  if (!is.finite(score)) return(0)
  if (weighting == "somers_d") score <- 2 * score - 1
  max(score, 0)
}
