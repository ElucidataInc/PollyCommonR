#' compute_pca
#'
#' performs pca on the sample raw matrix
#'
#' @param sample_raw_mat matrix/dataframe containing raw values.
#' @param num Number of genes/metabolites to be used for pca.
#' @param center a logical value indicating whether the variables should be 
#' shifted to be zero centered. Alternately, a vector of length equal the 
#' number of columns of x can be supplied. The value is passed to scale.
#' @param scale a logical value indicating whether the variables should be 
#' scaled to have unit variance before the analysis takes place. The default
#'  is FALSE for consistency with S, but in general scaling is advisable. 
#'  Alternatively, a vector of length equal the number of columns of x can 
#'  be supplied. The value is passed to scale (base function).
#' @param tol Relative tolerance for treating a feature as constant: a feature is
#'  dropped when its standard deviation is <= tol * its largest absolute value.
#' @return A list of loadings and pc values, or NULL if fewer than 2 usable features remain
#' @examples
#' compute_pca(sample_raw_mat, num = 1000, center = TRUE, scale = TRUE)
#' @import stats
#' @export
compute_pca <- function(sample_raw_mat = NULL, num = NULL, center = TRUE, scale = TRUE,
                        tol = sqrt(.Machine$double.eps)) {
  message("Compute PCA Started...")
  require(stats)

  mat <- data.matrix(sample_raw_mat)

  # PCA needs at least 2 samples (columns); with 0 or 1 the SD test below has
  # nothing to measure and prcomp would fail with a misleading "cannot rescale" error.
  if (ncol(mat) < 2) {
    warning("Fewer than 2 samples; PCA not computed")
    return(NULL)
  }

  # Drop features with missing or infinite values first, so the SD test below
  # sees exactly the values prcomp would.
  mat <- mat[rowSums(!is.finite(mat)) == 0, , drop = FALSE]

  # Drop constant / near-constant features using the same SD prcomp uses when
  # scaling (centre, then sqrt(sum(x^2) / (n - 1))), with a relative tolerance
  if (nrow(mat) > 0) {
    feature_sd <- apply(mat, 1, function(x) {
      x <- x - mean(x)
      sqrt(sum(x^2) / max(1, length(x) - 1))
    })
    feature_max <- apply(abs(mat), 1, max)
    keep <- feature_sd > tol * feature_max
    if (any(!keep)) {
      message("compute_pca: dropped ", sum(!keep), " constant or near-constant feature(s)")
    }
    mat <- mat[keep, , drop = FALSE]
  }

  if (nrow(mat) < 2) {
    warning("Fewer than 2 usable features after removing constant, missing and infinite values; PCA not computed")
    return(NULL)
  }

  if (!identical(num, NULL)) {
    mad_vals <- matrixStats::rowMads(mat, na.rm = FALSE)
    top_idx  <- order(mad_vals, decreasing = TRUE)[seq_len(min(num, nrow(mat)))]
    data_mat <- t(mat[top_idx, , drop = FALSE])
  } else {
    data_mat <- t(mat)
  }

  pca_result     <- stats::prcomp(data_mat, center = center, scale. = scale)
  PCAObj_Summary <- summary(pca_result)

  message("Compute PCA Completed...")
  return(PCAObj_Summary)
}


