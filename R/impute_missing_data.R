#' impute_missing_data
#'
#' Impute missing data using the following methods: 
#' "exclude": Exclude features having missing values; 
#' "replace_by_zero": Replace missing values by zero; 
#' "feature_lod": Replace missing values by limit of detection (LoD, 1/5 of the minimum positive value of each feature); 
#' "feature_min": Replace missing values by 1/2 of the minimum values of each feature row; 
#' "feature_mean": Replace missing values by the mean values of each feature row; 
#' "feature_median": Replace missing values by the median values of each feature row; 
#' "feature_knn": Estimate missing values by k-nearest neighbours based on similar features - KNN (feature-wise); 
#' "sample_knn": Estimate missing values by k-nearest neighbours based on similar samples - KNN (sample-wise); 
#' "bpca": Estimate missing values by Bayesian PCA (BPCA) method; 
#' "ppca": Estimate missing values by probabilistic PCA (PPCA) method; 
#' "svdImpute": Estimate missing values by Singular Value Decomposition (SVD) method;
#'
#' @param sample_raw_mat A dataframe/matrix containing samples in columns and features in rows
#' @param method The method used to impute missing data
#' @return The dataframe with imputated missing data
#' @examples 
#' impute_missing_data(sample_raw_mat, method)
#' @export
impute_missing_data <- function(sample_raw_mat = NULL, method = NULL){
  message("Impute Missing Data Started...")
  
  if (identical(sample_raw_mat, NULL)){
    warning("The sample_raw_mat is NULL")
    return(NULL) 
  }  
  
  if (!identical(class(sample_raw_mat), "data.frame") && !identical(class(sample_raw_mat), "matrix")){
    warning("The sample_raw_mat is not a dataframe/matrix, please provide valid sample_raw_mat")
    return(NULL) 
  }
  
  if (identical(method, NULL)){
    warning("The method is NULL")
    return(NULL) 
  }
  
  all_methods <- c("exclude", "replace_by_zero", "feature_lod", "feature_lowest" ,"feature_min", "feature_mean", 
                   "feature_median", "feature_knn", "sample_knn", "bpca", "ppca", "svdImpute")  
  if (!(method %in% all_methods)){
    warning(paste0("Please select valid method from : ", paste(sQuote(all_methods), collapse = ", ")))
  }    
  
  sample_raw_mat <- as.matrix(sample_raw_mat)  
  if(identical(method, "exclude")){
    correct_data_bool <- apply(is.na(sample_raw_mat), 1, sum) == 0
    sample_raw_mat <- sample_raw_mat[correct_data_bool, , drop = FALSE]
  }
  else if(identical(method, "replace_by_zero")){
    sample_raw_mat <- t(apply(sample_raw_mat, 1, function(x){
      if(sum(is.na(x)) > 0){ x[is.na(x)] <- 0}
      return (x)
    }))
  }
  else if(identical(method, "feature_lod")){
    sample_raw_mat <- t(apply(sample_raw_mat, 1, function(x) {
      lod <- min(x[x > 0], na.rm = TRUE)/5
      x[x == 0 | is.na(x)] <- lod
      return(x)
    }))  
  }
  else if(identical(method, "feature_lowest")){
    sample_raw_mat_unlisted <- unlist(sample_raw_mat)
    sample_raw_mat_unlisted <- sample_raw_mat_unlisted[sample_raw_mat_unlisted[is.finite(sample_raw_mat_unlisted)]>0]
    min_val <- min(sample_raw_mat_unlisted, na.rm = TRUE)/10^5
    sample_raw_mat[sample_raw_mat == 0 | is.na(sample_raw_mat)] <- min_val
    return(sample_raw_mat)
  }
  else if(identical(method, "feature_min")){
    sample_raw_mat <- t(apply(sample_raw_mat, 1, function(x){
      if(sum(is.na(x)) > 0){ x[is.na(x)] <- min(x, na.rm = TRUE)/2}
      return (x)
    }))
  }    
  else if(identical(method, "feature_mean")){
    sample_raw_mat <- t(apply(sample_raw_mat, 1, function(x){
      if(sum(is.na(x)) > 0){ x[is.na(x)] <- mean(x, na.rm = TRUE)}
      return (x)
    }))
  }
  else if(identical(method, "feature_median")){
    sample_raw_mat <- t(apply(sample_raw_mat, 1, function(x){
      if(sum(is.na(x)) > 0){ x[is.na(x)] <- median(x, na.rm = TRUE)}
      return (x)
    }))
  }
  else if(identical(method, "feature_knn")){
    # Neighbours are the other features (rows)
    k <- knn_k_for_imputation(n_candidates = nrow(sample_raw_mat), method = method)
    if (!identical(k, NULL)) {
      sample_raw_mat <- impute::impute.knn(sample_raw_mat, k = k)$data
    }
  }
  else if(identical(method, "sample_knn")){
    # Neighbours are the other samples (columns)
    k <- knn_k_for_imputation(n_candidates = ncol(sample_raw_mat), method = method)
    if (!identical(k, NULL)) {
      sample_raw_mat <- t(impute::impute.knn(t(sample_raw_mat), k = k)$data)
    }
  }
  else if(method %in% c("bpca", "ppca", "svdImpute")){
    sample_raw_mat <- t(pcaMethods::pca(t(sample_raw_mat), nPcs =5, method = method, center=T)@completeObs)
  }
  else {
    message("\nNo imputation of missing data performed")
  }    
  
  sample_raw_mat <- as.data.frame(sample_raw_mat, stringsAsFactors = FALSE, check.names = FALSE)
  message("Impute Missing Data Completed...")
  
  return (sample_raw_mat)  
}

#' knn_k_for_imputation
#'
#' Choose k for impute::impute.knn so it never exceeds the number of available
#' neighbours. impute.knn defaults to k = 10; with fewer than 10 neighbours
#' (e.g. 6 samples -> 5 neighbours) it returns values outside the observed range.
#' Signals an "imputation_note" warning when k is reduced or KNN is skipped, so
#' callers (e.g. the Shiny app) can show it to the user.
knn_k_for_imputation <- function(n_candidates, method, default_k = 10){
  unit <- if (identical(method, "sample_knn")) "samples" else "features"
  k <- min(default_k, n_candidates - 1)

  if (k < 1) {
    signal_imputation_note(sprintf(
      "KNN imputation (%s) skipped: it needs at least 2 %s but found %d. Missing values were left as they are.",
      method, unit, n_candidates))
    return(NULL)
  }
  if (k < default_k) {
    signal_imputation_note(sprintf(
      "KNN imputation (%s): by default %d nearest neighbours (k = %d) are used, but the data has only %d %s (fewer than %d neighbours available), so %d nearest neighbours (k = %d) were used instead.",
      method, default_k, default_k, n_candidates, unit, default_k, k, k))
  }
  return(k)
}

#' signal_imputation_note
#'
#' Log a message and signal it as a warning of class "imputation_note".
#' Callers can catch that class to show it in a UI; otherwise it prints as a
#' normal warning.
#'
#' @param msg The message text
#' @keywords internal
signal_imputation_note <- function(msg){
  message(msg)
  warning(structure(class = c("imputation_note", "warning", "condition"),
                    list(message = msg, call = NULL)))
}
