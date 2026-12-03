#' filter_metadata_by_cohorts
#'
#' Filters metadata to only the selected cohorts.
#'
#' @param metadata A dataframe with samples to cohort mapping.
#' @param condition A metadata column where cohorts are present.
#' @param selected_cohorts A vector of cohorts to filter by. At least 2 are
#'   required (ANOVA needs at least 2 groups to compare). If fewer than 2 are
#'   selected, or fewer than 2 selected cohorts are found in the data, returns
#'   metadata with zero rows and shows a warning notification.
#' @return A dataframe of filtered metadata. Returns zero rows if fewer than
#'   2 cohorts are selected or fewer than 2 of the selected cohorts are found
#'   in the data.
#' @examples 
#' filter_metadata_by_cohorts(metadata_df, 'Cohort', c("Cohort1", "Cohort2"))
#' @import dplyr
#' @export
filter_metadata_by_cohorts <- function(metadata, condition = 'Cohort', selected_cohorts = NULL){
  message("Filter Metadata Started...")
  require(dplyr)

  # ANOVA requires at least 2 cohorts to compare
  if (identical(selected_cohorts, NULL) || length(selected_cohorts) < 2) {
    message("Fewer than 2 cohorts selected!")
    tryCatch(
      shiny::showNotification("Please select at least 2 cohorts.", type = "warning", duration = 8),
      error = function(e) NULL
    )
    return (metadata[0, , drop = FALSE])
  }

  common_cohorts <- base::intersect(selected_cohorts, metadata[,condition])
  if (length(common_cohorts) < 2){
    # Fewer than 2 of the selected cohorts actually exist in the data: warn and
    # return zero rows, never fall back to the full/unfiltered metadata
    message("Fewer than 2 of the selected cohorts were found in the data!")
    tryCatch(
      shiny::showNotification("Please select at least 2 cohorts.", type = "warning", duration = 8),
      error = function(e) NULL
    )
    filtered_metadata_df <- metadata[0, , drop = FALSE]
  } else {
    filtered_metadata_df <- dplyr::filter(metadata, .data[[condition]] %in% common_cohorts)
  }

  message("Filter Metadata Completed...")

  return (filtered_metadata_df)
}