#' adjust results to format accepted by the model
#'
#' @param Data a data frame that contains the scoreboard of the matches
#' @param home_gols name of the column that contains the goals scored by the home teams
#' @param away_gols name of the column that contains the goals scored by the away teams
#'
#' @return A data frame composed of the original data and a column 'R' that categorizes the results to be used in categorical models,
#' where 1 indicates a home team victory, 2 indicates a draw, and 3 indicates an away team victory.
#' @export
format_for_model <- function(Data, home_gols, away_gols) {
  col_df <- names(Data)
  col_param <- list(home_gols, away_gols)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "The specified columns were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }
  results <- vector("integer", length(Data))

  for (i in 1:nrow(Data)) {
    y1 <- Data[[home_gols]]
    y2 <- Data[[away_gols]]
    if (y1[i] > y2[i]) {
      results[i] <- "1"
    } else if (y1[i] == y2[i]) {
      results[i] <- "2"
    } else {
      results[i] <- "3"
    }
  }
  R <- as.numeric(results)
  Data <- cbind(Data, R)
  return(Data)
}
