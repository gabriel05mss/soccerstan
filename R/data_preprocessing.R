#' Adjust results to format accepted by the model
#'@description
#'Categorizes the results into the format accepted by categorical models.
#'
#' @param data A data frame that contains the scoreboard of the matches
#' @param home_gols Name of the column that contains the goals scored by the home teams
#' @param away_gols Name of the column that contains the goals scored by the away teams
#'
#' @return A data frame composed of the original data and a column 'R' that categorizes the results to be used in categorical models,
#' where 1 indicates a home team victory, 2 indicates a draw, and 3 indicates an away team victory.
#' @examples
#' \dontrun{
#'   data("BrazilianSoccer2021")
#'   format_data <- count_to_ordinal_match(data = BrazilianSoccer2021,
#'   home_gols = "home_team_goals",
#'   away_gols = "away_team_goals" )}
#'
#' @export
count_to_ordinal_match <- function(data, home_gols, away_gols) {
  col_df <- names(data)
  col_param <- list(home_gols, away_gols)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "The specified columns were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }
  results <- vector("integer", length(data))

  for (i in 1:nrow(data)) {
    y1 <- data[[home_gols]]
    y2 <- data[[away_gols]]
    if (y1[i] > y2[i]) {
      results[i] <- "1"
    } else if (y1[i] == y2[i]) {
      results[i] <- "2"
    } else {
      results[i] <- "3"
    }
  }
  R <- as.numeric(results)
  data <- cbind(data, R)
  return(data)
}
