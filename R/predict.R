Cumulative_logit <- function(fit, formula = ~1, new_data, home_index, away_index) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  P <- update(formula, ~ . - 1)
  P1 <- model.matrix(P, new_data)

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  level <- fit_data$level
  c <- fit_data$c

  matriz <- t(P1)

  outcome <- numeric(nrow(new_data))

  if (ncol(P1) != 0) {
    tryCatch(
      {
        beta <- fit_data$beta
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta) != ncol(P1)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a] + beta %*% matriz[, g]
        prob_games[, 1] <- exp(c[, 1] + eta_aux) / (1 + exp(c[, 1] + eta_aux))
        prob_games[, 2] <- (exp(c[, 2] + eta_aux) / (1 + exp(c[, 2] + eta_aux))) - prob_games[, 1]
        prob_games[, 3] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  } else {
    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a]
        prob_games[, 1] <- exp(c[, 1] + eta_aux) / (1 + exp(c[, 1] + eta_aux))
        prob_games[, 2] <- (exp(c[, 2] + eta_aux) / (1 + exp(c[, 2] + eta_aux))) - prob_games[, 1]
        prob_games[, 3] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  }

  outcome.tbl <- cbind(new_data, R = outcome)
  return(list(outcome.tbl = outcome.tbl, FreqByCategory = freq_df))
}

Cumulative_probit <- function(fit, formula = ~1, new_data, home_index, away_index) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  P <- update(formula, ~ . - 1)
  P1 <- model.matrix(P, new_data)

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  level <- fit_data$level
  c <- fit_data$c

  matriz <- t(P1)

  outcome <- numeric(nrow(new_data))

  if (ncol(P1) != 0) {
    tryCatch(
      {
        beta <- fit_data$beta
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta) != ncol(P1)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a] + beta %*% matriz[, g]
        prob_games[, 1] <- pnorm(c[, 1] + eta_aux)
        prob_games[, 2] <- (pnorm(c[, 2] + eta_aux)) - prob_games[, 1]
        prob_games[, 3] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  } else {
    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a]
        prob_games[, 1] <- pnorm(c[, 1] + eta_aux)
        prob_games[, 2] <- (pnorm(c[, 2] + eta_aux)) - prob_games[, 1]
        prob_games[, 3] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  }

  outcome.tbl <- cbind(new_data, R = outcome)
  return(list(outcome.tbl = outcome.tbl, FreqByCategory = freq_df))
}

Adjacents_categories <- function(fit, formula = ~1, new_data, home_index, away_index) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  P <- update(formula, ~ . - 1)
  P1 <- model.matrix(P, new_data)

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  level <- fit_data$level
  c <- fit_data$c

  matriz <- t(P1)

  outcome <- numeric(nrow(new_data))

  if (ncol(P1) != 0) {
    tryCatch(
      {
        beta <- fit_data$beta
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta) != ncol(P1)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a] + beta %*% matriz[, g]
        prob_games[, 3] <- 1 / (1 + exp(c[, 1] + c[, 2] + 2 * eta_aux) + exp(c[, 2] + eta_aux))
        prob_games[, 2] <- prob_games[, 3] * exp(c[, 2] + eta_aux)
        prob_games[, 1] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  } else {
    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a]
        prob_games[, 3] <- 1 / (1 + exp(c[, 1] + c[, 2] + 2 * eta_aux) + exp(c[, 2] + eta_aux))
        prob_games[, 2] <- prob_games[, 3] * exp(c[, 2] + eta_aux)
        prob_games[, 1] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  }

  outcome.tbl <- cbind(new_data, R = outcome)
  return(list(outcome.tbl = outcome.tbl, FreqByCategory = freq_df))
}

Continuation_ratio <- function(fit, formula = ~1, new_data, home_index, away_index) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  P <- update(formula, ~ . - 1)
  P1 <- model.matrix(P, new_data)

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  level <- fit_data$level
  c <- fit_data$c

  matriz <- t(P1)

  outcome <- numeric(nrow(new_data))

  if (ncol(P1) != 0) {
    tryCatch(
      {
        beta <- fit_data$beta
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta) != ncol(P1)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a] + beta %*% matriz[, g]
        prob_games[, 3] <- 1 / (1 + exp(c[, 1] + c[, 2] + 2 * eta_aux) + exp(c[, 1] + eta_aux) + exp(c[, 2] + eta_aux))
        prob_games[, 2] <- prob_games[, 3] * exp(c[, 2] + eta_aux)
        prob_games[, 1] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  } else {
    for (g in 1:nrow(new_data)) {
      prob_games <- matrix(0, nrow = nrow(level), ncol = 3)
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      if (h > 0 && h <= ncol(level) && a > 0 && a <= ncol(level)) {
        eta_aux <- level[, h] - level[, a]
        prob_games[, 3] <- 1 / (1 + exp(c[, 1] + c[, 2] + 2 * eta_aux) + exp(c[, 1] + eta_aux) + exp(c[, 2] + eta_aux))
        prob_games[, 2] <- prob_games[, 3] * exp(c[, 2] + eta_aux)
        prob_games[, 1] <- 1 - (prob_games[, 1] + prob_games[, 2])

        results_crude <- numeric(nrow(prob_games))
        for (j in 1:nrow(level)) {
          results_crude[j] <- tryCatch(
            {
              draw <- sample(1:3, size = 1, prob = prob_games[j, ])
              draw
            },
            error = function(e) {
              warning(sprintf("For game %d, an error occurred while sampling: %s", g, e$message))
              0
            }
          )
        }

        freq <- table(results_crude)

        freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
        freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

        freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
        moda <- as.numeric(names(freq)[freq == max(freq)])

        if (sum(moda == 0) == 1) {
          warning(paste("Estimated values do not generate meaningful conclusions for the game", g, "0 has been added as a fallback"))
          outcome[g] <- 0
        } else {
          outcome[g] <- moda
        }
      } else {
        stop("There is no team with this index in the line", g)
      }
    }
  }

  outcome.tbl <- cbind(new_data, R = outcome)
  return(list(outcome.tbl = outcome.tbl, FreqByCategory = freq_df))
}

#' categorical prediction for future games
#'
#' @description
#' Make categorical predictions of future games. You can see the models assumptions and formula typing \code{?fit_ordinal} in the console
#'
#' @param model Selects which method will be used to make the prediction:
#' - `"Cumulative Logit"`
#' - `"Cumulative Probit"`
#' - `"Adjacents Categories Logit"`
#' - `"Continuation Ratio Logit"`
#' - Use the same method used in the model fitting
#' @param fit Object 'stanfit'
#' @param formula Use the same formula used to fit the model, but without the response variable
#' @param new_data The data frame with the variables specified in the formula
#' @param home_index The name of the column that indicates the indices of the home teams
#' @param away_index The name of the column that indicates the indices of the away teams
#'
#' @return A list that contains, A data frame composed of the original data and a column 'R' with the categorical results,
#' where 1 indicates a home team victory, 2 indicates a draw, and 3 indicates an away team victory. And a data frame with the absolute frequency of each result.
#'
#' @examples
#' \dontrun{
#'   data("BrazilianSoccer2021")
#'
#'   format_data <- count_to_ordinal_match(data = BrazilianSoccer2021,
#'   home_gols = "home_team_goals",
#'   away_gols = "away_team_goals" )
#'
#'   train <- subset(format_data, round <= 37)
#'   test <- subset(format_data, round == 38)
#'
#'   hyperparameters <- list(location_hyp = 0,
#'   scale_hyp = 2.5,
#'   mu_c1_hyp = 0,
#'   sigma_c1_hyp = 5,
#'   mu_c2_hyp = 1,
#'   sigma_c2_hyp = 5,
#'   mu_beta_hyp = 0,
#'   sigma_beta_hyp = 10)
#'
#'   model_fit <- fit_ordinal(model = "Cumulative Logit",
#'   formula = R ~ 1, data = train, home = "home_team", away = "away_team",
#'   hyperparameters = hyperparameters)
#'
#'   fit <- model_fit$fit
#'   dict <- as.data.frame(model_fit$index_dict)
#'
#'   test <- test[,-11]
#'
#'   #you need to load dplyr
#'
#'   test <- test |>
#'   left_join(dict, by = c("home_team" = "Teams")) |>
#'   rename(home_team_index = Index) |>
#'   left_join(dict, by = c("away_team" = "Teams")) |>
#'   rename(away_team_index = Index) |>
#'   mutate(
#'     home_team_index = as.numeric(home_team_index),
#'     away_team_index = as.numeric(away_team_index)
#'   )
#'
#'   pred <- predict_ordinal(model = "cumulative logit",
#'   fit = fit,
#'   formula = ~ 1,
#'   new_data = test,
#'   home_index = "home_team_index",
#'   away_index = "away_team_index")}
#'
#' @export
predict_ordinal <- function(model = c("Cumulative Logit", "Cumulative Probit", "Adjacents Categories Logit", "Continuation Ratio Logit"), fit, formula = ~1, new_data, home_index, away_index) {
  Model_lw <- stringr::str_to_lower(model)
  models <- c("cumulative logit", "cumulative probit", "adjacents categories logit", "continuation ratio logit")
  index_model <- match(Model_lw, models)
  if (is.na(index_model)) {
    stop(paste(
      "Error: model not found.\n",
      "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
    ))
  }

  prediction <- switch(Model_lw,
    "cumulative logit" = {
      Cumulative_logit(fit, formula, new_data, home_index, away_index)
    },
    "cumulative probit" = {
      Cumulative_probit(fit, formula, new_data, home_index, away_index)
    },
    "adjacents categories logit" = {
      Adjacents_categories(fit, formula, new_data, home_index, away_index)
    },
    "continuation ratio logit" = {
      Continuation_ratio(fit, formula, new_data, home_index, away_index)
    }
  )

  return(prediction)
}


Poisson <- function(fit, formula_home = ~1, formula_away = ~1, new_data, home_index, away_index, ic) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)

  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  b0 <- fit_data$b0
  home <- fit_data$home
  att <- fit_data$att
  def <- fit_data$def
  n_samples <- nrow(b0)

  L <- (50 - (ic/2))/100
  U <- 1 - L

  P_home <- update(formula_home, ~ . - 1)
  P_away <- update(formula_away, ~ . - 1)
  P1_home <- model.matrix(P_home, new_data)
  P1_away <- model.matrix(P_away, new_data)

  y1_mean <- numeric(nrow(new_data))
  y1_median <- numeric(nrow(new_data))
  y1_mode <- numeric(nrow(new_data))
  y1_ic_lower <- numeric(nrow(new_data))
  y1_ic_upper <- numeric(nrow(new_data))

  y2_mean <- numeric(nrow(new_data))
  y2_median <- numeric(nrow(new_data))
  y2_mode <- numeric(nrow(new_data))
  y2_ic_lower <- numeric(nrow(new_data))
  y2_ic_upper <- numeric(nrow(new_data))


  if (ncol(P1_home) != 0 && ncol(P1_away) != 0) {
    tryCatch(
      {
        beta_h <- fit_data$beta_h
        beta_a <- fit_data$beta_a
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta_h) != ncol(P1_home) || ncol(beta_a) != ncol(P1_away)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {

      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      theta_1 <- numeric(n_samples)
      theta_2 <- numeric(n_samples)

      for (j in 1:n_samples) {
        theta_1[j] <- b0[j] + home[j] + att[j, h] + def[j, a] + beta_h[j, ] %*% P1_home[g, ]
        theta_2[j] <- b0[j] + att[j, a] + def[j, h] + beta_a[j, ] %*% P1_away[g, ]
      }

      y1_new <- rpois(n_samples, lambda = exp(theta_1))
      y2_new <- rpois(n_samples, lambda = exp(theta_2))

      y1_mean[g] <- mean(y1_new)
      y1_median[g] <- median(y1_new)

      freq_1 <- table(y1_new)
      moda_1 <- as.numeric(names(freq_1)[freq_1 == max(freq_1)])
      y1_mode[g] <- moda_1

      y1_ic_lower[g] <- quantile(y1_new, L)
      y1_ic_upper[g] <- quantile(y1_new, U)

      y2_mean[g] <- mean(y2_new)
      y2_median[g] <- median(y2_new)

      freq_2 <- table(y2_new)
      moda_2 <- as.numeric(names(freq_2)[freq_2 == max(freq_2)])
      y2_mode[g] <- moda_2

      y2_ic_lower[g] <- quantile(y2_new, L)
      y2_ic_upper[g] <- quantile(y2_new, U)

      R <- numeric(n_samples)
      for (i in 1:n_samples) {
        if (y1_new[i] > y2_new[i]) {
          R[i] <- 1
        } else if (y1_new[i] == y2_new[i]) {
          R[i] <- 2
        } else {
          R[i] <- 3
        }
      }

      freq <- table(R)

      freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
      freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

      freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
    }
  } else {
    for (g in 1:nrow(new_data)) {
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      theta_1 <- b0 + home + att[, h] + def[, a]
      theta_2 <- b0 + att[, a] + def[, h]

      y1_new <- rpois(n_samples, lambda = exp(theta_1))
      y2_new <- rpois(n_samples, lambda = exp(theta_2))

      y1_mean[g] <- mean(y1_new)
      y1_median[g] <- median(y1_new)

      freq_1 <- table(y1_new)
      moda_1 <- as.numeric(names(freq_1)[freq_1 == max(freq_1)])
      y1_mode[g] <- moda_1

      y1_ic_lower[g] <- quantile(y1_new, L)
      y1_ic_upper[g] <- quantile(y1_new, U)

      y2_mean[g] <- mean(y2_new)
      y2_median[g] <- median(y2_new)

      freq_2 <- table(y2_new)
      moda_2 <- as.numeric(names(freq_2)[freq_2 == max(freq_2)])
      y2_mode[g] <- moda_2

      y2_ic_lower[g] <- quantile(y2_new, L)
      y2_ic_upper[g] <- quantile(y2_new, U)

      R <- numeric(n_samples)
      for (i in 1:n_samples) {
        if (y1_new[i] > y2_new[i]) {
          R[i] <- 1
        } else if (y1_new[i] == y2_new[i]) {
          R[i] <- 2
        } else {
          R[i] <- 3
        }
      }

      freq <- table(R)

      freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
      freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

      freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
    }
  }
  prediction <- cbind(new_data, y1_mean, y2_mean, y1_median, y2_median, y1_mode, y2_mode,y1_ic_lower, y1_ic_upper, y2_ic_lower, y2_ic_upper)

  return(list(prediction = prediction, FreqByCategory = freq_df))
}

negbinom <- function(fit, formula_home = ~1, formula_away = ~1, new_data, home_index, away_index, ic) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)

  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  b0 <- fit_data$b0
  home <- fit_data$home
  att <- fit_data$att
  def <- fit_data$def
  phi_home <- fit_data$phi_home
  phi_away <- fit_data$phi_away
  n_samples <- nrow(b0)

  L <- (50 - (ic/2))/100
  U <- 1 - L

  P_home <- update(formula_home, ~ . - 1)
  P_away <- update(formula_away, ~ . - 1)
  P1_home <- model.matrix(P_home, new_data)
  P1_away <- model.matrix(P_away, new_data)

  y1_mean <- numeric(nrow(new_data))
  y1_median <- numeric(nrow(new_data))
  y1_mode <- numeric(nrow(new_data))
  y1_ic_lower <- numeric(nrow(new_data))
  y1_ic_upper <- numeric(nrow(new_data))

  y2_mean <- numeric(nrow(new_data))
  y2_median <- numeric(nrow(new_data))
  y2_mode <- numeric(nrow(new_data))
  y2_ic_lower <- numeric(nrow(new_data))
  y2_ic_upper <- numeric(nrow(new_data))

  if (ncol(P1_home) != 0 && ncol(P1_away) != 0) {
    tryCatch(
      {
        beta_h <- fit_data$beta_h
        beta_a <- fit_data$beta_a
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta_h) != ncol(P1_home) || ncol(beta_a) != ncol(P1_away)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {

      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      theta_1 <- numeric(n_samples)
      theta_2 <- numeric(n_samples)

      for (j in 1:n_samples) {
        theta_1[j] <- b0[j] + home[j] + att[j, h] + def[j, a] + beta_h[j, ] %*% P1_home[g, ]
        theta_2[j] <- b0[j] + att[j, a] + def[j, h] + beta_a[j, ] %*% P1_away[g, ]
      }

      y1_new <- rnbinom(n_samples, mu = exp(theta_1), size = phi_home)
      y2_new <- rnbinom(n_samples, mu = exp(theta_2), size = phi_away)

      y1_mean[g] <- mean(y1_new)
      y1_median[g] <- median(y1_new)

      freq_1 <- table(y1_new)
      moda_1 <- as.numeric(names(freq_1)[freq_1 == max(freq_1)])
      y1_mode[g] <- moda_1

      y1_ic_lower[g] <- quantile(y1_new, L)
      y1_ic_upper[g] <- quantile(y1_new, U)

      y2_mean[g] <- mean(y2_new)
      y2_median[g] <- median(y2_new)

      freq_2 <- table(y2_new)
      moda_2 <- as.numeric(names(freq_2)[freq_2 == max(freq_2)])
      y2_mode[g] <- moda_2

      y2_ic_lower[g] <- quantile(y2_new, L)
      y2_ic_upper[g] <- quantile(y2_new, U)

      R <- numeric(n_samples)
      for (i in 1:n_samples) {
        if (y1_new[i] > y2_new[i]) {
          R[i] <- 1
        } else if (y1_new[i] == y2_new[i]) {
          R[i] <- 2
        } else {
          R[i] <- 3
        }
      }

      freq <- table(R)

      freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
      freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

      freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
    }
  } else {
    for (g in 1:nrow(new_data)) {
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      theta_1 <- b0 + home + att[, h] + def[, a]
      theta_2 <- b0 + att[, a] + def[, h]

      y1_new <- rnbinom(n_samples, mu = exp(theta_1), size = phi_home)
      y2_new <- rnbinom(n_samples, mu = exp(theta_2), size = phi_away)

      y1_mean[g] <- mean(y1_new)
      y1_median[g] <- median(y1_new)

      freq_1 <- table(y1_new)
      moda_1 <- as.numeric(names(freq_1)[freq_1 == max(freq_1)])
      y1_mode[g] <- moda_1

      y1_ic_lower[g] <- quantile(y1_new, L)
      y1_ic_upper[g] <- quantile(y1_new, U)

      y2_mean[g] <- mean(y2_new)
      y2_median[g] <- median(y2_new)

      freq_2 <- table(y2_new)
      moda_2 <- as.numeric(names(freq_2)[freq_2 == max(freq_2)])
      y2_mode[g] <- moda_2

      y2_ic_lower[g] <- quantile(y2_new, L)
      y2_ic_upper[g] <- quantile(y2_new, U)

      R <- numeric(n_samples)
      for (i in 1:n_samples) {
        if (y1_new[i] > y2_new[i]) {
          R[i] <- 1
        } else if (y1_new[i] == y2_new[i]) {
          R[i] <- 2
        } else {
          R[i] <- 3
        }
      }

      freq <- table(R)

      freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
      freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

      freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
    }
  }
  prediction <- cbind(new_data, y1_mean, y2_mean, y1_median, y2_median, y1_mode, y2_mode,y1_ic_lower, y1_ic_upper, y2_ic_lower, y2_ic_upper)

  return(list(prediction = prediction, FreqByCategory = freq_df))
}

ZIP <- function(fit, formula_home = ~1, formula_away = ~1, new_data, home_index, away_index, ic) {
  freq_df <- data.frame(home = character(0), away = character(0), freq_1 = numeric(0), freq_2 = numeric(0), freq_3 = numeric(0))

  col_df <- names(new_data)
  col_param <- list(home_index, away_index)
  col_nfound <- setdiff(col_param, col_df)

  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home_index and away_index were not found",
      paste(col_nfound, collapse = ", ")
    ))
  }

  fit_data <- rstan::extract(fit)
  b0 <- fit_data$b0
  home <- fit_data$home
  att <- fit_data$att
  def <- fit_data$def
  p_zero_h <- fit_data$p_zero_h
  p_zero_a <- fit_data$p_zero_a
  n_samples <- nrow(b0)

  L <- (50 - (ic/2))/100
  U <- 1 - L

  P_home <- update(formula_home, ~ . - 1)
  P_away <- update(formula_away, ~ . - 1)
  P1_home <- model.matrix(P_home, new_data)
  P1_away <- model.matrix(P_away, new_data)

  y1_mean <- numeric(nrow(new_data))
  y1_median <- numeric(nrow(new_data))
  y1_mode <- numeric(nrow(new_data))
  y1_ic_lower <- numeric(nrow(new_data))
  y1_ic_upper <- numeric(nrow(new_data))

  y2_mean <- numeric(nrow(new_data))
  y2_median <- numeric(nrow(new_data))
  y2_mode <- numeric(nrow(new_data))
  y2_ic_lower <- numeric(nrow(new_data))
  y2_ic_upper <- numeric(nrow(new_data))

  if (ncol(P1_home) != 0 && ncol(P1_away) != 0) {
    tryCatch(
      {
        beta_h <- fit_data$beta_h
        beta_a <- fit_data$beta_a
      },
      error = function(e) {
        stop("your fit object does not have a beta parameter, check if you are using the correct model")
      }
    )

    if (ncol(beta_h) != ncol(P1_home) || ncol(beta_a) != ncol(P1_away)) {
      stop("the number of beta parameters in your fit object does not correspond to model.matrix. you must use the same formula used to iterate the model")
    }

    for (g in 1:nrow(new_data)) {

      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      theta_1 <- numeric(n_samples)
      theta_2 <- numeric(n_samples)

      for (j in 1:n_samples) {
        theta_1[j] <- b0[j] + home[j] + att[j, h] + def[j, a] + beta_h[j, ] %*% P1_home[g, ]
        theta_2[j] <- b0[j] + att[j, a] + def[j, h] + beta_a[j, ] %*% P1_away[g, ]
      }

      y1_new <- rpois(n_samples, exp(theta_1)) * (1 - rbinom(n_samples, 1, (p_zero_h)))
      y2_new <- rpois(n_samples, exp(theta_2)) * (1 - rbinom(n_samples, 1, (p_zero_a)))

      y1_mean[g] <- mean(y1_new)
      y1_median[g] <- median(y1_new)

      freq_1 <- table(y1_new)
      moda_1 <- as.numeric(names(freq_1)[freq_1 == max(freq_1)])
      y1_mode[g] <- moda_1

      y1_ic_lower[g] <- quantile(y1_new, L)
      y1_ic_upper[g] <- quantile(y1_new, U)

      y2_mean[g] <- mean(y2_new)
      y2_median[g] <- median(y2_new)

      freq_2 <- table(y2_new)
      moda_2 <- as.numeric(names(freq_2)[freq_2 == max(freq_2)])
      y2_mode[g] <- moda_2

      y2_ic_lower[g] <- quantile(y2_new, L)
      y2_ic_upper[g] <- quantile(y2_new, U)

      R <- numeric(n_samples)
      for (i in 1:n_samples) {
        if (y1_new[i] > y2_new[i]) {
          R[i] <- 1
        } else if (y1_new[i] == y2_new[i]) {
          R[i] <- 2
        } else {
          R[i] <- 3
        }
      }

      freq <- table(R)

      freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
      freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

      freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
    }
  } else {
    for (g in 1:nrow(new_data)) {
      h <- new_data[[home_index]][g]
      a <- new_data[[away_index]][g]

      theta_1 <- b0 + home + att[, h] + def[, a]
      theta_2 <- b0 + att[, a] + def[, h]

      y1_new <- rpois(n_samples, exp(theta_1)) * (1 - rbinom(n_samples, 1, (p_zero_h)))
      y2_new <- rpois(n_samples, exp(theta_2)) * (1 - rbinom(n_samples, 1, (p_zero_a)))


      y1_mean[g] <- mean(y1_new)
      y1_median[g] <- median(y1_new)

      freq_1 <- table(y1_new)
      moda_1 <- as.numeric(names(freq_1)[freq_1 == max(freq_1)])
      y1_mode[g] <- moda_1

      y1_ic_lower[g] <- quantile(y1_new, L)
      y1_ic_upper[g] <- quantile(y1_new, U)

      y2_mean[g] <- mean(y2_new)
      y2_median[g] <- median(y2_new)

      freq_2 <- table(y2_new)
      moda_2 <- as.numeric(names(freq_2)[freq_2 == max(freq_2)])
      y2_mode[g] <- moda_2

      y2_ic_lower[g] <- quantile(y2_new, L)
      y2_ic_upper[g] <- quantile(y2_new, U)

      R <- numeric(n_samples)
      for (i in 1:n_samples) {
        if (y1_new[i] > y2_new[i]) {
          R[i] <- 1
        } else if (y1_new[i] == y2_new[i]) {
          R[i] <- 2
        } else {
          R[i] <- 3
        }
      }

      freq <- table(R)

      freq_table <- as.numeric(freq[names(freq) %in% c("1", "2", "3")])
      freq_table <- c(freq_table, rep(0, 3 - length(freq_table)))

      freq_df <- rbind(freq_df, data.frame(home = h, away = a, freq_1 = freq_table[1], freq_2 = freq_table[2], freq_3 = freq_table[3]))
    }
  }

  prediction <- cbind(new_data, y1_mean, y2_mean, y1_median, y2_median, y1_mode, y2_mode,y1_ic_lower, y1_ic_upper, y2_ic_lower, y2_ic_upper)

  return(list(prediction = prediction, FreqByCategory = freq_df))
}


#' count prediction for future games
#'
#' @description
#' Uses discrete distributions and the fitted model to make game score predictions
#'
#'
#' @param model Selects which method will be used to make the prediction:
#' - `"Poisson"`
#' - `"Negative Binomial"`
#' - `"Zero Inflated Poisson"`
#' - Use the same method used in the model fitting
#' @param fit Object 'stanfit'
#' @param formula_home Use the same formula_home used to fit the model, but without the response variable
#' @param formula_away Use the same formula_away used to fit the model, but without the response variable
#' @param new_data The data frame with the variables specified in the formulas
#' @param home_index The name of the column that indicates the indices of the home teams
#' @param away_index The name of the column that indicates the indices of the away teams
#' @param ic Credible level of th interval
#'
#' @return A list containing the new_data with the centrality measures for the estimated goals and a matrix with the absolute frequency of the categorized results
#'
#' @examples
#' \dontrun{
#'   data("BrazilianSoccer2021")
#'
#'   train <- subset(BrazilianSoccer2021, round <= 37)
#'   test <- subset(BrazilianSoccer2021, round == 38)
#'
#'   hyperparameters <- list(b0_mu_hyp = 0,
#'   b0_sigma_hyp = 10,
#'   home_mu_hyp = 0,
#'   home_sigma_hyp = 10,
#'   sd_att_location_hyp = 0,
#'   sd_att_scale_hyp = 5,
#'   sd_def_location_hyp = 0,
#'   sd_def_scale_hyp = 5,
#'   beta_h_mu_hyp = 0,
#'   beta_h_sigma_hyp = 10,
#'   beta_a_mu_hyp = 0,
#'   beta_a_sigma_hyp = 10,
#'   p_zero_h_alpha_hyp = 2,
#'   p_zero_h_beta_hyp = 2,
#'   p_zero_a_alpha_hyp = 2,
#'   p_zero_a_beta_hyp = 2)
#'
#'   model_fit <- fit_counting(model = "Zero inflated Poisson",
#'   formula_home = home_team_goals ~ 1,
#'   formula_away = away_team_goals ~ 1,
#'   data = train,
#'   home = "home_team",
#'   away = "away_team",
#'   hyperparameters = hyperparameters)
#'
#'   fit <- model_fit$fit
#'   dict <- as.data.frame(model_fit$index_dict)
#'
#'   test <- test |>
#'   left_join(dict, by = c("home_team" = "Teams")) |>
#'   rename(home_team_index = Index) |>
#'   left_join(dict, by = c("away_team" = "Teams")) |>
#'   rename(away_team_index = Index) |>
#'   mutate(
#'     home_team_index = as.numeric(home_team_index),
#'     away_team_index = as.numeric(away_team_index)
#'   )
#'
#'   pred <- predict_counting(model = "Zero inflated poisson",
#'   fit = fit,
#'   formula_home = ~ 1,
#'   formula_away = ~ 1,
#'   new_data = test,
#'   home_index = "home_team_index",
#'   away_index = "away_team_index",
#'   ic = 95)}
#'
#' @export
#' @importFrom stats median
predict_counting <- function(model = c("Poisson", "Negative Binomial", "Zero Inflated Poisson"), fit, formula_home = ~1, formula_away = ~1, new_data, home_index, away_index, ic = 95) {
  Model_lw <- stringr::str_to_lower(model)
  models <- c("poisson", "negative binomial", "zero inflated poisson")
  index_model <- match(Model_lw, models)
  if (is.na(index_model)) {
    stop(paste(
      "Error: model not found.\n",
      "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
    ))
  }

  prediction <- switch(Model_lw,
    "poisson" = {
      Poisson(fit, formula_home, formula_away, new_data, home_index, away_index, ic)
    },
    "negative binomial" = {
      negbinom(fit, formula_home, formula_away, new_data, home_index, away_index, ic)
    },
    "zero inflated poisson" = {
      ZIP(fit, formula_home, formula_away, new_data, home_index, away_index, ic)
    }
  )

  return(prediction)
}
