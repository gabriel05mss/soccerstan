#' generates simulated data from a soccer championship with categorical results
#'
#' @description
#' uses logistical functions to generate classifications regarding the results of matches in a simulated championship
#'
#' @param Model selects which method will be used to generate the data:
#' - `"Cumulative Logit"`
#' - `"Cumulative Probit"`
#' - `"Adjacents Categories Logit"`
#' - `"Continuation Ratio Logit"`
#' @param formula if you want to use a covariate when creating the data, add the formula without the response variable, (~ variables)
#' @param Data the data frame that contains the covariates
#' @param n_teams number of teams present in the championship whose data will be generated
#' @param level.sd standard deviation of the random effect that indicates the quality of each team, this effect has distribution N(0, level.sd)
#' @param alpha_1 first "cut point", controls the probability of each category
#' @param alpha_2 second "cut point", controls the probability of each category, must be greater than alpha_1
#' @param Beta vector that must have the size of the number of items added to the formula, is the coefficient of each covariate
#'
#' @return a data frame that contains the following columns:
#' - `"h"` indicate the indices of the home teams
#' - `"a"` indicate the indices of the away teams
#' - `"R"`result generated in categories where 1 indicates a home team victory, 2 a draw, and 3 an away team victory
#' @export
#' @importFrom stats model.matrix pnorm quantile rbinom rnbinom rpois update
#' @importFrom utils modifyList
gen_MatchOutcome <- function(Model = c("Cumulative Logit", "Cumulative Probit", "Adjacents Categories Logit", "Continuation Ratio Logit"), formula = NULL, Data = NULL, n_teams = 20, level.sd = 0.2, alpha_1 = -1.42, alpha_2 = -0.1, Beta = c()) {
  Model_lw <- stringr::str_to_lower(Model)
  h <- rep(1:n_teams, each = n_teams)
  a <- rep(1:n_teams, times = n_teams)

  Outcome_tbl <- data.frame(h, a)
  Outcome_tbl <- Outcome_tbl[Outcome_tbl$h != Outcome_tbl$a, ]

  n_games <- length(Outcome_tbl$h)

  level <- stats::rnorm(n_teams, 0, level.sd)
  prob_games <- matrix(0, n_games, 3)
  if (is.null(formula)) {
    if (Model_lw == "cumulative logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 1] <- exp(alpha_1 + eta_aux) / (1 + exp(alpha_1 + eta_aux))
        prob_games[g, 2] <- (exp(alpha_2 + eta_aux) / (1 + exp(alpha_2 + eta_aux))) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "cumulative probit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 1] <- stats::pnorm(alpha_1 + eta_aux)
        prob_games[g, 2] <- (stats::pnorm(alpha_2 + eta_aux)) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "adjacents categories logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 3] <- 1 / (1 + exp(alpha_1 + alpha_2 + 2 * eta_aux) + exp(alpha_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(alpha_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else if (Model_lw == "continuation ratio logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 3] <- 1 / (1 + exp(alpha_1 + alpha_2 + 2 * eta_aux) + exp(alpha_1 + eta_aux) + exp(alpha_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(alpha_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", Model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  } else {
    formula <- stats::update(formula, ~ . - 1)
    P1 <- stats::model.matrix(formula, Data)
    M <- t(P1)
    if (Model_lw == "cumulative logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + Beta %*% M[, g]
        prob_games[g, 1] <- exp(alpha_1 + eta_aux) / (1 + exp(alpha_1 + eta_aux))
        prob_games[g, 2] <- (exp(alpha_2 + eta_aux) / (1 + exp(alpha_2 + eta_aux))) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "cumulative probit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + Beta %*% M[, g]
        prob_games[g, 1] <- stats::pnorm(alpha_1 + eta_aux)
        prob_games[g, 2] <- (stats::pnorm(alpha_2 + eta_aux)) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "adjacents categories logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + Beta %*% M[, g]
        prob_games[g, 3] <- 1 / (1 + exp(alpha_1 + alpha_2 + 2 * eta_aux) + exp(alpha_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(alpha_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else if (Model_lw == "continuation ratio logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + Beta %*% M[, g]
        prob_games[g, 3] <- 1 / (1 + exp(alpha_1 + alpha_2 + 2 * eta_aux) + exp(alpha_1 + eta_aux) + exp(alpha_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(alpha_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", Model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  }

  outcome.games <- vector("integer", n_games)
  for (i in 1:nrow(prob_games)) {
    prob <- prob_games[i, ]
    sorteio <- sample(1:3, size = 1, prob = prob)
    outcome.games[i] <- sorteio
  }
  Outcome_tbl <- cbind(Outcome_tbl, R = outcome.games)
  return(Outcome_tbl)
}


#' generates simulated scores for soccer championships
#'
#' @description
#' uses discrete distributions to generate scores for matches in a simulated championship
#'
#' @param Model selects which method will be used to generate the data:
#' - `"Poisson"`
#' - `"Negative Binomial"`
#' - `"Zero Inflated Poisson"`
#' @param params  a list of parameters that have these parameters:
#' - `"n_teams"` number of teams present in the championship whose data will be generated,is a parameter for all models
#' - `"b0"` the intercept of the model, is a parameter for all models
#' - `"home_effect"` advantage associated with the home team, is a parameter for all models
#' - `"sd_att"` standard deviation of the random effect that indicates the quality of each team's attack, this effect has distribution N(0, sd_att), is a parameter for all models
#' - `"sd_def"` standard deviation of the random effect that indicates the quality of each team's defense, this effect has distribution N(0, sd_def), is a parameter for all models
#' - `"phi_home"` is a size param in rnbinom() used for the home team score, is a parameter only in the negative binomial model
#' - `"phi_away"` is a size param in rnbinom() used for the away team score, is a parameter only in the negative binomial model
#' - `"P0_home"` the probability of the home team score being 0, is a parameter only in the zero inflated poisson model
#' - `"P0_away"` the probability of the away team score being 0, is a parameter only in the zero inflated poisson model
#' @param formula_home add covariates referring to the home team if you want to use a covariate for creating the data, add the formula without the response variable, (~ variables)
#' @param formula_away add covariates referring to the away team if you want to use a covariate for creating the data, add the formula without the response variable, (~ variables)
#' @param Data data frame that contains the covariates inserted in the formulas
#' @param Beta vector that must have the size of the number of items added to the formula, is the coefficient of each covariate
#'
#' @return a data frame that contains the following columns:
#' - `"h"` indicate the indices of the home teams
#' - `"a"` indicate the indices of the away teams
#' - `"y1"` indicates the goals scored by the home team
#' - `"y2"` indicates the goals scored by the away team
#' @export
gen_MatchScores <- function(Model = c("Poisson", "Negative Binomial", "Zero Inflated Poisson"), params = list(), formula_home = NULL, formula_away = NULL, Data = NULL, Beta = c()) {
  params_defaut <- list(
    n_teams = 20,
    b0 = -0.1,
    home_effect = 0.35,
    sd_att = 0.1,
    sd_def = 0.1,
    phi_home = 10,
    phi_away = 10,
    P0_home = 0.5,
    P0_away = 0.5
  )

  params <- utils::modifyList(params_defaut, params)

  n_teams <- params$n_teams
  h <- rep(1:n_teams, each = n_teams)
  a <- rep(1:n_teams, times = n_teams)
  games <- data.frame(h, a)
  games <- games[games$h != games$a, ]
  n_games <- length(games$h)
  sd_att <- params$sd_att
  sd_def <- params$sd_def
  att <- stats::rnorm(n_teams, 0, sd_att)
  def <- stats::rnorm(n_teams, 0, sd_def)
  home <- games$h
  away <- games$a
  theta_1 <- 0
  theta_2 <- 0
  Model_lw <- stringr::str_to_lower(Model)

  if (is.null(formula_home) & is.null(formula_away)) {
    b0 <- params$b0
    home_effect <- params$home_effect
    theta_1 <- b0 + home_effect + att[home] + def[away]
    theta_2 <- b0 + att[away] + def[home]
    if (Model_lw == "poisson") {
      y1 <- stats::rpois(n_games, exp(theta_1))
      y2 <- stats::rpois(n_games, exp(theta_2))
      games$y1 <- y1
      games$y2 <- y2
    } else if (Model_lw == "negative binomial") {
      phi_home <- params$phi_home
      phi_away <- params$phi_away
      y1 <- stats::rnbinom(n_games, mu = exp(theta_1), size = phi_home)
      y2 <- stats::rnbinom(n_games, mu = exp(theta_2), size = phi_away)
      games$y1 <- y1
      games$y2 <- y2
    } else if (Model_lw == "zero inflated poisson") {
      P0_home <- params$P0_home
      P0_away <- params$P0_away
      y1 <- stats::rpois(n_games, exp(theta_1)) * (1 - stats::rbinom(n_games, 1, P0_home))
      y2 <- stats::rpois(n_games, exp(theta_2)) * (1 - stats::rbinom(n_games, 1, P0_away))
      games$y1 <- y1
      games$y2 <- y2
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", Model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  } else {
    P_home <- stats::update(formula_home, ~ . - 1)
    P_away <- stats::update(formula_away, ~ . - 1)
    P1_home <- stats::model.matrix(P_home, Data)
    P1_away <- stats::model.matrix(P_away, Data)
    M_home <- t(P1_home)
    M_away <- t(P1_away)
    b0 <- params$b0
    home_effect <- params$home_effect
    theta_1 <- b0 + home_effect + att[home] + def[away] + Beta %*% M_home
    theta_2 <- b0 + att[away] + def[home] + Beta %*% M_away
    if (Model_lw == "poisson") {
      y1 <- stats::rpois(n_games, exp(theta_1))
      y2 <- stats::rpois(n_games, exp(theta_2))
      games$y1 <- y1
      games$y2 <- y2
    } else if (Model_lw == "negative binomial") {
      phi_home <- params$phi_home
      phi_away <- params$phi_away
      y1 <- stats::rnbinom(n_games, mu = exp(theta_1), size = phi_home)
      y2 <- stats::rnbinom(n_games, mu = exp(theta_2), size = phi_away)
      games$y1 <- y1
      games$y2 <- y2
    } else if (Model_lw == "zero inflated poisson") {
      P0_home <- params$P0_home
      P0_away <- params$P0_away
      y1 <- stats::rpois(n_games, exp(theta_1)) * (1 - stats::rbinom(n_games, 1, P0_home))
      y2 <- stats::rpois(n_games, exp(theta_2)) * (1 - stats::rbinom(n_games, 1, P0_away))
      games$y1 <- y1
      games$y2 <- y2
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", Model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  }
  return(games)
}
