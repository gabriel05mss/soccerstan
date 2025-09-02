#' Generates simulated data from a soccer championship with categorical results
#'
#' @description
#' Uses functions to generate classifications regarding the results of matches in a simulated championship,
#' for the models we assume that \eqn{Y_g \space \sim \space categorical(\pi_1, \pi_2, \pi_3), \space g = 1, 2, ..., G}, where G is the number of matches, \eqn{\pi_k ,\space k = 1, 2, 3} are obtained by follow the following assumptions for each model below, \eqn{level} is the quality of the team where "h" indicates a home team and "a" indicates away, \eqn{c_i ,\space i = 1, 2} act as cutoff points, \eqn{x_g} is a row vector with the game variables g and \eqn{\beta} is a column vector of coefficient. The models considered are:
#'
#' Cumulative Logit :
#'
#'  \eqn{P(Y_g \leq j) = \frac{\exp(c_j + level_{hg} - level_{ag} + x_g\beta)}{ 1 + \exp(c_j + level_{hg} - level_{ag} + x_g\beta)}; \space j = 1,2}
#'
#' Cumulative Probit :
#'
#'  \eqn{P(Y_g \leq j) = \Phi(c_j + level_{hg} - level_{ag} + x_g\beta); \space j = 1,2}.
#'
#'  Where \eqn{\Phi(.)} is the cdf of a standard normal distribution,
#'
#' Adjacents Categories Logit :
#'
#'  \eqn{\ln(\frac{\pi_1}{\pi_2}) = c_1 + level_{hg} - level_{ag} + x_g\beta;}
#'
#'  \eqn{\ln(\frac{\pi_2}{\pi_3}) = c_2 + level_{hg} - level_{ag} + x_g\beta;}
#'
#' Continuation Ratio Logit :
#'
#'  \eqn{\ln(\frac{\pi_1}{\pi_2 + \pi_3}) = c_1 + level_{hg} - level_{ag} + x_g\beta;}
#'
#'  \eqn{\ln(\frac{\pi_2}{\pi_3}) = c_2 + level_{hg} - level_{ag} + x_g\beta;}
#'
#'
#' @param model Selects which method will be used to generate the data:
#' - `"Cumulative Logit"`
#' - `"Cumulative Probit"`
#' - `"Adjacents Categories Logit"`
#' - `"Continuation Ratio Logit"`
#' @param formula If you want to use a covariate when creating the data, add the formula without the response variable, (~ variables)
#' @param data The data frame that contains the covariates
#' @param n_teams Number of teams present in the championship whose data will be generated
#' @param level.sd Standard deviation of the random effect that indicates the quality of each team, this effect has distribution N(0, level.sd)
#' @param c_1 First "cut point", controls the probability of each category
#' @param c_2 Second "cut point", controls the probability of each category, must be greater than c_1
#' @param beta Vector that must have the size of the number of items added to the formula, is the coefficient of each covariate
#'
#' @return A data frame that contains the following columns:
#' - `"h"` Indicate the indices of the home teams;
#' - `"a"` Indicate the indices of the away teams;
#' - `"R"` Result generated in categories where 1 indicates a home team victory, 2 a draw, and 3 an away team victory.
#' @examples
#' \dontrun{
#'   # Cumulative Logit Model
#'   # without covariates
#'   data_1 <- rOrdinal_match(model = "Cumulative Logit",
#'   n_teams = 20,
#'   level.sd = 0.2,
#'   c_1 = -1.42,
#'   c_2 = -0.1)
#'
#'   #with covariates
#'   x <- data.frame(x = round(rnorm(380),3))
#'
#'   data_2 <- rOrdinal_match(model = "Cumulative logit",
#'    formula = ~ x,
#'    data = x,
#'    n_teams = 20,
#'    level.sd = 0.2,
#'    c_1 = -1.42,
#'    c_2 = -0.1,
#'    beta = c(0.5))
#'
#'    # Cumulative Probit Model
#'   # without covariates
#'   data_1 <- rOrdinal_match(model = "Cumulative Probit",
#'   n_teams = 20,
#'   level.sd = 0.2,
#'   c_1 = -1,
#'   c_2 = -0.1)
#'
#'   #with covariates
#'   x <- data.frame(x = round(rnorm(380),3))
#'
#'   data_2 <- rOrdinal_match(model = "Cumulative Probit",
#'    formula = ~ x,
#'    data = x,
#'    n_teams = 20,
#'    level.sd = 0.2,
#'    c_1 = -1.2,
#'    c_2 = -0.1,
#'    beta = c(0.7))
#'
#'   # Adjacents Categories Logit Model
#'   # without covariates
#'   data_1 <- rOrdinal_match(model = "Adjacents Categories Logit",
#'   n_teams = 20,
#'   level.sd = 0.2,
#'   c_1 = -1.3,
#'   c_2 = -0.1)
#'
#'   #with covariates
#'   x <- data.frame(x = round(rnorm(380),3))
#'
#'   data_2 <- rOrdinal_match(model = "Adjacents Categories Logit",
#'    formula = ~ x,
#'    data = x,
#'    n_teams = 20,
#'    level.sd = 0.2,
#'    c_1 = -1,
#'    c_2 = -0.1,
#'    beta = c(0.7))
#'
#'    # Continuation Ratio Logit Model
#'   # without covariates
#'   data_1 <- rOrdinal_match(model = "Continuation Ratio Logit",
#'   n_teams = 20,
#'   level.sd = 0.2,
#'   c_1 = -1.3,
#'   c_2 = -0.1)
#'
#'   #with covariates
#'   x <- data.frame(x = round(rnorm(380),3))
#'
#'   data_2 <- rOrdinal_match(model = "Continuation Ratio Logit",
#'    formula = ~ x,
#'    data = x,
#'    n_teams = 20,
#'    level.sd = 0.2,
#'    c_1 = -1.7,
#'    c_2 = -0.5,
#'    beta = c(0.7))}
#'
#' @export
#' @importFrom stats model.matrix pnorm quantile rbinom rnbinom rpois update
#' @importFrom utils modifyList
rOrdinal_match <- function(model = c("Cumulative Logit", "Cumulative Probit", "Adjacents Categories Logit", "Continuation Ratio Logit"), formula = NULL, data = NULL, n_teams, level.sd, c_1, c_2, beta = c()) {
  if(c_1 > c_2) {
    stop("c_1 must be less than c_2")
  }

  Model_lw <- stringr::str_to_lower(model)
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
        prob_games[g, 1] <- exp(c_1 + eta_aux) / (1 + exp(c_1 + eta_aux))
        prob_games[g, 2] <- (exp(c_2 + eta_aux) / (1 + exp(c_2 + eta_aux))) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "cumulative probit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 1] <- stats::pnorm(c_1 + eta_aux)
        prob_games[g, 2] <- (stats::pnorm(c_2 + eta_aux)) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "adjacents categories logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 3] <- 1 / (1 + exp(c_1 + c_2 + 2 * eta_aux) + exp(c_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(c_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else if (Model_lw == "continuation ratio logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]]
        prob_games[g, 3] <- 1 / (1 + exp(c_1 + c_2 + 2 * eta_aux) + exp(c_1 + eta_aux) + exp(c_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(c_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  } else {
    formula <- stats::update(formula, ~ . - 1)
    P1 <- stats::model.matrix(formula, data)
    M <- t(P1)
    if (Model_lw == "cumulative logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + beta %*% M[, g]
        prob_games[g, 1] <- exp(c_1 + eta_aux) / (1 + exp(c_1 + eta_aux))
        prob_games[g, 2] <- (exp(c_2 + eta_aux) / (1 + exp(c_2 + eta_aux))) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "cumulative probit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + beta %*% M[, g]
        prob_games[g, 1] <- stats::pnorm(c_1 + eta_aux)
        prob_games[g, 2] <- (stats::pnorm(c_2 + eta_aux)) - prob_games[g, 1]
        prob_games[g, 3] <- 1 - (prob_games[g, 1] + prob_games[g, 2])
      }
    } else if (Model_lw == "adjacents categories logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + beta %*% M[, g]
        prob_games[g, 3] <- 1 / (1 + exp(c_1 + c_2 + 2 * eta_aux) + exp(c_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(c_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else if (Model_lw == "continuation ratio logit") {
      for (g in 1:n_games) {
        eta_aux <- level[h[g]] - level[a[g]] + beta %*% M[, g]
        prob_games[g, 3] <- 1 / (1 + exp(c_1 + c_2 + 2 * eta_aux) + exp(c_1 + eta_aux) + exp(c_2 + eta_aux))
        prob_games[g, 2] <- prob_games[g, 3] * exp(c_2 + eta_aux)
        prob_games[g, 1] <- 1 - (prob_games[g, 2] + prob_games[g, 3])
      }
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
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


#' Generates simulated scores for soccer championships
#'
#' @description
#' Uses discrete distributions to generate scores for matches in a simulated championship. For the models we assume that \eqn{y_{hg}} indicates the goals of the home team and \eqn{y_{ag}} the goals of the away team, \eqn{g = 1, 2, ..., G} where G is the number of matches, \eqn{\beta_0} is the intercept of the models, \eqn{home} is the additional effect referring to the team playing at home, \eqn{att_{hg}, att_{ag}} is the quality of the attack of the home and away teams respectively, \eqn{def_{hg}, def_{ag}} is the quality of the defense of the home and away teams respectively, \eqn{x_g} is a row vector that contains the covariates and \eqn{\beta} is a column vector of coefficient, the models considered are:
#'
#'Poisson:
#'
#' \eqn{y_{hg} \space \sim  \space Poisson(\theta_{hg}) \space and}
#'
#' \eqn{y_{ag} \space \sim  \space Poisson(\theta_{ag}) \space with,}
#'
#' \eqn{\log(\theta_{hg}) = \beta_0 + home + att_{hg} + def_{ag} + x_g\beta;}
#'
#' \eqn{\log(\theta_{ag}) = \beta_0 + att_{ag} + def_{hg} + x_g\beta;}
#'
#'
#' Negative Binomial:
#'
#' \eqn{y_{hg}\space \sim \space Negative Binomial(\theta_{hg}, \phi_h) \space and}
#'
#' \eqn{y_{ag} \space \sim \space Negative Binomial(\theta_{ag}, \phi_a) \space with,}
#'
#' where \eqn{\theta_{hg}} and \eqn{\theta_{ag}} are the mean of the negative binomial.
#'
#' \eqn{\log(\theta_{hg}) = \beta_0 + home + att_{hg} + def_{ag} + x_g\beta;}
#'
#' \eqn{\log(\theta_{ag}) = \beta_0 + att_{ag} + def_{hg} + x_g\beta;}
#'
#'
#' Zero Inflatad Poisson:
#'
#' \eqn{y_{hg} \space \sim \space p(y_{hg}|\theta_{hg}, \mathcal{P}_{0hg}) \space where,}
#'
#' - \eqn{p(y_{hg} | \theta_{hg}, \mathcal{P}_{0hg}) = \mathcal{P}_{0hg} \cdot \Iota_{\{0\}}(y_{hg}) + (1 - \mathcal{P}_{0hg}) \cdot \frac{e^{-\theta_{hg}} \theta_{hg}^{y_{hg}}}{y_{hg}!};}
#'
#' - \eqn{\Iota_{\{0\}}(y_{hg}}) is the indicator function of the event \eqn{y_{hg} = 0}
#'
#' - \eqn{\log(\theta_{hg}) = \beta_0 + home + att_{hg} + def_{ag} + x_g\beta;}
#'
#' \eqn{y_{ag} \space \sim \space p(y_{ag}|\theta_{ag},\mathcal{P}_{0ag} ) \space where,}
#'
#' - \eqn{p(y_{ag}|\theta_{ag},\mathcal{P}_{0ag}) = \mathcal{P}_{0ag} \cdot \Iota_{\{0\}}(y_{ag}) + (1 - \mathcal{P}_{0ag})\cdot \frac{e^{-\theta_{ag}} \theta_{ag}^{y_{ag}}}{y_{ag}!};}
#'
#' - \eqn{\Iota_{\{0\}}(y_{ag}}) is the indicator function of the event \eqn{y_{ag} = 0}
#'
#' - \eqn{\log(\theta_{ag}) = \beta_0 + att_{ag} + def_{hg} + x_g\beta;}
#'
#'
#'
#' @param model Selects which method will be used to generate the data:
#' - `"Poisson"`
#' - `"Negative Binomial"`
#' - `"Zero Inflated Poisson"`
#' @param params  A list of parameters that have these parameters:
#'
#' **for all models:**
#'
#'  - `"n_teams"` Number of teams present in the championship whose data will be generated, is a parameter for all models;
#'  - `"b0"` The intercept of the model, is a parameter for all models;
#'  - `"home_effect"` Advantage associated with the home team, is a parameter for all models;
#'  - `"sd_att"` Standard deviation of the random effect that indicates the quality of each team's attack, this effect has distribution N(0, sd_att), is a parameter for all models;
#'  - `"sd_def"` Standard deviation of the random effect that indicates the quality of each team's defense, this effect has distribution N(0, sd_def), is a parameter for all models;
#'
#' **just for negative binomial model:**
#'  - `"phi_home"` Is a size param in rnbinom() used for the home team score, is a parameter only in the negative binomial model;
#'  - `"phi_away"` Is a size param in rnbinom() used for the away team score, is a parameter only in the negative binomial model;
#'
#' **just for Zero Inflated Poisson:**
#'  - `"P0_home"` The probability of the home team's score being in excess of 0, is a parameter only in the zero inflated poisson model;
#'  - `"P0_away"` The probability of the away team's score being in excess of 0, is a parameter only in the zero inflated poisson model.
#' @param formula_home Add covariates referring to the home team if you want to use a covariate for creating the data, add the formula without the response variable, (~ variables)
#' @param formula_away Add covariates referring to the away team if you want to use a covariate for creating the data, add the formula without the response variable, (~ variables)
#' @param data Data frame that contains the covariates inserted in the formulas
#' @param beta Vector that must have the size of the number of items added to the formula, is the coefficient of each covariate
#'
#' @return A data frame that contains the following columns:
#' - `"h"` Indicate the indices of the home teams;
#' - `"a"` Indicate the indices of the away teams;
#' - `"y1"` Indicates the goals scored by the home team;
#' - `"y2"` Indicates the goals scored by the away team.
#' @examples
#' \dontrun{
#'   # Poisson Model
#'   # without covariates
#'   params <- list(
#'   n_teams = 20,
#'   b0 = 0.5,
#'   home_effect = 0.35,
#'   sd_att = 0.1,
#'   sd_def = 0.1)
#'
#'   data_1 <- rCounting_match(model = "Poisson",
#'   params = params)
#'
#'   # with covariates
#'   cov <- data.frame(x = round(runif(380),2),
#'   y = round(runif(380),2))
#'
#'   data_2 <- rCounting_match(model = "poisson",
#'   params = params,
#'   formula_home = ~ x,
#'   formula_away = ~ y,
#'   data = cov,
#'   beta = c(0.5))
#'
#'   # Negative Binomial Model
#'   # without covariates
#'   params <- list(n_teams = 20,
#'   b0 = -0.1,
#'   home_effect = 0.35,
#'   sd_att = 0.15,
#'   sd_def = 0.15,
#'   phi_home = 10,
#'   phi_away = 10)
#'
#'   data_1 <- rCounting_match(model = "Negative Binomial",
#'   params = params)
#'
#'   # with covariates
#'
#'   cov <- data.frame(x = round(runif(380),2),
#'   y = round(runif(380),2))
#'
#'   data_2 <- rCounting_match(model = "Negative Binomial",
#'   params = params,
#'   formula_home = ~ x,
#'   formula_away = ~ y,
#'   data = cov,
#'   beta = c(0.5))
#'
#'   # Zero Inflated Poisson Model
#'   # without covariates
#'
#'   params <- list(n_teams = 20,
#'   b0 = 0.1,
#'   home_effect = 0.35,
#'   sd_att = 0.2,
#'   sd_def = 0.2,
#'   P0_home = 0.3,
#'   P0_away = 0.3)
#'
#'   data_1 <- rCounting_match(model = "Zero Inflated Poisson",
#'   params = params)
#'
#'   # with covariates
#'
#'   cov <- data.frame(x = round(runif(380),2),
#'   y = round(runif(380),2))
#'
#'   data_2 <- rCounting_match(model = "Zero Inflated Poisson",
#'   params = params,
#'   formula_home = ~ x,
#'   formula_away = ~ y,
#'   data = cov,
#'   beta = c(1))}
#' @export
rCounting_match <- function(model = c("Poisson", "Negative Binomial", "Zero Inflated Poisson"), params = list(), formula_home = NULL, formula_away = NULL, data = NULL, beta = c()) {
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
  Model_lw <- stringr::str_to_lower(model)

  if (is.null(formula_home) & is.null(formula_away)) {
    b0 <- params$b0
    home_effect <- params$home_effect
    theta_1 <- b0 + home_effect + att[home] + def[away]
    theta_2 <- b0 + att[away] + def[home]
    if (Model_lw == "poisson") {
      y1 <- stats::rpois(n_games, exp(theta_1))
      y2 <- stats::rpois(n_games, exp(theta_2))
      games$yh <- y1
      games$ya <- y2
    } else if (Model_lw == "negative binomial") {
      phi_home <- params$phi_home
      phi_away <- params$phi_away
      y1 <- stats::rnbinom(n_games, mu = exp(theta_1), size = phi_home)
      y2 <- stats::rnbinom(n_games, mu = exp(theta_2), size = phi_away)
      games$yh <- y1
      games$ya <- y2
    } else if (Model_lw == "zero inflated poisson") {
      P0_home <- params$P0_home
      P0_away <- params$P0_away
      y1 <- stats::rpois(n_games, exp(theta_1)) * (1 - stats::rbinom(n_games, 1, P0_home))
      y2 <- stats::rpois(n_games, exp(theta_2)) * (1 - stats::rbinom(n_games, 1, P0_away))
      games$yh <- y1
      games$ya <- y2
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  } else {
    P_home <- stats::update(formula_home, ~ . - 1)
    P_away <- stats::update(formula_away, ~ . - 1)
    P1_home <- stats::model.matrix(P_home, data)
    P1_away <- stats::model.matrix(P_away, data)
    M_home <- t(P1_home)
    M_away <- t(P1_away)
    b0 <- params$b0
    home_effect <- params$home_effect
    theta_1 <- b0 + home_effect + att[home] + def[away] + beta %*% M_home
    theta_2 <- b0 + att[away] + def[home] + beta %*% M_away
    if (Model_lw == "poisson") {
      y1 <- stats::rpois(n_games, exp(theta_1))
      y2 <- stats::rpois(n_games, exp(theta_2))
      games$yh <- y1
      games$ya <- y2
    } else if (Model_lw == "negative binomial") {
      phi_home <- params$phi_home
      phi_away <- params$phi_away
      y1 <- stats::rnbinom(n_games, mu = exp(theta_1), size = phi_home)
      y2 <- stats::rnbinom(n_games, mu = exp(theta_2), size = phi_away)
      games$yh <- y1
      games$ya <- y2
    } else if (Model_lw == "zero inflated poisson") {
      P0_home <- params$P0_home
      P0_away <- params$P0_away
      y1 <- stats::rpois(n_games, exp(theta_1)) * (1 - stats::rbinom(n_games, 1, P0_home))
      y2 <- stats::rpois(n_games, exp(theta_2)) * (1 - stats::rbinom(n_games, 1, P0_away))
      games$yh <- y1
      games$ya <- y2
    } else {
      stop(paste(
        "Error: model not found.\n",
        "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
      ))
    }
  }
  return(games)
}

