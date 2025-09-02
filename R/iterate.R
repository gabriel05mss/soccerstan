#' Fits ordinal categorical models
#'@description
#' Fits categorical models to match outcomes that follow the following assumptions.
#' for the models we assume that \eqn{Y_g \space \sim \space categorical(\pi_1, \pi_2, \pi_3), \space g = 1, 2, ..., G}, where G is the number of matches, \eqn{\pi_k ,\space k = 1, 2, 3} are obtained by following the following assumptions for each model below, \eqn{level} is the quality of the team where "h" indicates a home team and "a" indicates away, \eqn{c_i ,\space i = 1, 2} act as cutoff points, \eqn{x_g} is a row vector with the game variables g and \eqn{\beta} is a column vector of coefficient. The models considered are:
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
#' @param model The model that will be adjusted, this can be:
#' - `"Cumulative Logit"`
#' - `"Cumulative Probit"`
#' - `"Adjacents Categories Logit"`
#' - `"Continuation Ratio Logit"`
#' @param formula A symbolic description of the model to be fitted, If you don't want to use a covariate, set 'response variable' ~ 1
#' @param data A data frame, containing the variables in the model
#' @param home Name of the column that indicates the home teams
#' @param away Name of the column that indicates the away teams
#' @param hyperparameters A list that contains the hyperparameters that make up the model's priors, these hyperparameters are:
#' - `"location_hyp"` The location of a truncated Cauchy distribution composes the prior for the sigma_level;
#' - `"scale_hyp"` The scale of a truncated Cauchy distribution composes the prior for the sigma_level;
#' - `"mu_c1_hyp"` The mean of a normal distribution composes the prior for the first cutoff point;
#' - `"sigma_c1_hyp"` The standard deviation of a normal distribution composes the prior for the first cutoff point;
#' - `"mu_c2_hyp"` The mean of a normal distribution composes the prior for the second cutoff point;
#' - `"sigma_c2_hyp"` The standard deviation of a normal distribution composes the prior for the second cutoff point;
#' - `"mu_beta_hyp"` The mean of a normal distribution, which composes the prior for the beta coefficients of the covariates;
#' - `"sigma_beta_hyp"` The standard deviation of a normal distribution, which composes the prior for the beta coefficients of the covariates.
#' @param ... Other parameters of rstan::sampling()
#'
#' @return If the columns indicating the home and away teams are numeric indices, return a 'stanfit' object with the adjusted model.
#' If the columns do not have numeric indices,
#' return a list with the original data containing the columns 'index_home' and 'index_away' indicating the created indices for the teams,
#' a matrix with a dictionary of the created indices, and the 'stanfit' object with the adjusted model.
#' @examples
#' \dontrun{
#'
#'   data("BrazilianSoccer2021")
#'
#'   format_data <- count_to_ordinal_match(data = BrazilianSoccer2021,
#'   home_gols = "home_team_goals",
#'   away_gols = "away_team_goals" )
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
#'   #without covariates
#'
#'   model_fit <- fit_ordinal(model = "Cumulative Logit",
#'   formula = R ~ 1, data = format_data, home = "home_team", away = "away_team",
#'   hyperparameters = hyperparameters,chains = 1, iter = 2000, warmup = 1000, thin = 1)
#'   data <- model_fit$data
#'   fit <- model_fit$fit
#'   index_dictoionary <- model_fit$index_dict
#'
#'   #with covariates
#'   x <- data.frame(x = round(rnorm(380),3))
#'
#'   data_1 <- rOrdinal_match(model = "Cumulative logit",
#'    formula = ~ x,
#'    data = x,
#'    n_teams = 20,
#'    level.sd = 0.2,
#'    c_1 = -1.42,
#'    c_2 = -0.1,
#'    beta = c(0.5))
#'
#'   data_1 <- cbind(data_1, x)
#'
#'   model_fit <- fit_ordinal(model = "Cumulative Logit",
#'   formula = R ~ x,
#'   data = data_1,
#'   home = "h",
#'   away = "a",
#'   hyperparameters = hyperparameters)}
#'
#' @export
fit_ordinal <- function(model = c("Cumulative Logit", "Cumulative Probit", "Adjacents Categories Logit", "Continuation Ratio Logit"), formula, data, home, away, hyperparameters = list(), ...) {
  default_hyperparameters <- list(
    location_hyp = 0,
    scale_hyp = 2.5,
    mu_c1_hyp = 0,
    sigma_c1_hyp = 5,
    mu_c2_hyp = 1,
    sigma_c2_hyp = 5,
    mu_beta_hyp = 0,
    sigma_beta_hyp = 10
  )
  hyperparameters <- modifyList(default_hyperparameters, hyperparameters)
  #
  name_response <- as.character(formula)[2]
  P <- update(formula, . ~ . - 1)
  P1 <- model.matrix(P, data)
  #
  Model_lw <- stringr::str_to_lower(model)
  models <- c("cumulative logit", "cumulative probit", "adjacents categories logit", "continuation ratio logit")
  index_model <- match(Model_lw, models)
  if (is.na(index_model)) {
    stop(paste(
      "Error: model not found.\n",
      "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
    ))
  }
  #
  col_df <- names(data)
  col_param <- list(home, away)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home and away were not found.",
      paste(col_nfound, collapse = ", ")
    ))
  }
  #
  z <- unique(c(data[[home]], data[[away]]))
  teams <- length(z)
  aux_home <- 0
  aux_away <- 0
  if (!is.numeric(z)) {
    teams_id <- factor(z)
    data$index_home <- as.integer(factor(data[[home]], levels = levels(teams_id)))
    data$index_away <- as.integer(factor(data[[away]], levels = levels(teams_id)))
    #
    D <- matrix(c(data[[home]], data[[away]], data$index_home, data$index_away), ncol = 2)
    colnames(D) <- c("Teams", "Index")
    index_dict <- unique(D)
    index_dict <- index_dict[order(index_dict[, 1]), ]
    aux_home <- data$index_home
    aux_away <- data$index_away
  } else {
    aux_home <- data[[home]]
    aux_away <- data[[away]]
  }
  #
  aux_M <- P1
  if (ncol(P1) == 0) {
    aux_M <- matrix(nrow = 0, ncol = 0)
  }
  data_stan <- list(
    Model = index_model,
    G = nrow(data),
    T = teams,
    h = aux_home,
    a = aux_away,
    R = data[[name_response]],
    p = ncol(aux_M),
    X = aux_M
  )
  data_stan <- append(data_stan, hyperparameters)
  fit <- rstan::sampling(stanmodels$categorical2, data = data_stan, ...)
  if (!is.numeric(z)) {
    return(list(fit = fit, index_dict = index_dict, data = data))
  } else {
    return(fit)
  }
}



#' Fits ordinal counting models
#'
#'@description
#'fits counting models to match scores that follow the following assumptions.
#'For the models we assume that \eqn{y_{hg}} indicates the goals of the home team in the game g and \eqn{y_{ag}} the goals of the away team in the game g, \eqn{g = [1, 2, ..., G]} where G is the number of matches, \eqn{\beta_0} is the intercept of the models, \eqn{home} is the additional effect referring to the team playing at home, \eqn{att} is the quality of the attack, \eqn{def} is the quality of the defense, \eqn{x_g} is a row vector that contains the covariates and \eqn{\beta} is a column vector of coefficient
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
#' \eqn{\log(\theta_{hg}) = \beta_0 + home + att_{hg} + def_{ag} + x_g\beta;}
#'
#' \eqn{\log(\theta_{ag}) = \beta_0 + att_{ag} + def_{hg} + x_g\beta;}
#'
#'
#' Zero Inflatad Poisson:
#'
#'  - \eqn{y_{hg} \space \sim \space p(y_{hg}|\theta_{hg}, \mathcal{p}_{0hg}) \space where,}
#'
#' \eqn{p(y_{hg} | \theta_{hg}, \mathcal{p}_{0hg}) = \mathcal{p}_{0hg} \cdot \Iota_{\{0\}}(y_{hg}) + (1 - \mathcal{p}_{0hg}) \cdot \frac{e^{-\theta_{hg}} \theta_{hg}^{y_{hg}}}{y_{hg}!};}
#'
#' \eqn{\log(\theta_{hg}) = \beta_0 + home + att_{hg} + def_{ag} + x_g\beta;}
#'
#'  - \eqn{y_{ag} \space \sim \space p(y_{ag}|\theta_{ag},\mathcal{p}_{0ag} ) \space where,}
#'
#' \eqn{p(y_{ag}|\theta_{ag},\mathcal{p}_{0ag}) = \mathcal{p}_{0ag} \cdot \Iota_{\{0\}}(y_{ag}) + (1 - \mathcal{p}_{0ag})\cdot \frac{e^{-\theta_{ag}} \theta_{ag}^{y_{ag}}}{y_{ag}!};}
#'
#' \eqn{\log(\theta_{ag}) = \beta_0 + att_{ag} + def_{hg} + x_g\beta;}
#'
#' @param model The model that will be adjusted, this can be:
#' - `"Poisson"`
#' - `"Negative Binomial"`
#' - `"Zero Inflated Poisson"`
#' @param formula_home A symbolic description of the model to be fitted for the home team's goals, If you don't want to use a covariate, set 'response variable' ~ 1
#' @param formula_away A symbolic description of the model to be fitted for the away team's goals, If you don't want to use a covariate, set 'response variable' ~ 1
#' @param data An data frame, containing the variables in the model
#' @param home Name of the column that indicates the home teams
#' @param away Name of the column that indicates the away teams
#' @param hyperparameters A list that contains the hyperparameters that make up the model's priors, these hyperparameters are:
#'
#' **for all models:**
#'
#' - `"b0_mu_hyp"` The mean of a normal distribution, which composes the prior for the intercept;
#' - `"b0_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the intercept;
#' - `"home_mu_hyp"` The mean of a normal distribution, which composes the prior for the home team's advantage;
#' - `"home_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the home team's advantage;
#' - `"sd_att_location_hyp"` The location of a truncated Cauchy distribution composes the prior for the sd_att;
#' - `"sd_att_scale_hyp"`  The scale of a truncated Cauchy distribution composes the prior for the sd_att;
#' - `"sd_def_location_hyp"` The location of a truncated Cauchy distribution composes the prior for the sd_def;
#' - `"sd_def_scale_hyp"` The scale of a truncated Cauchy distribution composes the prior for the sd_def;
#' - `"beta_h_mu_hyp"` The mean of a normal distribution, which composes the prior for the beta coefficients of the covariates of home teams;
#' - `"beta_h_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the beta coefficients of the covariates of home teams;
#' - `"beta_a_mu_hyp"` The mean of a normal distribution, which composes the prior for the beta coefficients of the covariates of away teams;
#' - `"beta_a_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the beta coefficients of the covariates of away teams;
#'
#' **just for negative binomial model:**
#'
#' - `"phi_home_mu_hyp"` The mean of a normal distribution, which composes the prior for the phi parameter of the negative binomial for home teams;
#' - `"phi_home_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the phi parameter of the negative binomial for home teams;
#' - `"phi_away_mu_hyp"` The mean of a normal distribution, which composes the prior for the phi parameter of the negative binomial for away teams;
#' - `"phi_away_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the phi parameter of the negative binomial for away teams;
#'
#' **just for Zero Inflated Poisson:**
#'
#' - `"p_zero_h_alpha_hyp"` Alpha parameter of a beta distribution, which forms the prior for the probability of the home team's score being in excess of 0;
#' - `"p_zero_h_beta_hyp"` Beta parameter of a beta distribution, which forms the prior for the probability of the home team's score being in excess of 0;
#' - `"p_zero_a_alpha_hyp"` Alpha parameter of a beta distribution, which forms the prior for the probability of the away team's score being in excess of 0;
#' - `"p_zero_a_beta_hyp"` Beta parameter of a beta distribution, which forms the prior for the probability of the away team's score being in excess of 0.
#' @param ... Other parameters of rstan::sampling()
#'
#' @return If the columns indicating the home and away teams are numeric indices, return a 'stanfit' object with the adjusted model.
#' If the columns do not have numeric indices,
#' return a list with the original data containing the columns 'index_home' and 'index_away' indicating the created indices for the teams,
#' a matrix with a dictionary of the created indices, and the 'stanfit' object with the adjusted model.
#'
#' @examples
#' \dontrun{
#'   data("BrazilianSoccer2021")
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
#'   phi_home_mu_hyp = 0,
#'   phi_home_sigma_hyp = 5,
#'   phi_away_mu_hyp = 0,
#'   phi_away_sigma_hyp = 5,
#'   p_zero_h_alpha_hyp = 2,
#'   p_zero_h_beta_hyp = 2,
#'   p_zero_a_alpha_hyp = 2,
#'   p_zero_a_beta_hyp = 2)
#'
#'   # without covariates
#'
#'   fit <- fit_counting(model = "Zero inflated Poisson",
#'   formula_home = home_team_goals ~ 1,
#'   formula_away = away_team_goals ~ 1,
#'   data = BrazilianSoccer2021,
#'   home = "home_team",
#'   away = "away_team",
#'   hyperparameters = hyperparameters,
#'   chains = 1,
#'   iter = 2000,
#'   warmup = 1000,
#'   thin = 1)
#'
#'   # with covariates
#'
#'   params <- list(
#'   n_teams = 20,
#'   b0 = 0.5,
#'   home_effect = 0.35,
#'   sd_att = 0.1,
#'   sd_def = 0.1)
#'
#'   cov <- data.frame(x = round(runif(380),2),
#'   y = round(runif(380),2))
#'
#'   data_1 <- rCounting_match(model = "Negative Binomial",
#'   params = params,
#'   formula_home = ~ x,
#'   formula_away = ~ y,
#'   data = cov,
#'   beta = c(0.5))
#'
#'   data_1 <- cbind(data_1,cov)
#'
#'   fit <- fit_counting(model = "Negative binomial",
#'   formula_home = yh ~ x,
#'   formula_away = ya ~ y,
#'   data = data_1,
#'   home = "h",
#'   away = "a",
#'   hyperparameters = hyperparameters)}
#'
#' @export
fit_counting <- function(model = c("Poisson", "Negative Binomial", "Zero Inflated Poisson"), formula_home, formula_away, data, home, away, hyperparameters = list(), ...) {
  default_hyperparameters <- list(
    b0_mu_hyp = 0,
    b0_sigma_hyp = 10,
    home_mu_hyp = 0,
    home_sigma_hyp = 10,
    sd_att_location_hyp = 0,
    sd_att_scale_hyp = 5,
    sd_def_location_hyp = 0,
    sd_def_scale_hyp = 5,
    beta_h_mu_hyp = 0,
    beta_h_sigma_hyp = 10,
    beta_a_mu_hyp = 0,
    beta_a_sigma_hyp = 10,
    phi_home_mu_hyp = 0,
    phi_home_sigma_hyp = 5,
    phi_away_mu_hyp = 0,
    phi_away_sigma_hyp = 5,
    p_zero_h_alpha_hyp = 2,
    p_zero_h_beta_hyp = 2,
    p_zero_a_alpha_hyp = 2,
    p_zero_a_beta_hyp = 2
  )

  hyperparameters <- modifyList(default_hyperparameters, hyperparameters)

  name_response_home <- as.character(formula_home)[2]
  name_response_away <- as.character(formula_away)[2]
  P_home <- update(formula_home, . ~ . - 1)
  P_away <- update(formula_away, . ~ . - 1)
  P1_home <- model.matrix(P_home, data)
  P1_away <- model.matrix(P_away, data)

  Model_lw <- stringr::str_to_lower(model)
  models <- c("poisson", "negative binomial", "zero inflated poisson")
  index_model <- match(Model_lw, models)
  if (is.na(index_model)) {
    stop(paste(
      "Error: model not found.\n",
      "It looks like the model'", model, "' doesnt exist. Please check the name and try again.\n"
    ))
  }

  col_df <- names(data)
  col_param <- list(home, away)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home and away were not found.",
      paste(col_nfound, collapse = ", ")
    ))
  }

  z <- unique(c(data[[home]], data[[away]]))
  teams <- length(z)
  aux_home <- 0
  aux_away <- 0
  if (!is.numeric(z)) {
    teams_id <- factor(z)
    data$index_home <- as.integer(factor(data[[home]], levels = levels(teams_id)))
    data$index_away <- as.integer(factor(data[[away]], levels = levels(teams_id)))
    #
    D <- matrix(c(data[[home]], data[[away]], data$index_home, data$index_away), ncol = 2)
    colnames(D) <- c("Teams", "Index")
    index_dict <- unique(D)
    index_dict <- index_dict[order(index_dict[, 1]), ]
    aux_home <- data$index_home
    aux_away <- data$index_away
  } else {
    aux_home <- data[[home]]
    aux_away <- data[[away]]
  }
  #
  data_stan <- list(
    Model = index_model,
    G = nrow(data),
    T = teams,
    p = ncol(P1_home),
    X_h = P1_home,
    X_a = P1_away,
    h = aux_home,
    a = aux_away,
    y1 = data[[name_response_home]],
    y2 = data[[name_response_away]]
  )

  data_stan <- append(data_stan, hyperparameters)
  fit <- rstan::sampling(stanmodels$count, data = data_stan, ...)

  if (!is.numeric(z)) {
    return(list(fit = fit, index_dict = index_dict, data = data))
  } else {
    return(fit)
  }
}
