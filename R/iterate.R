#' Fits ordinal categorical models
#'
#' @param Model The model that will be adjusted, this can be:
#' - `"Cumulative Logit"`
#' - `"Cumulative Probit"`
#' - `"Adjacents Categories Logit"`
#' - `"Continuation Ratio Logit"`
#' @param formula a symbolic description of the model to be fitted, If you don't want to use a covariate, set 'response variable' ~ 1.
#' @param Data an data frame, containing the variables in the model.
#' @param home name of the column that indicates the home teams.
#' @param away name of the column that indicates the away teams.
#' @param hyperparameters A list that contains the hyperparameters that make up the model's priors, these hyperparameters are:
#' - `"location_hyp"` The location of a truncated Cauchy distribution composes the prior for the sigma_level.
#' - `"scale_hyp"` The scale of a truncated Cauchy distribution composes the prior for the sigma_level.
#' - `"mu_c1_hyp"` The mean of a normal distribution composes the prior for the first cutoff point.
#' - `"sigma_c1_hyp"` The standard deviation of a normal distribution composes the prior for the first cutoff point.
#' - `"mu_c2_hyp"` The mean of a normal distribution composes the prior for the second cutoff point.
#' - `"sigma_c2_hyp"` The standard deviation of a normal distribution composes the prior for the second cutoff point.
#' - `"mu_beta_hyp"` The mean of a normal distribution, which composes the prior for the beta coefficients of the covariates.
#' - `"sigma_beta_hyp"` The standard deviation of a normal distribution, which composes the prior for the beta coefficients of the covariates.
#' @param ... Other parameters of rstan::sampling()
#'
#' @return If the columns indicating the home and away teams are numeric indices, return a 'stanfit' object with the adjusted model.
#' If the columns do not have numeric indices,
#' return a list with the original data containing the columns 'index_home' and 'index_away' indicating the created indices for the teams,
#' a matrix with a dictionary of the created indices, and the 'stanfit' object with the adjusted model.
#' @export
fit_ordinal_soccer <- function(Model = c("Cumulative Logit", "Cumulative Probit", "Adjacents Categories Logit", "Continuation Ratio Logit"), formula, Data, home, away, hyperparameters = list(), ...) {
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
  P1 <- model.matrix(P, Data)
  #
  Model_lw <- stringr::str_to_lower(Model)
  models <- c("cumulative logit", "cumulative probit", "adjacents categories logit", "continuation ratio logit")
  index_model <- match(Model_lw, models)
  if (is.na(index_model)) {
    stop(paste(
      "Error: model not found.\n",
      "It looks like the model'", Model, "' doesnt exist. Please check the name and try again.\n"
    ))
  }
  #
  col_df <- names(Data)
  col_param <- list(home, away)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home and away were not found.",
      paste(col_nfound, collapse = ", ")
    ))
  }
  #
  z <- unique(c(Data[[home]], Data[[away]]))
  teams <- length(z)
  aux_home <- 0
  aux_away <- 0
  if (!is.numeric(z)) {
    teams_id <- factor(z)
    Data$index_home <- as.integer(factor(Data[[home]], levels = levels(teams_id)))
    Data$index_away <- as.integer(factor(Data[[away]], levels = levels(teams_id)))
    #
    D <- matrix(c(Data[[home]], Data[[away]], Data$index_home, Data$index_away), ncol = 2)
    colnames(D) <- c("Teams", "Index")
    index_dict <- unique(D)
    index_dict <- index_dict[order(index_dict[, 1]), ]
    aux_home <- Data$index_home
    aux_away <- Data$index_away
  } else {
    aux_home <- Data[[home]]
    aux_away <- Data[[away]]
  }
  #
  aux_M <- P1
  if (ncol(P1) == 0) {
    aux_M <- matrix(nrow = 0, ncol = 0)
  }
  data_stan <- list(
    Model = index_model,
    G = nrow(Data),
    T = teams,
    h = aux_home,
    a = aux_away,
    R = Data[[name_response]],
    p = ncol(P1),
    X = aux_M
  )
  data_stan <- append(data_stan, hyperparameters)
  fit <- rstan::sampling(stanmodels$categorical, data = data_stan, ...)
  if (!is.numeric(z)) {
    return(list(fit = fit, index_dict = index_dict, data = Data))
  } else {
    return(fit)
  }
}



#' Title
#'
#' @param Model The model that will be adjusted, this can be:
#' - `"Poisson"`
#' - `"Negative Binomial"`
#' - `"Zero Inflated Poisson"`
#' @param formula_home a symbolic description of the model to be fitted for the home team's goals, If you don't want to use a covariate, set 'response variable' ~ 1.
#' @param formula_away a symbolic description of the model to be fitted for the away team's goals, If you don't want to use a covariate, set 'response variable' ~ 1.
#' @param Data an data frame, containing the variables in the model.
#' @param home name of the column that indicates the home teams.
#' @param away name of the column that indicates the away teams.
#' @param hyperparameters A list that contains the hyperparameters that make up the model's priors, these hyperparameters are:
#' - `"b0_mu_hyp"` The mean of a normal distribution, which composes the prior for the intercept.
#' - `"b0_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the intercept.
#' - `"home_mu_hyp"` The mean of a normal distribution, which composes the prior for the home team's advantage.
#' - `"home_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the home team's advantage.
#' - `"sd_att_location_hyp"` The location of a truncated Cauchy distribution composes the prior for the sd_att.
#' - `"sd_att_scale_hyp"`  The scale of a truncated Cauchy distribution composes the prior for the sd_att.
#' - `"sd_def_location_hyp"` The location of a truncated Cauchy distribution composes the prior for the sd_def.
#' - `"sd_def_scale_hyp"` The scale of a truncated Cauchy distribution composes the prior for the sd_def.
#' - `"beta_h_mu_hyp"` The mean of a normal distribution, which composes the prior for the beta coefficients of the covariates of home teams.
#' - `"beta_h_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the beta coefficients of the covariates of home teams.
#' - `"beta_a_mu_hyp"` The mean of a normal distribution, which composes the prior for the beta coefficients of the covariates of away teams.
#' - `"beta_a_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the beta coefficients of the covariates of away teams.
#' - `"phi_home_mu_hyp"` The mean of a normal distribution, which composes the prior for the phi parameter of the negative binomial for home teams.
#' - `"phi_home_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the phi parameter of the negative binomial for home teams.
#' - `"phi_away_mu_hyp"` The mean of a normal distribution, which composes the prior for the phi parameter of the negative binomial for away teams.
#' - `"phi_away_sigma_hyp"` The standard deviation of a normal distribution, which composes the prior for the phi parameter of the negative binomial for away teams.
#' - `"p_zero_h_alpha_hyp"` alpha parameter of a beta distribution, which forms the prior for the probability of the home team scoring 0 goals
#' - `"p_zero_h_beta_hyp"` beta parameter of a beta distribution, which forms the prior for the probability of the home team scoring 0 goals
#' - `"p_zero_a_alpha_hyp"` alpha parameter of a beta distribution, which forms the prior for the probability of the away team scoring 0 goals
#' - `"p_zero_a_beta_hyp"` beta parameter of a beta distribution, which forms the prior for the probability of the away team scoring 0 goals
#' @param ... Other parameters of rstan::sampling()
#'
#' @return If the columns indicating the home and away teams are numeric indices, return a 'stanfit' object with the adjusted model.
#' If the columns do not have numeric indices,
#' return a list with the original data containing the columns 'index_home' and 'index_away' indicating the created indices for the teams,
#' a matrix with a dictionary of the created indices, and the 'stanfit' object with the adjusted model.
#' @export
fit_counting_soccer <- function(Model = c("Poisson", "Negative Binomial", "Zero Inflated Poisson"), formula_home, formula_away, Data, home, away, hyperparameters = list(), ...) {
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
  P1_home <- model.matrix(P_home, Data)
  P1_away <- model.matrix(P_away, Data)

  Model_lw <- stringr::str_to_lower(Model)
  models <- c("poisson", "negative binomial", "zero inflated poisson")
  index_model <- match(Model_lw, models)
  if (is.na(index_model)) {
    stop(paste(
      "Error: model not found.\n",
      "It looks like the model'", Model, "' doesnt exist. Please check the name and try again.\n"
    ))
  }

  col_df <- names(Data)
  col_param <- list(home, away)
  col_nfound <- setdiff(col_param, col_df)
  if (length(col_nfound) > 0) {
    stop(paste(
      "columns specified as home and away were not found.",
      paste(col_nfound, collapse = ", ")
    ))
  }

  z <- unique(c(Data[[home]], Data[[away]]))
  teams <- length(z)
  aux_home <- 0
  aux_away <- 0
  if (!is.numeric(z)) {
    teams_id <- factor(z)
    Data$index_home <- as.integer(factor(Data[[home]], levels = levels(teams_id)))
    Data$index_away <- as.integer(factor(Data[[away]], levels = levels(teams_id)))
    #
    D <- matrix(c(Data[[home]], Data[[away]], Data$index_home, Data$index_away), ncol = 2)
    colnames(D) <- c("Teams", "Index")
    index_dict <- unique(D)
    index_dict <- index_dict[order(index_dict[, 1]), ]
    aux_home <- Data$index_home
    aux_away <- Data$index_away
  } else {
    aux_home <- Data[[home]]
    aux_away <- Data[[away]]
  }
  #
  data_stan <- list(
    Model = index_model,
    G = nrow(Data),
    T = teams,
    p = ncol(P1_home),
    X_h = P1_home,
    X_a = P1_away,
    h = aux_home,
    a = aux_away,
    y1 = Data[[name_response_home]],
    y2 = Data[[name_response_away]]
  )

  data_stan <- append(data_stan, hyperparameters)
  fit <- rstan::sampling(stanmodels$count, data = data_stan, ...)

  if (!is.numeric(z)) {
    return(list(fit = fit, index_dict = index_dict, data = Data))
  } else {
    return(fit)
  }
}
