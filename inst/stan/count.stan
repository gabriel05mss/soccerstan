data {
  int<lower = 1 , upper = 3> Model;
  int<lower = 1> G;
  int<lower = 2> T;
  int<lower = 0> p;
  array[G] row_vector[p] X_h;
  array[G] row_vector[p] X_a;
  int<lower = 1 , upper = T> h[G];
  int<lower = 1 , upper = T> a[G];
  int<lower = 0> y1[G];
  int<lower = 0> y2[G];
  real b0_mu_hyp;
  real<lower = 0> b0_sigma_hyp;
  real home_mu_hyp;
  real<lower = 0> home_sigma_hyp;
  real sd_att_location_hyp;
  real<lower = 0> sd_att_scale_hyp;
  real sd_def_location_hyp;
  real<lower = 0> sd_def_scale_hyp;
  real beta_h_mu_hyp;
  real<lower = 0> beta_h_sigma_hyp;
  real beta_a_mu_hyp;
  real<lower = 0> beta_a_sigma_hyp;
  real<lower = 0> phi_home_mu_hyp;
  real<lower = 0> phi_home_sigma_hyp;
  real<lower = 0> phi_away_mu_hyp;
  real<lower = 0> phi_away_sigma_hyp;
  real<lower= 1> p_zero_h_alpha_hyp;
  real<lower= 1> p_zero_h_beta_hyp;
  real<lower= 1> p_zero_a_alpha_hyp;
  real<lower= 1> p_zero_a_beta_hyp;
}
parameters {
  real b0;
  real home;
  vector[T] att;
  vector[T] def;
  real<lower = 0> sd_att;
  real<lower = 0> sd_def;
  vector[p] beta_h;
  vector[p] beta_a;
  array[Model == 2 ? 1 : 0] real<lower = 0> phi_home;
  array[Model == 2 ? 1 : 0] real<lower = 0> phi_away;
  array[Model == 3 ? 1 : 0] real<lower=0, upper=1> p_zero_h;
  array[Model == 3 ? 1 : 0] real<lower=0, upper=1> p_zero_a;
}
model {
    for(t in 1:T) {
    att[t] ~ normal(0 , sd_att);
    def[t] ~ normal(0 , sd_def);
  }
  b0 ~ normal(b0_mu_hyp, b0_sigma_hyp);
  home ~ normal(home_mu_hyp , home_sigma_hyp);
  sd_att ~ cauchy(sd_att_location_hyp , sd_att_scale_hyp) T[0,];
  sd_def ~ cauchy(sd_def_location_hyp , sd_def_scale_hyp) T[0,];
  beta_h ~ normal(beta_h_mu_hyp , beta_h_sigma_hyp);
  beta_a ~ normal(beta_a_mu_hyp , beta_a_sigma_hyp);
  if(Model == 2){
    phi_home ~ normal(phi_home_mu_hyp , phi_home_sigma_hyp) T[0,];
    phi_away ~ normal(phi_away_mu_hyp , phi_away_sigma_hyp) T[0,];
  } else if(Model == 3){
    p_zero_h ~ beta(p_zero_h_alpha_hyp, p_zero_h_beta_hyp);
    p_zero_a ~ beta(p_zero_a_alpha_hyp, p_zero_a_beta_hyp);
  }

  if (p == 0) {
  if (Model == 1) {
    for (g in 1:G) {
      y1[g] ~ poisson_log(home + b0 + att[h[g]] + def[a[g]]);
      y2[g] ~ poisson_log(b0 + att[a[g]] + def[h[g]]);
    }
  } else if (Model == 2) {
    for (g in 1:G) {
      y1[g] ~ neg_binomial_2_log(b0 + home + att[h[g]] + def[a[g]], phi_home);
      y2[g] ~ neg_binomial_2_log(b0 + att[a[g]] + def[h[g]], phi_away);
    }
  } else if(Model == 3){
    for (g in 1:G) {
      if (y1[g] == 0) {
        target += log_sum_exp(
          bernoulli_lpmf(1 | p_zero_h),
          bernoulli_lpmf(0 | p_zero_h) + poisson_log_lpmf(y1[g] | b0 + home + att[h[g]] + def[a[g]])
        );
      } else {
        target += bernoulli_lpmf(0 | p_zero_h) + poisson_log_lpmf(y1[g] | b0 + home + att[h[g]] + def[a[g]]);
      }

      if (y2[g] == 0) {
        target += log_sum_exp(
          bernoulli_lpmf(1 | p_zero_a),
          bernoulli_lpmf(0 | p_zero_a) + poisson_log_lpmf(y2[g] | b0 + att[a[g]] + def[h[g]])
        );
      } else {
        target += bernoulli_lpmf(0 | p_zero_a) + poisson_log_lpmf(y2[g] | b0 + att[a[g]] + def[h[g]]);
      }
    }
  }
  } else {
  if (Model == 1) {
    for (g in 1:G) {
      y1[g] ~ poisson_log(home + b0 + X_h[g] * beta_h + att[h[g]] + def[a[g]]);
      y2[g] ~ poisson_log(b0 + X_a[g] * beta_a + att[a[g]] + def[h[g]]);
    }
  } else if (Model == 2) {
    for (g in 1:G) {
      y1[g] ~ neg_binomial_2_log(b0 + home + X_h[g] * beta_h + att[h[g]] + def[a[g]], phi_home);
      y2[g] ~ neg_binomial_2_log(b0 + X_a[g] * beta_a + att[a[g]] + def[h[g]], phi_away);
    }
  } else if(Model == 3){
    for (g in 1:G) {
      if (y1[g] == 0) {
        target += log_sum_exp(
          bernoulli_lpmf(1 | p_zero_h),
          bernoulli_lpmf(0 | p_zero_h) + poisson_log_lpmf(y1[g] | b0 + home + X_h[g] * beta_h + att[h[g]] + def[a[g]])
        );
      } else {
        target += bernoulli_lpmf(0 | p_zero_h) + poisson_log_lpmf(y1[g] | b0 + home + X_h[g] * beta_h + att[h[g]] + def[a[g]]);
      }

      if (y2[g] == 0) {
        target += log_sum_exp(
          bernoulli_lpmf(1 | p_zero_a),
          bernoulli_lpmf(0 | p_zero_a) + poisson_log_lpmf(y2[g] | b0 + X_a[g] * beta_a + att[a[g]] + def[h[g]])
        );
      } else {
        target += bernoulli_lpmf(0 | p_zero_a) + poisson_log_lpmf(y2[g] | b0 + X_a[g] * beta_a + att[a[g]] + def[h[g]]);
      }
    }
  }
}
}
