data {
  int<lower =1 , upper = 4> Model;
  int<lower = 1> G;
  int<lower = 2> T;
  int<lower = 1 , upper = T> h[G];
  int<lower = 1 , upper = T> a[G];
  int<lower = 1 , upper = 3> R[G];
  int<lower = 0> p;
  matrix[p == 0 ? 0 : G,p] X;
  real location_hyp;
  real<lower = 0> scale_hyp;
  real mu_c1_hyp;
  real<lower = 0> sigma_c1_hyp;
  real mu_c2_hyp;
  real<lower = 0> sigma_c2_hyp;
  real mu_beta_hyp;
  real<lower = 0> sigma_beta_hyp;
}
parameters {
  real<lower = 0> sigma_level;
  vector[T] level;
  ordered[2] c;
  vector[p == 0 ? 0 : p] beta;
}
model{
  for(t in 1:T) {
    level[t] ~ normal (0 , sigma_level);
  }

  sigma_level ~ cauchy(location_hyp, scale_hyp) T[0,];
  c[1] ~ normal(mu_c1_hyp , sigma_c1_hyp);
  c[2] ~ normal(mu_c2_hyp , sigma_c2_hyp);
  beta ~ normal(mu_beta_hyp , sigma_beta_hyp);
  if(p == 0) {
    if(Model == 1) {
      for(g in 1:G) {
        R[g] ~ ordered_logistic(-level[h[g]] + level[a[g]], c);
      }
    }else if(Model == 2) {
      vector[3] theta;
      for(g in 1:G) {
        real eta;
        eta = level[h[g]] - level[a[g]];
        theta[1] = Phi(eta + c[1]);
        theta[2] = Phi(eta + c[2]) - Phi(eta + c[1]);
        theta[3] = 1 - Phi(eta + c[2]);
        R[g] ~ categorical(theta);
      }
    }else if(Model == 3) {
      for(g in 1:G) {
        vector[3] prob;
        real eta;
        eta = level[h[g]] - level[a[g]];
        prob[3] = 1/(1 + exp(c[1] + c[2] + 2 * eta) + exp(c[2] + eta));
        prob[2] = prob[3] * exp(c[2] + eta);
        prob[1] = 1 - (prob[3] + prob[2]);
        R[g] ~ categorical(prob);
      }
    }else if(Model == 4) {
      for(g in 1:G) {
        vector[3] prob;
        real eta;
        eta = level[h[g]] - level[a[g]];
        prob[3] = 1 / (1 + exp(c[1] + c[2] + 2 * eta) + exp(c[1] + eta) + exp(c[2] + eta));
        prob[2] = prob[3] * exp(c[2] + eta);
        prob[1] = 1 - (prob[3] + prob[2]) ;
        R[g] ~ categorical(prob);
      }
    }
  }else {
    if(Model == 1) {
      for(g in 1:G) {
        vector[p] Xt = to_vector(X[g,]);
        R[g] ~ ordered_logistic(-dot_product(beta , Xt) - level[h[g]] + level[a[g]], c);
      }
    }else if(Model == 2) {
      vector[3] theta;
      for(g in 1:G) {
        real eta;
        eta = X[g] * beta + level[h[g]] - level[a[g]];
        theta[1] = Phi(eta + c[1]);
        theta[2] = Phi(eta + c[2]) - Phi(eta + c[1]);
        theta[3] = 1 - Phi(eta + c[2]);
        R[g] ~ categorical(theta);
      }
    }else if(Model == 3) {
      for(g in 1:G) {
        vector[p] Xt = to_vector(X[g,]);
        vector[3] prob;
        real eta;
        eta = level[h[g]] - level[a[g]] + dot_product(beta , Xt);
        prob[3] = 1/(1 + exp(c[1] + c[2] + 2 * eta) + exp(c[2] + eta));
        prob[2] = prob[3] * exp(c[2] + eta);
        prob[1] = 1 - (prob[3] + prob[2]);
        R[g] ~ categorical(prob);
      }
    }else if(Model == 4) {
      for(g in 1:G) {
        vector[p] Xt = to_vector(X[g,]);
        vector[3] prob;
        real eta;
        eta = level[h[g]] - level[a[g]] + dot_product(beta , Xt);
        prob[3] = 1 /(1 + exp( c[1] + c[2] + 2 * eta) + exp(c[1] + eta) + exp(c[2] + eta));
        prob[2] = prob[3] * exp(c[2] + eta);
        prob[1] = 1 - (prob[2] + prob[3]);
        R[g] ~ categorical(prob);
      }

    }

  }
}

