// Exact likelihood for the package's constant/weekly models, with no
// extra age calibration. The common age-specific POLYMOD offset is
// summed over cells sharing week and day-since-vaccination predictors.
functions {
  vector ve_walk(real initial, real scale, vector innovations) {
    return append_row(initial, initial + scale * cumulative_sum(innovations));
  }
}
data {
  int<lower=0,upper=1> use_calendar;
  int<lower=1> C;
  int<lower=2> T_vax;
  vector<lower=0>[C] Y_calendar;
  vector<lower=0>[T_vax] Y_vax;
  matrix<lower=0>[C,T_vax] exposure;
  real gamma_initial_mean;
  real<lower=0> gamma_initial_sd;
  real<lower=0> sigma_gamma_prior_scale;
  real<lower=0> sigma_beta_prior_scale;
}
parameters {
  real log_beta;
  real gamma1_raw;
  vector[T_vax-1] gamma_innov_raw;
  real<lower=0> sigma_gamma;
  vector[(C-1)*use_calendar] beta_innov_raw;
  vector<lower=0>[use_calendar] sigma_beta;
}
model {
  vector[T_vax] gamma = ve_walk(gamma_initial_mean + gamma_initial_sd*gamma1_raw,
                                 sigma_gamma,gamma_innov_raw);
  vector[T_vax] effect = gamma;
  vector[C] beta = rep_vector(log_beta,C);
  effect[1] = 0; // Bin 1 is unvaccinated, with gamma[1] anchoring the walk.
  if(use_calendar==1) {
    vector[C] walk = ve_walk(0,1,beta_innov_raw);
    beta += sigma_beta[1]*(walk-mean(walk));
  }
  log_beta ~ normal(0,2);
  gamma1_raw ~ std_normal();
  gamma_innov_raw ~ std_normal();
  sigma_gamma ~ normal(0,sigma_gamma_prior_scale);
  beta_innov_raw ~ std_normal();
  sigma_beta ~ normal(0,sigma_beta_prior_scale);
  target += dot_product(Y_calendar,beta) + dot_product(Y_vax,effect)
            - dot_product(exp(beta),exposure*exp(effect));
}
generated quantities {
  vector[T_vax] VE = 1-exp(ve_walk(gamma_initial_mean + gamma_initial_sd*gamma1_raw,
                                    sigma_gamma,gamma_innov_raw));
}
