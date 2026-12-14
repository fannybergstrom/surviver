// MF-06: MF-03 weekly/VE random walks plus common age calibration.
// Exact cellwise Poisson likelihood factored by (calendar week, vax day).
// Y_group and Y_age supply the two event terms. Exposure[g,a] sums
// person-days * Ibar over cells with that group and age (Ibar=1 for no FoI).
// Omitted likelihood terms are constants in all model parameters.
functions {
  vector random_walk(real initial, real scale, vector innovations) {
    return append_row(initial, initial + scale * cumulative_sum(innovations));
  }
}
data {
  int<lower=1> G;
  int<lower=2> K;
  int<lower=2> T_vax;
  int<lower=2> T_calendar;
  vector<lower=0>[G] Y_group;
  vector<lower=0>[K] Y_age;
  matrix<lower=0>[G, K] exposure;
  matrix[K, K-1] age_basis;
  array[G] int<lower=1, upper=T_vax> tvax_bin;
  array[G] int<lower=1, upper=T_calendar> calendar_bin;
  vector<lower=0, upper=1>[G] vax;
  real gamma_initial_mean;
  real<lower=0> gamma_initial_sd;
  real<lower=0> sigma_gamma_prior_scale;
  real<lower=0> sigma_beta_prior_scale;
  real<lower=0> age_prior_sd;
}
parameters {
  real log_beta;
  real gamma1_raw;
  vector[T_vax-1] gamma_innov_raw;
  real<lower=0> sigma_gamma;
  vector[T_calendar-1] beta_innov_raw;
  real<lower=0> sigma_beta;
  vector[K-1] age_raw;
}
model {
  vector[T_vax] gamma = random_walk(gamma_initial_mean + gamma_initial_sd * gamma1_raw,
                                    sigma_gamma, gamma_innov_raw);
  vector[T_calendar] walk = random_walk(0, 1, beta_innov_raw);
  vector[T_calendar] log_beta_calendar = log_beta + sigma_beta * (walk - mean(walk));
  vector[K] age_effect = age_prior_sd * sqrt(K * 1.0 / (K-1)) * age_basis * age_raw;
  vector[G] eta = log_beta_calendar[calendar_bin] + gamma[tvax_bin] .* vax;
  log_beta ~ normal(0, 2);
  gamma1_raw ~ std_normal();
  gamma_innov_raw ~ std_normal();
  sigma_gamma ~ normal(0, sigma_gamma_prior_scale);
  beta_innov_raw ~ std_normal();
  sigma_beta ~ normal(0, sigma_beta_prior_scale);
  age_raw ~ std_normal();
  target += dot_product(Y_group, eta) + dot_product(Y_age, age_effect)
            - dot_product(exp(eta), exposure * exp(age_effect));
}
generated quantities {
  vector[T_vax] VE = 1 - exp(random_walk(
    gamma_initial_mean + gamma_initial_sd * gamma1_raw, sigma_gamma, gamma_innov_raw));
}
