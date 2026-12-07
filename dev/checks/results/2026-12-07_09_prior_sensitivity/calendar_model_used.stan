// Non-centred VE random walk plus calendar-time transmission variation.
// Calendar bins normally span seven study days; see make_stan_data().
// Default FoI/person-time offsets and VE priors match ve_noncentered.
// Centring the calendar walk separates it from the overall log_beta.

data {
  int<lower=1> N;
  int<lower=1> K;
  int<lower=1> T_vax;
  int<lower=1> T_calendar;
  array[N] int<lower=0> Y;
  vector[N] log_Ibar;
  vector[N] log_persdays;
  array[N] int<lower=0, upper=1> vax;
  array[N] int<lower=1, upper=T_vax> tvax_bin;
  array[N] int<lower=1, upper=T_calendar> calendar_bin;
  real gamma_initial_mean;
  real<lower=0> gamma_initial_sd;
  real<lower=0> sigma_gamma_prior_scale;
  real<lower=0> sigma_beta_prior_scale;
}

parameters {
  real log_beta;
  real gamma1_raw;
  vector[T_vax - 1] gamma_innov_raw;
  real<lower=0> sigma_gamma;
  vector[T_calendar - 1] beta_innov_raw;
  real<lower=0> sigma_beta;
}

transformed parameters {
  vector[T_vax] gamma;
  vector[T_calendar] beta_walk_raw;
  vector[T_calendar] calendar_effect;
  vector[T_calendar] log_beta_calendar;
  vector[N] log_mu;

  gamma[1] = gamma_initial_mean + gamma_initial_sd * gamma1_raw;
  if (T_vax > 1) {
    for (t in 2:T_vax)
      gamma[t] = gamma[t - 1] + sigma_gamma * gamma_innov_raw[t - 1];
  }

  beta_walk_raw[1] = 0;
  if (T_calendar > 1) {
    for (w in 2:T_calendar)
      beta_walk_raw[w] = beta_walk_raw[w - 1] + beta_innov_raw[w - 1];
  }
  calendar_effect = sigma_beta * (beta_walk_raw - mean(beta_walk_raw));
  log_beta_calendar = log_beta + calendar_effect;

  for (n in 1:N) {
    log_mu[n] = log_beta_calendar[calendar_bin[n]] + log_Ibar[n]
                + log_persdays[n] + gamma[tvax_bin[n]] * vax[n];
  }
}

model {
  log_beta ~ normal(0, 2);
  gamma1_raw ~ std_normal();
  gamma_innov_raw ~ std_normal();
  sigma_gamma ~ normal(0, sigma_gamma_prior_scale);
  beta_innov_raw ~ std_normal();
  sigma_beta ~ normal(0, sigma_beta_prior_scale);
  Y ~ poisson_log(log_mu);
}

generated quantities {
  vector[T_vax] VE = 1 - exp(gamma);
}
