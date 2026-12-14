// Discrete first-infection hazards before vaccination and after its reset.
// Cases are final symptomatic infection reports; infection dates can be
// known or marginalized through a sparse observation operator.
data {
  int<lower=1> G;
  int<lower=1> T;
  int<lower=2> V;
  int<lower=1> C;
  array[T] int<lower=1,upper=C> calendar;
  array[G] int<lower=0,upper=T> vaccination_day;
  array[G] int<lower=0,upper=1> initial_seed;
  array[G,T] int<lower=1,upper=V> vax_bin;
  matrix<lower=0>[G,T] foi;
  vector<lower=0>[G] n_unreported;
  vector<lower=0,upper=1>[T] reporting_cdf;
  real<lower=0,upper=1> symptom_prob;
  real<lower=0,upper=1> report_prob;
  int<lower=1> R;
  vector<lower=0>[R] case_count;
  int<lower=1> Z;
  vector<lower=0>[Z] observation_weight;
  array[Z] int<lower=1,upper=G*T> observation_column;
  array[R+1] int<lower=1,upper=Z+1> observation_pointer;
}
parameters {
  real log_beta;
  real gamma1_raw;
  vector[V-1] gamma_innov_raw;
  real<lower=0> sigma_gamma;
  vector[C-1] beta_innov_raw;
  vector<lower=0>[1] sigma_beta;
}
model {
  vector[V] gamma = append_row(-1+gamma1_raw,
    -1+gamma1_raw+sigma_gamma*cumulative_sum(gamma_innov_raw));
  vector[V] effect = gamma;
  vector[C] walk = append_row(0,cumulative_sum(beta_innov_raw));
  vector[C] beta = log_beta+sigma_beta[1]*(walk-mean(walk));
  matrix[G,T] last_infection_mass;
  real ascertainment = symptom_prob*report_prob;
  effect[1]=0;
  for(g in 1:G) {
    vector[T] h = to_vector(foi[g]) .* exp(beta[calendar]+effect[vax_bin[g]]);
    int v = vaccination_day[g];
    // Sum each episode separately: subtracting two large cumulative hazards
    // loses the post-vaccination hazard under extreme warm-up proposals.
    real post_probability = v<T ? -expm1(-sum(tail(h,T-v))) : 0;
    real no_post_symptoms = 1-symptom_prob*post_probability;
    vector[T] event_hazard = -expm1(-h);
    row_vector[T] mass = rep_row_vector(0,T);
    if(v>0 && !initial_seed[g]) {
      vector[v] before = append_row(0,head(cumulative_sum(head(h,v)),v-1));
      mass[1:v] = (no_post_symptoms*exp(-before).*head(event_hazard,v))';
    }
    if(v<T) {
      vector[T-v] before = append_row(0,head(cumulative_sum(tail(h,T-v)),T-v-1));
      mass[(v+1):T] = (exp(-before).*tail(event_hazard,T-v))';
    }
    last_infection_mass[g] = mass;
  }
  target += dot_product(n_unreported,log1m(ascertainment*(last_infection_mass*reporting_cdf)));
  target += dot_product(case_count,log(ascertainment*csr_matrix_times_vector(
    R,G*T,observation_weight,observation_column,observation_pointer,to_vector(last_infection_mass))));
  log_beta ~ normal(0,2);
  gamma1_raw ~ std_normal();
  gamma_innov_raw ~ std_normal();
  sigma_gamma ~ normal(0,.5);
  beta_innov_raw ~ std_normal();
  sigma_beta ~ normal(0,.5);
}
generated quantities {
  vector[V] VE = 1-exp(append_row(-1+gamma1_raw,
    -1+gamma1_raw+sigma_gamma*cumulative_sum(gamma_innov_raw)));
}
