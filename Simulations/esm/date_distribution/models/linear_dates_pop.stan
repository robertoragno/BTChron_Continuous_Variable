// linear_dates.stan plus a distribution for the true dates: a normal with
// estimated centre (mu_t) and spread (tau_t), shared by all records.
data {
  int n;                        // number of finds
  int n_years;                  // candidate years per find
  vector[n] y;                  // measured values
  matrix[n, n_years] year;      // candidate years of each find
  matrix[n, n_years] log_p;     // log probability of each candidate year
  array[n] int first;           // each find only uses the candidate years
  array[n] int last;            // from column first to column last
  real centre;                  // middle of the study period
}
parameters {
  real a;                       // value at the centre of the period
  real slope100;                // change in value per 100 years
  real<lower=0> sigma;          // noise around the trend
  real mu_t;                    // centre of the dates, offset from centre
  real<lower=0> tau_t;          // spread of the dates, in years
}
model {
  a ~ normal(0, 10);
  slope100 ~ normal(0, 5);
  sigma ~ exponential(1);
  mu_t ~ normal(0, 500);
  tau_t ~ normal(0, 300);
  for (i in 1:n) {
    row_vector[last[i] - first[i] + 1] from_centre = year[i, first[i]:last[i]] - centre;
    row_vector[last[i] - first[i] + 1] resid = (y[i] - a - slope100 * from_centre / 100) / sigma;
    row_vector[last[i] - first[i] + 1] date_z = (from_centre - mu_t) / tau_t;
    target += log_sum_exp(log_p[i, first[i]:last[i]] - log(sigma) - 0.5 * square(resid)
                                                    - log(tau_t) - 0.5 * square(date_z));
  }
}
generated quantities {
  real slope = slope100 / 100;
  real intercept = a - slope * centre;
}
