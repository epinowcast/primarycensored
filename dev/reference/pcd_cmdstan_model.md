# Create a CmdStanModel with primarycensored Stan functions

This function creates a CmdStanModel object using the Stan model and
functions from primarycensored and optionally includes additional
user-specified Stan files.

## Usage

``` r
pcd_cmdstan_model(
  include_paths = primarycensored::pcd_stan_path(),
  ...,
  cpp = TRUE
)
```

## Arguments

- include_paths:

  Character vector of paths to include for Stan compilation. Defaults to
  the result of
  [`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md).

- ...:

  Additional arguments passed to cmdstanr::cmdstan_model().

- cpp:

  Logical, whether to use the faster C++ versions of the Stan functions
  that have one (see
  [`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md)).
  When TRUE, and `include_paths` contains
  [`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md),
  the Stan files are written to a directory in the session's temporary
  directory with those functions declared without a body. That directory
  replaces
  [`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md)
  in `include_paths`, the header is passed as `user_header` unless one
  is given in `...`, and the model is compiled there unless `dir` is
  given in `...`. Later calls in the same session reuse the compiled
  model. Default is TRUE.

## Value

A CmdStanModel object.

## Details

The underlying Stan model (`pcens_model.stan`) supports various
features:

- Multiple probability distributions for modeling delays

- Primary and secondary censoring

- Truncation

- Optional use of reduce_sum for improved performance (via within chain
  parallelism).

- Flexible prior specifications

- Optional computation of log-likelihood for model comparison

## See also

Modelling wrappers for external fitting packages
[`fitdistdoublecens()`](https://primarycensored.epinowcast.org/dev/reference/fitdistdoublecens.md),
[`pcd_as_stan_data()`](https://primarycensored.epinowcast.org/dev/reference/pcd_as_stan_data.md)

## Examples

``` r
# \donttest{
if (!is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) {
  model <- pcd_cmdstan_model()
  model
}
#> Note: this model has dependencies CmdStanR does not track: the user header includes other headers. If those files change, rebuild with force_recompile = TRUE.
#> functions {
#>   #include nonparametric.stan
#>   #include primarycensored.stan
#>   #include primarycensored_ode.stan
#>   #include primarycensored_analytical_cdf.stan
#>   #include primarycensored_exptilt.stan
#>   #include primarycensored_tlogis.stan
#>   #include primarycensored_gumbel.stan
#>   #include expgrowth.stan
#>   #include tlogis.stan
#>   #include tgumbel.stan
#> 
#>   real partial_sum(array[] int groups, int start, int end,
#>                    data array[] int group_pwindow,
#>                    data array[] real group_L,
#>                    data array[] real group_D,
#>                    data array[] int point_start,
#>                    data array[] real points,
#>                    data array[] int interval_start,
#>                    data array[] int interval_n,
#>                    data array[] int interval_lower,
#>                    data array[] int interval_upper,
#>                    int dist_id, array[] real params,
#>                    int primary_id, array[] real primary_params) {
#>     real partial_target = 0;
#>     for (g in start:end) {
#>       int p1 = point_start[g];
#>       int p2 = point_start[g + 1] - 1;
#>       int i1 = interval_start[g];
#>       int i2 = interval_start[g + 1] - 1;
#>       partial_target += primarycensored_lpmf(
#>         interval_n[i1:i2] | points[p1:p2], interval_lower[i1:i2],
#>         interval_upper[i1:i2], dist_id, params, group_pwindow[g], group_L[g],
#>         group_D[g], primary_id, primary_params
#>       );
#>     }
#>     return partial_target;
#>   }
#> }
#> 
#> data {
#>   int<lower=0> N;  // number of observations
#>   // observed delays (may be negative for signed-support delays)
#>   array[N] int d;
#>   array[N] int d_upper;     // observed delays upper bound
#>   array[N] int<lower=0> n;     // number of occurrences for each delay
#>   array[N] int<lower=0> pwindow; // primary censoring window
#>   // lower truncation; -Inf for no lower truncation
#>   array[N] real L;
#>   // upper truncation; +Inf for no upper truncation
#>   array[N] real D;
#>   // Distribution identifier. 1..25 and 29 = parametric families, 29 being the
#>   // log-logistic with parameters [scale, shape]. The non-parametric step CDF
#>   // has the same likelihood for all three of the entries below; they only
#>   // differ in the prior on the PMF / hazards:
#>   //   26 = step CDF, Dirichlet prior on the PMF;
#>   //   27 = step CDF, Gaussian random walk on the logit hazards;
#>   //   28 = step CDF, IID logit random effects on the hazards.
#>   int<lower=1, upper=29> dist_id;
#>   int<lower=1, upper=4> primary_id; // primary distribution identifier
#>   int<lower=0> n_params; // number of distribution parameters
#>   int<lower=0> n_primary_params; // number of primary distribution parameters
#>   int<lower=0, upper=1> compute_log_lik; // whether to compute log likelihood
#>   int<lower=0, upper=1> use_reduce_sum; // whether to use reduce_sum
#>   vector[n_params] param_lower_bounds; // lower bounds for parameters
#>   vector[n_params] param_upper_bounds; // upper bounds for parameters
#>   vector[n_primary_params] primary_param_lower_bounds; // lower bounds for primary parameters
#>   vector[n_primary_params] primary_param_upper_bounds; // upper bounds for primary parameters
#>   array[n_params] real prior_location; // location parameters for priors
#>   array[n_params] real prior_scale; // scale parameters for priors
#>   array[n_primary_params] real primary_prior_location; // location parameters for primary priors
#>   array[n_primary_params] real primary_prior_scale; // scale parameters for primary priors
#>   // Non-parametric block. `dist_id` (26/27/28) selects the family;
#>   // priors flow through `np_*` data fields populated from R by
#>   // `pcd_as_stan_data()` from the user-facing `priors` argument.
#>   //   dist_id == 26: Dirichlet on the simplex (concentration in
#>   //                  `np_dirichlet_alpha`).
#>   //   dist_id == 27: Gaussian random walk on the logit hazards
#>   //                  (`alpha ~ N(mean, sd)`, `log_sigma ~ N(mean, sd)`).
#>   //   dist_id == 28: IID logit random effects on the hazards (same
#>   //                  priors as 27).
#>   int<lower=0, upper=1> nonparametric;
#>   int<lower=0> K_np; // number of bins
#>   vector[K_np + 1] np_boundaries; // bin boundaries (length K_np + 1)
#>   vector<lower=0>[K_np] np_dirichlet_alpha; // Dirichlet concentration
#>   real np_alpha_mean; // hazard intercept prior mean (logit scale)
#>   real<lower=0> np_alpha_sd; // hazard intercept prior sd
#>   real np_log_sigma_mean; // log_sigma prior mean
#>   real<lower=0> np_log_sigma_sd; // log_sigma prior sd
#>   // Groups for the likelihood, built by pcd_as_stan_data(). Rows that share
#>   // pwindow, L and D form a group, and rows of a group with the same d and
#>   // d_upper form an interval. Group g has the sorted unique interval end
#>   // points points[point_start[g]:(point_start[g + 1] - 1)] and the
#>   // intervals interval_start[g]:(interval_start[g + 1] - 1). Each interval
#>   // has interval_n observations and its ends at positions interval_lower
#>   // and interval_upper of its group's points.
#>   int<lower=0> n_groups;
#>   array[n_groups] int<lower=0> group_pwindow;
#>   array[n_groups] real group_L;
#>   array[n_groups] real group_D;
#>   int<lower=0> n_points;
#>   array[n_groups + 1] int<lower=1> point_start;
#>   array[n_points] real points;
#>   int<lower=0> n_intervals;
#>   array[n_groups + 1] int<lower=1> interval_start;
#>   array[n_intervals] int<lower=0> interval_n;
#>   array[n_intervals] int<lower=1> interval_lower;
#>   array[n_intervals] int<lower=1> interval_upper;
#> }
#> 
#> transformed data {
#>   array[n_groups] int group_indexes = linspaced_int_array(n_groups, 1,
#>                                                           n_groups);
#>   // Sizes for the non-parametric parameter branches. Exactly one is K_np;
#>   // both are 0 when nonparametric = 0. Stan forbids `simplex[0]`, so we
#>   // pad to size 1 when the simplex branch is inactive and ignore it.
#>   int simplex_active = (nonparametric == 1 && dist_id == 26) ? 1 : 0;
#>   int K_simplex = simplex_active == 1 ? K_np : 1;
#>   // Both hazard parameterisations share the same set of unconstrained
#>   // parameters (alpha, sigma, eps_1..eps_{K-1}); they only differ in
#>   // how `np_weights` is assembled in `transformed parameters`.
#>   int K_hazard = (nonparametric == 1 && (dist_id == 27
#>                   || dist_id == 28)) ? K_np : 0;
#>   int n_eps = K_hazard > 0 ? K_hazard - 1 : 0;
#>   // Length of the params array consumed by primarycensored_lpmf:
#>   // - parametric path: n_params
#>   // - non-parametric: 2 * K_np + 1 = (K_np + 1) boundaries + K_np weights
#>   int n_lpmf_params = nonparametric == 1 ? 2 * K_np + 1 : n_params;
#>   for (i in 1:N) {
#>     if (d[i] < L[i]) {
#>       reject("d[", i, "] = ", d[i], " is below the lower truncation L[", i,
#>              "] = ", L[i]);
#>     }
#>     if (d_upper[i] > D[i]) {
#>       reject("d_upper[", i, "] = ", d_upper[i],
#>              " is above the upper truncation D[", i, "] = ", D[i]);
#>     }
#>   }
#> }
#> 
#> parameters {
#>   vector<lower=param_lower_bounds, upper=param_upper_bounds>[n_params] params; // distribution parameters
#>   vector<lower=primary_param_lower_bounds, upper=primary_param_upper_bounds>[n_primary_params] primary_params; // primary distribution parameters
#>   // Non-parametric parameters. At most one branch is active (size > 0).
#>   simplex[K_simplex] np_pmf;
#>   array[K_hazard > 0 ? 1 : 0] real np_alpha;
#>   array[K_hazard > 0 ? 1 : 0] real<lower=0> np_sigma;
#>   vector[n_eps] np_eps;
#> }
#> 
#> transformed parameters {
#>   // Assemble the array consumed by primarycensored_lpmf. For parametric
#>   // distributions this is just the parametric `params`; for dist_id
#>   // 26/27/28 it is [boundaries (K_np + 1), pmf or hazards (K_np)].
#>   array[n_lpmf_params] real lpmf_params;
#>   vector[K_np] np_weights; // pmf for dist_id 26, hazards for 27/28
#>   if (nonparametric == 1) {
#>     if (dist_id == 26) {
#>       np_weights = np_pmf;
#>     } else {
#>       // Build hazards on the logit scale, pinning the final hazard to 1
#>       // so the implied PMF sums to 1. dist_id == 27 uses a Gaussian
#>       // random walk (logit(h_i) = logit(h_{i-1}) + sigma * eps_i);
#>       // dist_id == 28 uses IID logit random effects around the
#>       // intercept (logit(h_i) = alpha + sigma * eps_i, eps_i ~ N(0, 1)).
#>       vector[K_np] logit_h;
#>       logit_h[1] = np_alpha[1];
#>       if (K_np > 1) {
#>         if (dist_id == 27) {
#>           for (i in 2:K_np) {
#>             logit_h[i] = logit_h[i - 1] + np_sigma[1] * np_eps[i - 1];
#>           }
#>         } else {
#>           for (i in 2:K_np) {
#>             logit_h[i] = np_alpha[1] + np_sigma[1] * np_eps[i - 1];
#>           }
#>         }
#>       }
#>       np_weights = inv_logit(logit_h);
#>       np_weights[K_np] = 1;
#>     }
#>     for (k in 1:(K_np + 1)) lpmf_params[k] = np_boundaries[k];
#>     for (k in 1:K_np) lpmf_params[K_np + 1 + k] = np_weights[k];
#>   } else {
#>     lpmf_params = to_array_1d(params);
#>   }
#> }
#> 
#> model {
#>   // Priors
#>   for (i in 1:n_params) {
#>     params[i] ~ normal(prior_location[i], prior_scale[i]);
#>   }
#>   if (n_primary_params) {
#>     for (i in 1:n_primary_params) {
#>       primary_params[i] ~ normal(
#>         primary_prior_location[i],
#>         primary_prior_scale[i]
#>       );
#>     }
#>   }
#>   if (nonparametric == 1) {
#>     if (dist_id == 26) {
#>       np_pmf ~ dirichlet(np_dirichlet_alpha);
#>     } else {
#>       // Shared priors for both hazard parameterisations (RW and RE).
#>       np_alpha[1] ~ normal(np_alpha_mean, np_alpha_sd);
#>       log(np_sigma[1]) ~ normal(np_log_sigma_mean, np_log_sigma_sd);
#>       target += -log(np_sigma[1]); // Jacobian for log transform
#>       np_eps ~ std_normal();
#>     }
#>   }
#> 
#>   // Likelihood
#>   if (use_reduce_sum) {
#>     target += reduce_sum(partial_sum, group_indexes, 1, group_pwindow,
#>                          group_L, group_D, point_start, points,
#>                          interval_start, interval_n, interval_lower,
#>                          interval_upper, dist_id, lpmf_params, primary_id,
#>                          to_array_1d(primary_params));
#>   } else {
#>     target += partial_sum(group_indexes, 1, n_groups, group_pwindow, group_L,
#>                           group_D, point_start, points, interval_start,
#>                           interval_n, interval_lower, interval_upper,
#>                           dist_id, lpmf_params, primary_id,
#>                           to_array_1d(primary_params));
#>   }
#> }
#> 
#> generated quantities {
#>   vector[compute_log_lik ? N : 0] log_lik;
#>   if (compute_log_lik) {
#>     for (i in 1:N) {
#>       log_lik[i] = primarycensored_lpmf(
#>         d[i] | dist_id, lpmf_params,
#>         pwindow[i], d_upper[i], L[i], D[i],
#>         primary_id, to_array_1d(primary_params)
#>       );
#>     }
#>   }
#> }
# }
```
