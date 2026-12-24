# Get dependencies for a Stan function

Returns all Stan functions that the specified function depends on, in
topological order (dependencies before the functions that use them).

## Usage

``` r
pcd_stan_function_deps(
  function_name,
  stan_path = primarycensored::pcd_stan_path()
)
```

## Arguments

- function_name:

  Character string, the name of the Stan function.

- stan_path:

  Character string specifying the path to the directory containing Stan
  files. Defaults to the Stan path of the primarycensored package.

## Value

A character vector of function names that the specified function depends
on, ordered so that dependencies come before functions that use them.
The requested function itself is included as the last element.

## See also

Tools for working with package Stan functions
[`pcd_load_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_load_stan_functions.md),
[`pcd_stan_compile_args()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_compile_args.md),
[`pcd_stan_dist_id()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_dist_id.md),
[`pcd_stan_files()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_files.md),
[`pcd_stan_functions()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_functions.md),
[`pcd_stan_header()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_header.md),
[`pcd_stan_path()`](https://primarycensored.epinowcast.org/dev/reference/pcd_stan_path.md)

## Examples

``` r
# See what primarycensored_lpmf depends on
pcd_stan_function_deps("primarycensored_lpmf")
#>   [1] "primarycensored_log_cdf_diff"                        
#>   [2] "primarycensored_in_upper_tail"                       
#>   [3] "primarycensored_log_normalizer"                      
#>   [4] "primarycensored_apply_truncation"                    
#>   [5] "gumbel_log_sum_exp"                                  
#>   [6] "gamma_lcdf_logx"                                     
#>   [7] "gamma_lcdf_lccdf_logx"                               
#>   [8] "primarycensored_log_std_normal_cdf"                  
#>   [9] "gamma_log_rate"                                      
#>  [10] "dist_has_positive_support"                           
#>  [11] "lognormal_lcdf_underflows"                           
#>  [12] "pstep_lcdf"                                          
#>  [13] "hazards_to_pmf"                                      
#>  [14] "phazard_lcdf"                                        
#>  [15] "primarycensored_loglogistic_lcdf"                    
#>  [16] "gengamma_lcdf"                                       
#>  [17] "dist_lcdf"                                           
#>  [18] "gumbel_delay_lcdf"                                   
#>  [19] "gumbel_numeric_delay"                                
#>  [20] "tgumbel_log_delta_window"                            
#>  [21] "tgumbel_log1m_exp_neg_exp"                           
#>  [22] "tgumbel_log_norm"                                    
#>  [23] "tgumbel_lpdf"                                        
#>  [24] "gumbel_numeric_point"                                
#>  [25] "primarycensored_gumbel_ode"                          
#>  [26] "gumbel_numeric_piece_lcdf"                           
#>  [27] "gumbel_numeric_spike_lcdf"                           
#>  [28] "gumbel_numeric_z_limits"                             
#>  [29] "gumbel_z_log_integrand"                              
#>  [30] "gumbel_numeric_z_half"                               
#>  [31] "gumbel_numeric_z_lcdf"                               
#>  [32] "primarycensored_gumbel_numeric_lcdf"                 
#>  [33] "primarycensored_gumbel_numeric_cdf"                  
#>  [34] "expgrowth_lpdf"                                      
#>  [35] "primarycensored_log_diff_exp"                        
#>  [36] "tlogis_log_mass"                                     
#>  [37] "tlogis_lpdf"                                         
#>  [38] "primary_lpdf"                                        
#>  [39] "primarycensored_ode"                                 
#>  [40] "tlogis_spike_times"                                  
#>  [41] "primarycensored_numeric_cdf"                         
#>  [42] "check_uniform_terms_params"                          
#>  [43] "check_for_uniform_terms"                             
#>  [44] "expgrowth_cdf"                                       
#>  [45] "expgrowth_lcdf"                                      
#>  [46] "tgumbel_lcdf"                                        
#>  [47] "tlogis_lcdf"                                         
#>  [48] "primary_lcdf"                                        
#>  [49] "check_for_analytical"                                
#>  [50] "check_for_tilt_transform"                            
#>  [51] "check_for_exptilt"                                   
#>  [52] "check_for_gumbel"                                    
#>  [53] "gumbel_n_terms"                                      
#>  [54] "check_for_gumbel_params"                             
#>  [55] "check_for_tlogis"                                    
#>  [56] "tlogis_log_bound"                                    
#>  [57] "tlogis_series_terms"                                 
#>  [58] "tlogis_plan"                                         
#>  [59] "tlogis_is_valid"                                     
#>  [60] "tlogis_n_pos"                                        
#>  [61] "tlogis_n_neg"                                        
#>  [62] "tlogis_plan_applies"                                 
#>  [63] "check_for_tlogis_params"                             
#>  [64] "check_for_analytical_params"                         
#>  [65] "primary_lcdf_vec"                                    
#>  [66] "discretestep_lcdf"                                   
#>  [67] "discretehazard_lcdf"                                 
#>  [68] "check_for_cpp_uniform"                               
#>  [69] "primarycensored_uniform_lcdf_from_terms"             
#>  [70] "primarycensored_gamma_uniform_terms"                 
#>  [71] "primarycensored_lognormal_uniform_terms"             
#>  [72] "log_weibull_g"                                       
#>  [73] "primarycensored_weibull_uniform_terms"               
#>  [74] "primarycensored_gengamma_uniform_terms"              
#>  [75] "loglogistic_ratio_small"                             
#>  [76] "loglogistic_partial_at_one"                          
#>  [77] "loglogistic_tau_integral"                            
#>  [78] "loglogistic_tail_term"                               
#>  [79] "loglogistic_ratio_large"                             
#>  [80] "loglogistic_moment_ratio"                            
#>  [81] "loglogistic_log_tf"                                  
#>  [82] "primarycensored_loglogistic_uniform_terms"           
#>  [83] "primarycensored_exponential_uniform_terms"           
#>  [84] "primarycensored_normal_uniform_terms"                
#>  [85] "primarycensored_beta_uniform_terms"                  
#>  [86] "primarycensored_inv_gamma_lcdf"                      
#>  [87] "primarycensored_invgamma_uniform_terms"              
#>  [88] "primarycensored_pareto_uniform_terms"                
#>  [89] "primarycensored_uniform_terms"                       
#>  [90] "loglogistic_log_error_scale"                         
#>  [91] "loglogistic_window_ill_conditioned"                  
#>  [92] "primarycensored_loglogistic_lccdf"                   
#>  [93] "loglogistic_numeric_ode"                             
#>  [94] "loglogistic_numeric_lcdf"                            
#>  [95] "primarycensored_uniform_lcdf"                        
#>  [96] "primarycensored_loglogistic_uniform_lcdf"            
#>  [97] "check_for_uniform_survival"                          
#>  [98] "primarycensored_uniform_log_survival_integral"       
#>  [99] "check_uniform_survival_delay"                        
#> [100] "primarycensored_uniform_lccdf"                       
#> [101] "primarycensored_gauss_legendre_nodes"                
#> [102] "primarycensored_gauss_legendre_log_weights"          
#> [103] "primarycensored_lognormal_tilt_one_panel"            
#> [104] "primarycensored_lognormal_tilt_panel"                
#> [105] "primarycensored_lognormal_tilt_bump"                 
#> [106] "log_tilt_transform_context"                          
#> [107] "primarycensored_exptilt_form"                        
#> [108] "check_for_tilt_transform_at"                         
#> [109] "primarycensored_moments_from_partial"                
#> [110] "primarycensored_gamma_tilt_moments"                  
#> [111] "primarycensored_stacy_tilt_moments"                  
#> [112] "primarycensored_tilt_moments"                        
#> [113] "primarycensored_lognormal_tilt_quadrature"           
#> [114] "primarycensored_lognormal_tilt_series"               
#> [115] "primarycensored_lognormal_tilt_pair"                 
#> [116] "check_for_cpp_tilt"                                  
#> [117] "primarycensored_stacy_series"                        
#> [118] "primarycensored_loglogistic_tilt_series"             
#> [119] "primarycensored_tilt_pair"                           
#> [120] "log_tilt_transform_pair_shared"                      
#> [121] "log_tilt_transform_pair"                             
#> [122] "primarycensored_exptilt_terms"                       
#> [123] "primarycensored_tail_diff"                           
#> [124] "primarycensored_exptilt_lcdf_from_terms"             
#> [125] "primarycensored_exptilt_small_window_lcdf_from_terms"
#> [126] "primarycensored_exptilt_small_delay_lcdf_from_terms" 
#> [127] "primarycensored_exptilt_lcdf_shared"                 
#> [128] "primarycensored_exptilt_lcdf"                        
#> [129] "gumbel_series_accepted"                              
#> [130] "primarycensored_gumbel_terms"                        
#> [131] "gumbel_finite_abs"                                   
#> [132] "primarycensored_gumbel_lcdf_from_terms"              
#> [133] "primarycensored_gumbel_lcdf"                         
#> [134] "tlogis_weights"                                      
#> [135] "primarycensored_tlogis_terms"                        
#> [136] "tlogis_terms_diff"                                   
#> [137] "tlogis_weighted_sum"                                 
#> [138] "tlogis_part_before_window"                           
#> [139] "tlogis_part_above_location"                          
#> [140] "tlogis_part_below_location"                          
#> [141] "primarycensored_tlogis_lcdf_from_terms"              
#> [142] "tlogis_is_small_delay"                               
#> [143] "primarycensored_tlogis_small_delay_lcdf"             
#> [144] "primarycensored_tlogis_lcdf"                         
#> [145] "primarycensored_analytical_lcdf_raw"                 
#> [146] "primarycensored_analytical_lcdf"                     
#> [147] "primarycensored_analytical_cdf"                      
#> [148] "primarycensored_cdf"                                 
#> [149] "primarycensored_lcdf"                                
#> [150] "primarycensored_truncation_bounds"                   
#> [151] "primarycensored_exptilt_lcdf_pair"                   
#> [152] "primarycensored_lpmf"                                

# A function with no dependencies
pcd_stan_function_deps("expgrowth_pdf")
#> [1] "expgrowth_pdf"
```
