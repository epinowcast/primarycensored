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
#>   [2] "primarycensored_log_normalizer"                      
#>   [3] "primarycensored_apply_truncation"                    
#>   [4] "gumbel_log_sum_exp"                                  
#>   [5] "gamma_lcdf_logx"                                     
#>   [6] "gamma_lcdf_lccdf_logx"                               
#>   [7] "primarycensored_log_std_normal_cdf"                  
#>   [8] "gamma_log_rate"                                      
#>   [9] "dist_has_positive_support"                           
#>  [10] "lognormal_lcdf_underflows"                           
#>  [11] "pstep_lcdf"                                          
#>  [12] "hazards_to_pmf"                                      
#>  [13] "phazard_lcdf"                                        
#>  [14] "primarycensored_loglogistic_lcdf"                    
#>  [15] "gengamma_lcdf"                                       
#>  [16] "dist_lcdf"                                           
#>  [17] "gumbel_delay_lcdf"                                   
#>  [18] "gumbel_numeric_delay"                                
#>  [19] "tgumbel_log_delta_window"                            
#>  [20] "tgumbel_log1m_exp_neg_exp"                           
#>  [21] "tgumbel_log_norm"                                    
#>  [22] "tgumbel_lpdf"                                        
#>  [23] "gumbel_numeric_point"                                
#>  [24] "primarycensored_gumbel_ode"                          
#>  [25] "gumbel_numeric_piece_lcdf"                           
#>  [26] "gumbel_numeric_spike_lcdf"                           
#>  [27] "gumbel_numeric_z_limits"                             
#>  [28] "gumbel_z_log_integrand"                              
#>  [29] "gumbel_numeric_z_half"                               
#>  [30] "gumbel_numeric_z_lcdf"                               
#>  [31] "primarycensored_gumbel_numeric_lcdf"                 
#>  [32] "primarycensored_gumbel_numeric_cdf"                  
#>  [33] "expgrowth_lpdf"                                      
#>  [34] "primarycensored_log_diff_exp"                        
#>  [35] "tlogis_log_mass"                                     
#>  [36] "tlogis_lpdf"                                         
#>  [37] "primary_lpdf"                                        
#>  [38] "primarycensored_ode"                                 
#>  [39] "tlogis_spike_times"                                  
#>  [40] "primarycensored_numeric_cdf"                         
#>  [41] "check_uniform_terms_params"                          
#>  [42] "check_for_uniform_terms"                             
#>  [43] "expgrowth_cdf"                                       
#>  [44] "expgrowth_lcdf"                                      
#>  [45] "tgumbel_lcdf"                                        
#>  [46] "tlogis_lcdf"                                         
#>  [47] "primary_lcdf"                                        
#>  [48] "check_for_analytical"                                
#>  [49] "check_for_tilt_transform"                            
#>  [50] "check_for_exptilt"                                   
#>  [51] "check_for_gumbel"                                    
#>  [52] "gumbel_n_terms"                                      
#>  [53] "check_for_gumbel_params"                             
#>  [54] "check_for_tlogis"                                    
#>  [55] "tlogis_log_bound"                                    
#>  [56] "tlogis_series_terms"                                 
#>  [57] "tlogis_plan"                                         
#>  [58] "tlogis_is_valid"                                     
#>  [59] "tlogis_n_pos"                                        
#>  [60] "tlogis_n_neg"                                        
#>  [61] "tlogis_plan_applies"                                 
#>  [62] "check_for_tlogis_params"                             
#>  [63] "check_for_analytical_params"                         
#>  [64] "primary_lcdf_vec"                                    
#>  [65] "discretestep_lcdf"                                   
#>  [66] "discretehazard_lcdf"                                 
#>  [67] "check_for_cpp_uniform"                               
#>  [68] "primarycensored_uniform_lcdf_from_terms"             
#>  [69] "primarycensored_gamma_uniform_terms"                 
#>  [70] "primarycensored_lognormal_uniform_terms"             
#>  [71] "log_weibull_g"                                       
#>  [72] "primarycensored_weibull_uniform_terms"               
#>  [73] "primarycensored_gengamma_uniform_terms"              
#>  [74] "loglogistic_ratio_small"                             
#>  [75] "loglogistic_partial_at_one"                          
#>  [76] "loglogistic_tau_integral"                            
#>  [77] "loglogistic_tail_term"                               
#>  [78] "loglogistic_ratio_large"                             
#>  [79] "loglogistic_moment_ratio"                            
#>  [80] "loglogistic_log_tf"                                  
#>  [81] "primarycensored_loglogistic_uniform_terms"           
#>  [82] "primarycensored_exponential_uniform_terms"           
#>  [83] "primarycensored_normal_uniform_terms"                
#>  [84] "primarycensored_beta_uniform_terms"                  
#>  [85] "primarycensored_inv_gamma_lcdf"                      
#>  [86] "primarycensored_invgamma_uniform_terms"              
#>  [87] "primarycensored_pareto_uniform_terms"                
#>  [88] "primarycensored_uniform_terms"                       
#>  [89] "loglogistic_log_error_scale"                         
#>  [90] "loglogistic_window_ill_conditioned"                  
#>  [91] "primarycensored_loglogistic_lccdf"                   
#>  [92] "loglogistic_numeric_ode"                             
#>  [93] "loglogistic_numeric_lcdf"                            
#>  [94] "primarycensored_uniform_lcdf"                        
#>  [95] "primarycensored_loglogistic_uniform_lcdf"            
#>  [96] "primarycensored_gauss_legendre_nodes"                
#>  [97] "primarycensored_gauss_legendre_log_weights"          
#>  [98] "primarycensored_lognormal_tilt_one_panel"            
#>  [99] "primarycensored_lognormal_tilt_panel"                
#> [100] "primarycensored_lognormal_tilt_bump"                 
#> [101] "log_tilt_transform_context"                          
#> [102] "primarycensored_exptilt_form"                        
#> [103] "check_for_tilt_transform_at"                         
#> [104] "primarycensored_moments_from_partial"                
#> [105] "primarycensored_gamma_tilt_moments"                  
#> [106] "primarycensored_stacy_tilt_moments"                  
#> [107] "primarycensored_tilt_moments"                        
#> [108] "primarycensored_lognormal_tilt_quadrature"           
#> [109] "primarycensored_lognormal_tilt_series"               
#> [110] "primarycensored_lognormal_tilt_pair"                 
#> [111] "check_for_cpp_tilt"                                  
#> [112] "primarycensored_stacy_series"                        
#> [113] "primarycensored_loglogistic_tilt_series"             
#> [114] "primarycensored_tilt_pair"                           
#> [115] "log_tilt_transform_pair_shared"                      
#> [116] "log_tilt_transform_pair"                             
#> [117] "primarycensored_exptilt_terms"                       
#> [118] "primarycensored_tail_diff"                           
#> [119] "primarycensored_exptilt_lcdf_from_terms"             
#> [120] "primarycensored_exptilt_small_window_lcdf_from_terms"
#> [121] "primarycensored_exptilt_small_delay_lcdf_from_terms" 
#> [122] "primarycensored_exptilt_lcdf_shared"                 
#> [123] "primarycensored_exptilt_lcdf"                        
#> [124] "gumbel_series_accepted"                              
#> [125] "primarycensored_gumbel_terms"                        
#> [126] "gumbel_finite_abs"                                   
#> [127] "primarycensored_gumbel_lcdf_from_terms"              
#> [128] "primarycensored_gumbel_lcdf"                         
#> [129] "tlogis_weights"                                      
#> [130] "primarycensored_tlogis_terms"                        
#> [131] "tlogis_terms_diff"                                   
#> [132] "tlogis_weighted_sum"                                 
#> [133] "tlogis_part_before_window"                           
#> [134] "tlogis_part_above_location"                          
#> [135] "tlogis_part_below_location"                          
#> [136] "primarycensored_tlogis_lcdf_from_terms"              
#> [137] "tlogis_is_small_delay"                               
#> [138] "primarycensored_tlogis_small_delay_lcdf"             
#> [139] "primarycensored_tlogis_lcdf"                         
#> [140] "primarycensored_analytical_lcdf_raw"                 
#> [141] "primarycensored_analytical_lcdf"                     
#> [142] "primarycensored_analytical_cdf"                      
#> [143] "primarycensored_cdf"                                 
#> [144] "primarycensored_lcdf"                                
#> [145] "primarycensored_truncation_bounds"                   
#> [146] "primarycensored_exptilt_lcdf_pair"                   
#> [147] "primarycensored_lpmf"                                

# A function with no dependencies
pcd_stan_function_deps("expgrowth_pdf")
#> [1] "expgrowth_pdf"
```
