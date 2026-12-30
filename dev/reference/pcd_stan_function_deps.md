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
#>   [3] "primarycensored_in_upper_tail"                       
#>   [4] "check_for_uniform_survival"                          
#>   [5] "check_for_exptilt"                                   
#>   [6] "check_for_survival"                                  
#>   [7] "check_for_large_shape"                               
#>   [8] "gamma_lead_logx"                                     
#>   [9] "primarycensored_log_std_normal_cdf"                  
#>  [10] "gamma_large_shape_tail_logx"                         
#>  [11] "gamma_upper_fraction_logx"                           
#>  [12] "gamma_lcdf_logx"                                     
#>  [13] "gamma_lcdf_lccdf_logx"                               
#>  [14] "lgamma_increment"                                    
#>  [15] "gamma_log_rate"                                      
#>  [16] "primarycensored_uniform_log_survival_integral"       
#>  [17] "check_uniform_survival_delay"                        
#>  [18] "dist_has_positive_support"                           
#>  [19] "check_survival_delay"                                
#>  [20] "primarycensored_use_survival"                        
#>  [21] "primarycensored_uniform_lccdf"                       
#>  [22] "primarycensored_log_diff_exp"                        
#>  [23] "primarycensored_stacy_series"                        
#>  [24] "loglogistic_ratio_small"                             
#>  [25] "loglogistic_partial_at_one"                          
#>  [26] "loglogistic_tau_integral"                            
#>  [27] "loglogistic_tail_term"                               
#>  [28] "loglogistic_ratio_large"                             
#>  [29] "loglogistic_moment_ratio"                            
#>  [30] "primarycensored_loglogistic_tilt_series"             
#>  [31] "primarycensored_gauss_legendre_nodes"                
#>  [32] "primarycensored_gauss_legendre_log_weights"          
#>  [33] "primarycensored_lognormal_tilt_one_panel"            
#>  [34] "primarycensored_lognormal_tilt_panel"                
#>  [35] "primarycensored_lognormal_tilt_quadrature"           
#>  [36] "primarycensored_lognormal_tilt_series"               
#>  [37] "primarycensored_lognormal_tilt_pair"                 
#>  [38] "primarycensored_tilt_pair"                           
#>  [39] "primarycensored_log_mean_tilt"                       
#>  [40] "primarycensored_exptilt_lccdf"                       
#>  [41] "primarycensored_analytical_lccdf"                    
#>  [42] "primarycensored_lpmf_log_normalizer"                 
#>  [43] "primarycensored_apply_truncation"                    
#>  [44] "gumbel_log_sum_exp"                                  
#>  [45] "lognormal_lcdf_underflows"                           
#>  [46] "pstep_lcdf"                                          
#>  [47] "hazards_to_pmf"                                      
#>  [48] "phazard_lcdf"                                        
#>  [49] "primarycensored_loglogistic_lcdf"                    
#>  [50] "gengamma_lcdf"                                       
#>  [51] "dist_lcdf"                                           
#>  [52] "gumbel_delay_lcdf"                                   
#>  [53] "gumbel_numeric_delay"                                
#>  [54] "tgumbel_log_delta_window"                            
#>  [55] "tgumbel_log1m_exp_neg_exp"                           
#>  [56] "tgumbel_log_norm"                                    
#>  [57] "tgumbel_lpdf"                                        
#>  [58] "gumbel_numeric_point"                                
#>  [59] "primarycensored_gumbel_ode"                          
#>  [60] "gumbel_numeric_piece_lcdf"                           
#>  [61] "gumbel_numeric_spike_lcdf"                           
#>  [62] "gumbel_numeric_z_limits"                             
#>  [63] "gumbel_z_log_integrand"                              
#>  [64] "gumbel_numeric_z_half"                               
#>  [65] "gumbel_numeric_z_lcdf"                               
#>  [66] "primarycensored_gumbel_numeric_lcdf"                 
#>  [67] "primarycensored_gumbel_numeric_cdf"                  
#>  [68] "expgrowth_lpdf"                                      
#>  [69] "tlogis_log_mass"                                     
#>  [70] "tlogis_lpdf"                                         
#>  [71] "primary_lpdf"                                        
#>  [72] "primarycensored_ode"                                 
#>  [73] "tlogis_spike_times"                                  
#>  [74] "primarycensored_numeric_cdf"                         
#>  [75] "check_uniform_terms_params"                          
#>  [76] "check_for_uniform_terms"                             
#>  [77] "expgrowth_cdf"                                       
#>  [78] "expgrowth_lcdf"                                      
#>  [79] "tgumbel_lcdf"                                        
#>  [80] "tlogis_lcdf"                                         
#>  [81] "primary_lcdf"                                        
#>  [82] "check_for_analytical"                                
#>  [83] "check_for_tilt_transform"                            
#>  [84] "check_for_gumbel"                                    
#>  [85] "gumbel_n_terms"                                      
#>  [86] "check_for_gumbel_params"                             
#>  [87] "check_for_tlogis"                                    
#>  [88] "tlogis_log_bound"                                    
#>  [89] "tlogis_series_terms"                                 
#>  [90] "tlogis_plan"                                         
#>  [91] "tlogis_is_valid"                                     
#>  [92] "tlogis_n_pos"                                        
#>  [93] "tlogis_n_neg"                                        
#>  [94] "tlogis_plan_applies"                                 
#>  [95] "check_for_tlogis_params"                             
#>  [96] "check_for_analytical_params"                         
#>  [97] "primary_lcdf_vec"                                    
#>  [98] "discretestep_lcdf"                                   
#>  [99] "discretehazard_lcdf"                                 
#> [100] "check_for_cpp_uniform"                               
#> [101] "primarycensored_uniform_lcdf_from_terms"             
#> [102] "primarycensored_gamma_uniform_terms"                 
#> [103] "primarycensored_lognormal_uniform_terms"             
#> [104] "log_weibull_g"                                       
#> [105] "primarycensored_weibull_uniform_terms"               
#> [106] "primarycensored_gengamma_uniform_terms"              
#> [107] "loglogistic_log_tf"                                  
#> [108] "primarycensored_loglogistic_uniform_terms"           
#> [109] "primarycensored_exponential_uniform_terms"           
#> [110] "primarycensored_normal_uniform_terms"                
#> [111] "primarycensored_beta_uniform_terms"                  
#> [112] "primarycensored_inv_gamma_lcdf"                      
#> [113] "primarycensored_invgamma_uniform_terms"              
#> [114] "primarycensored_pareto_uniform_terms"                
#> [115] "primarycensored_uniform_terms"                       
#> [116] "loglogistic_log_error_scale"                         
#> [117] "loglogistic_window_ill_conditioned"                  
#> [118] "primarycensored_loglogistic_lccdf"                   
#> [119] "loglogistic_numeric_ode"                             
#> [120] "loglogistic_numeric_lcdf"                            
#> [121] "primarycensored_uniform_lcdf"                        
#> [122] "primarycensored_loglogistic_uniform_lcdf"            
#> [123] "primarycensored_lognormal_tilt_bump"                 
#> [124] "log_tilt_transform_context"                          
#> [125] "primarycensored_exptilt_form"                        
#> [126] "check_for_tilt_transform_at"                         
#> [127] "primarycensored_moments_from_partial"                
#> [128] "primarycensored_gamma_tilt_moments"                  
#> [129] "primarycensored_stacy_tilt_moments"                  
#> [130] "primarycensored_tilt_moments"                        
#> [131] "check_for_cpp_tilt"                                  
#> [132] "log_tilt_transform_pair_shared"                      
#> [133] "log_tilt_transform_pair"                             
#> [134] "primarycensored_exptilt_terms"                       
#> [135] "primarycensored_tail_diff"                           
#> [136] "primarycensored_exptilt_lcdf_from_terms"             
#> [137] "primarycensored_exptilt_small_window_lcdf_from_terms"
#> [138] "primarycensored_exptilt_small_delay_lcdf_from_terms" 
#> [139] "primarycensored_exptilt_lcdf_shared"                 
#> [140] "primarycensored_exptilt_lcdf"                        
#> [141] "gumbel_series_accepted"                              
#> [142] "primarycensored_gumbel_terms"                        
#> [143] "gumbel_finite_abs"                                   
#> [144] "primarycensored_gumbel_lcdf_from_terms"              
#> [145] "primarycensored_gumbel_lcdf"                         
#> [146] "tlogis_weights"                                      
#> [147] "primarycensored_tlogis_terms"                        
#> [148] "tlogis_terms_diff"                                   
#> [149] "tlogis_weighted_sum"                                 
#> [150] "tlogis_part_before_window"                           
#> [151] "tlogis_part_above_location"                          
#> [152] "tlogis_part_below_location"                          
#> [153] "primarycensored_tlogis_lcdf_from_terms"              
#> [154] "tlogis_is_small_delay"                               
#> [155] "primarycensored_tlogis_small_delay_lcdf"             
#> [156] "primarycensored_tlogis_lcdf"                         
#> [157] "primarycensored_analytical_lcdf_raw"                 
#> [158] "primarycensored_analytical_lcdf"                     
#> [159] "primarycensored_analytical_cdf"                      
#> [160] "primarycensored_cdf"                                 
#> [161] "primarycensored_lcdf"                                
#> [162] "primarycensored_truncation_bounds"                   
#> [163] "primarycensored_log_survival_bound"                  
#> [164] "primarycensored_tail_start"                          
#> [165] "primarycensored_uniform_lccdf_vectorized"            
#> [166] "primarycensored_tail_rule"                           
#> [167] "primarycensored_tail_basis"                          
#> [168] "primarycensored_tail_log_density"                    
#> [169] "primarycensored_tail_uniform_weights"                
#> [170] "primarycensored_tail_tilted_weights"                 
#> [171] "primarycensored_tail_lpmf_vectorized"                
#> [172] "primarycensored_exptilt_lcdf_pair"                   
#> [173] "primarycensored_lpmf"                                

# A function with no dependencies
pcd_stan_function_deps("expgrowth_pdf")
#> [1] "expgrowth_pdf"
```
