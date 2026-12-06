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
#>  [1] "primarycensored_log_cdf_diff"                        
#>  [2] "primarycensored_log_normalizer"                      
#>  [3] "primarycensored_apply_truncation"                    
#>  [4] "dist_has_positive_support"                           
#>  [5] "pstep_lcdf"                                          
#>  [6] "hazards_to_pmf"                                      
#>  [7] "phazard_lcdf"                                        
#>  [8] "gamma_lcdf_logx"                                     
#>  [9] "gamma_log_rate"                                      
#> [10] "gengamma_lcdf"                                       
#> [11] "lognormal_lcdf_underflows"                           
#> [12] "dist_lcdf"                                           
#> [13] "expgrowth_lpdf"                                      
#> [14] "primary_lpdf"                                        
#> [15] "primarycensored_ode"                                 
#> [16] "primarycensored_numeric_cdf"                         
#> [17] "check_uniform_terms_params"                          
#> [18] "check_for_uniform_terms"                             
#> [19] "expgrowth_cdf"                                       
#> [20] "expgrowth_lcdf"                                      
#> [21] "primary_lcdf"                                        
#> [22] "check_for_analytical"                                
#> [23] "check_for_tilt_transform"                            
#> [24] "check_for_exptilt"                                   
#> [25] "check_for_analytical_params"                         
#> [26] "primary_lcdf_vec"                                    
#> [27] "discretestep_lcdf"                                   
#> [28] "discretehazard_lcdf"                                 
#> [29] "check_for_cpp_uniform"                               
#> [30] "primarycensored_uniform_lcdf_from_terms"             
#> [31] "primarycensored_gamma_uniform_terms"                 
#> [32] "primarycensored_lognormal_uniform_terms"             
#> [33] "log_weibull_g"                                       
#> [34] "primarycensored_weibull_uniform_terms"               
#> [35] "primarycensored_gengamma_uniform_terms"              
#> [36] "primarycensored_exponential_uniform_terms"           
#> [37] "primarycensored_normal_uniform_terms"                
#> [38] "primarycensored_beta_uniform_terms"                  
#> [39] "primarycensored_inv_gamma_lcdf"                      
#> [40] "primarycensored_invgamma_uniform_terms"              
#> [41] "primarycensored_pareto_uniform_terms"                
#> [42] "primarycensored_uniform_terms"                       
#> [43] "primarycensored_uniform_lcdf"                        
#> [44] "primarycensored_gauss_legendre_nodes"                
#> [45] "primarycensored_gauss_legendre_log_weights"          
#> [46] "primarycensored_lognormal_tilt_one_panel"            
#> [47] "primarycensored_lognormal_tilt_panel"                
#> [48] "primarycensored_lognormal_tilt_bump"                 
#> [49] "log_tilt_transform_context"                          
#> [50] "primarycensored_exptilt_form"                        
#> [51] "check_for_tilt_transform_at"                         
#> [52] "primarycensored_log_diff_exp"                        
#> [53] "primarycensored_log_std_normal_cdf"                  
#> [54] "primarycensored_moments_from_partial"                
#> [55] "primarycensored_gamma_tilt_moments"                  
#> [56] "primarycensored_stacy_tilt_moments"                  
#> [57] "primarycensored_tilt_moments"                        
#> [58] "primarycensored_lognormal_tilt_quadrature"           
#> [59] "primarycensored_lognormal_tilt_series"               
#> [60] "primarycensored_lognormal_tilt_pair"                 
#> [61] "check_for_cpp_tilt"                                  
#> [62] "gamma_lcdf_lccdf_logx"                               
#> [63] "primarycensored_stacy_series"                        
#> [64] "primarycensored_tilt_pair"                           
#> [65] "log_tilt_transform_pair_shared"                      
#> [66] "log_tilt_transform_pair"                             
#> [67] "primarycensored_exptilt_terms"                       
#> [68] "primarycensored_tail_diff"                           
#> [69] "primarycensored_exptilt_lcdf_from_terms"             
#> [70] "primarycensored_exptilt_small_window_lcdf_from_terms"
#> [71] "primarycensored_exptilt_small_delay_lcdf_from_terms" 
#> [72] "primarycensored_exptilt_lcdf_shared"                 
#> [73] "primarycensored_exptilt_lcdf"                        
#> [74] "primarycensored_analytical_lcdf_raw"                 
#> [75] "primarycensored_analytical_lcdf"                     
#> [76] "primarycensored_analytical_cdf"                      
#> [77] "primarycensored_cdf"                                 
#> [78] "primarycensored_lcdf"                                
#> [79] "primarycensored_truncation_bounds"                   
#> [80] "primarycensored_exptilt_lcdf_pair"                   
#> [81] "primarycensored_lpmf"                                

# A function with no dependencies
pcd_stan_function_deps("expgrowth_pdf")
#> [1] "expgrowth_pdf"
```
