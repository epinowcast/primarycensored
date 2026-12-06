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
#>  [4] "check_uniform_terms_params"               
#>  [5] "check_for_uniform_terms"                  
#>  [6] "expgrowth_cdf"                            
#>  [7] "expgrowth_lcdf"                           
#>  [8] "primary_lcdf"                             
#>  [9] "check_for_analytical"                     
#> [10] "primary_lcdf_vec"                         
#> [11] "discretestep_lcdf"                        
#> [12] "hazards_to_pmf"                           
#> [13] "discretehazard_lcdf"                      
#> [14] "check_for_cpp_uniform"                    
#> [15] "primarycensored_uniform_lcdf_from_terms"  
#> [16] "gamma_lcdf_logx"                          
#> [17] "gamma_log_rate"                           
#> [18] "primarycensored_gamma_uniform_terms"      
#> [19] "lognormal_lcdf_underflows"                
#> [20] "primarycensored_lognormal_uniform_terms"  
#> [21] "log_weibull_g"                            
#> [22] "primarycensored_weibull_uniform_terms"    
#> [23] "gengamma_lcdf"                            
#> [24] "primarycensored_gengamma_uniform_terms"   
#> [25] "primarycensored_exponential_uniform_terms"
#> [26] "primarycensored_normal_uniform_terms"     
#> [27] "primarycensored_beta_uniform_terms"       
#> [28] "primarycensored_inv_gamma_lcdf"           
#> [29] "primarycensored_invgamma_uniform_terms"   
#> [30] "primarycensored_pareto_uniform_terms"     
#> [31] "primarycensored_uniform_terms"            
#> [32] "dist_has_positive_support"                
#> [33] "primarycensored_uniform_lcdf"             
#> [34] "primarycensored_analytical_lcdf_raw"      
#> [35] "primarycensored_analytical_lcdf"          
#> [36] "primarycensored_analytical_cdf"           
#> [37] "pstep_lcdf"                               
#> [38] "phazard_lcdf"                             
#> [39] "dist_lcdf"                                
#> [40] "expgrowth_lpdf"                           
#> [41] "primary_lpdf"                             
#> [42] "primarycensored_ode"                      
#> [43] "primarycensored_cdf"                      
#> [44] "primarycensored_lcdf"                     
#> [45] "primarycensored_truncation_bounds"        
#> [46] "primarycensored_lpmf"                     

# A function with no dependencies
pcd_stan_function_deps("expgrowth_pdf")
#> [1] "expgrowth_pdf"
```
