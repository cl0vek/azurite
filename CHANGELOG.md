# Changelog

## 0.1.0

First version.

- Elementary functions with C Annex F special cases, measured within 1 ulp
  of the correctly rounded result (2 for `sinh`, `tanh`, `acosh`, `erfc`):
  `exp`, `exp2`, `expm1`, `ln`, `log2`, `log10`, `ln1p`, `log`, `pow`,
  `powi`, `sqrt`, `cbrt`, `hypot`, `sin`, `cos`, `tan` (Payne–Hanek
  reduction for any argument), `sin_cos`, `asin`, `acos`, `atan`, `atan2`,
  `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`.
- Rounding and remainders: `floor`, `ceil`, `trunc`, `round`, `round_even`,
  `fract`, `round_to`, `fmod`, `remainder`.
- Bits and classification: `to_bits`, `from_bits`, `frexp`, `ldexp`,
  `ilogb`, `next_after`, `next_up`, `next_down`, `ulp`, `ulps_between`,
  `to_i64`, `to_i64_saturating`, `is_nan`, `is_finite`, `is_infinite`,
  `is_normal`, `is_subnormal`, `sign_bit`, `abs`, `signum`, `copysign`.
- Constants (`pi`, `tau`, `e`, `ln2`, `phi`, `euler_gamma`, ... and the
  limits of `f64`) and helpers: `to_degrees`, `to_radians`, `clamp`,
  `lerp`, `inverse_lerp`, `square`, `min`, `max`, `approx_eq`,
  `approx_eq_ulps`.
- Special functions: `erf`, `erfc`, `gamma`, `lgamma`, `lgamma_r`,
  `factorial`, `beta`, `ln_beta`, `gamma_p`, `gamma_q`, `beta_inc`.
- Distributions: `normal_pdf`, `normal_cdf`, `normal_inv_cdf`,
  `student_t_cdf`, `student_t_two_tailed`, `chi_squared_cdf`,
  `chi_squared_sf`.
- Statistics, with `MathError` for empty or unsuitable data: `sum`
  (compensated), `mean`, `variance`, `population_variance`, `stddev`,
  `population_stddev`, `geometric_mean`, `harmonic_mean`, `min_of`,
  `max_of`, `range`, `sorted_copy`, `quantile`, `quantile_sorted`,
  `quantiles`, `median` (type 7), `covariance`, `correlation`, `ranks`,
  `spearman`, `linear_regression`, `histogram`, `z_scores`,
  `moving_average`, `exponential_average`, `summary`.
- Streaming statistics: `Running` with `running_new`, `running_add`,
  `running_add_all`, `running_merge` and the `running_*` readers.
- Linear algebra: `Matrix`, `matrix_new`, `matrix_identity`, `matrix_from`,
  `matrix_get`, `matrix_set`, `matrix_transpose`, `matrix_mul`,
  `matrix_mul_vec`, `lu_decompose`, `lu_solve`, `lu_determinant`, `solve`,
  `determinant`, `inverse`, `least_squares` (Householder QR).
- Polynomials (`poly_eval`, `poly_derivative`) and 2-D and 3-D vectors
  (`Vec2`, `Vec3` and the `vec2_*`, `vec3_*` functions).
- Reverse-communication solvers: Brent's method (`brent_*`), bisection
  (`bisect_*`) and adaptive Simpson integration (`integrate_*`).
- Examples: `stats` (descriptive statistics of a file), `mathtable` (a
  function table) and `xcheck` (the cross-check and timing driver).
