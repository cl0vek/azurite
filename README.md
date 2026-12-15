# Azurite

`f64` mathematics for Cave, in four parts:

- **Elementary functions.** Exponentials and logarithms, `pow`, roots,
  trigonometric functions with full-range argument reduction, inverse
  trigonometric and hyperbolic functions. Rounding, `fmod` and `remainder`.
  Bit-level helpers and constants. All of these follow the special cases of
  C's Annex F.
- **Special functions.** erf, gamma, beta, the incomplete gamma and beta
  functions, and the normal, Student t and chi-squared distributions.
- **Statistics.** Compensated sums, means, variances, quantiles,
  correlation, regression, histograms, moving averages, and a mergeable
  streaming accumulator.
- **Numerics.** Polynomials, small dense linear algebra (LU, QR least
  squares), 2-D and 3-D vectors, root finding and integration.

The elementary functions are ports of fdlibm and musl. Each one was measured
against correctly rounded values: every one is within 1 ulp, apart from the
hyperbolic functions and `erfc`, which are within 2 (see
[Accuracy](#accuracy)).

## Using it

Depend on the package by its source root in your application's
`quarry.manifest`:

```
entry:src/main.cave
dep:azurite=../azurite/src
```

and build with Quarry:

```sh
quarry build --compiler /path/to/cave --manifest my-app/quarry.manifest
```

Call the functions by their qualified names (`azurite::sin`). If you name a
type in a declaration, import it: `use azurite::MathError` or
`use azurite::Vec3`.

Azurite uses only `std`. It was developed and tested with
`cave 0.1.0-beta.1 (commit d50b35b9f8dd)`. Every function is a plain
function. A few need a value back from you: the root finders and the
integrator use a loop that you drive (see [Root finding and
integration](#root-finding-and-integration)), because Cave has no closures.

## Guide

### Elementary functions

```cave
fn main() -> i32 {
    print(azurite::exp(1.0))                    // 2.7182818284590455 (1 ulp above e)
    print(azurite::ln1p(1.0e-20))               // 1e-20
    print(azurite::sin(1.0e22))                 // -0.8522008497671888
    print(azurite::pow(-8.0, 1.0 / 3.0))        // nan
    print(azurite::cbrt(-8.0))                  // -2.0
    print(azurite::pow(-2.0, 3.0))              // -8.0
    print(azurite::hypot(3.0e200, 4.0e200))     // 4.9999999999999995e+200
    print(azurite::atan2(0.0, -1.0))            // 3.141592653589793
    print(azurite::round_to(2.675, 2))          // 2.68
    print(azurite::fmod(-7.5, 2.0))             // -1.5
    print(azurite::remainder(7.5, 2.0))         // -0.5
    print(azurite::approx_eq(0.1 + 0.2, 0.3, 1.0e-12, 0.0))   // true
    print(azurite::next_up(1.0) - 1.0 == azurite::epsilon())   // true
    let f = azurite::frexp(48.0)
    print(f.mantissa)                           // 0.75
    print(f.exponent)                           // 6
    return 0
}
```

The functions never trap and never return an error. Outside a function's
domain the result is what C99 Annex F prescribes:

- NaN for `ln(-1)`, `asin(2)` and `pow(-8, 1/3)`;
- negative infinity for `ln(0)`;
- `pow(x, 0) = 1` even for a NaN `x`;
- `pow(-1, ±inf) = 1`;
- `atan2(±0, -0) = ±pi`.

The tests check these special-case tables against glibc entry by entry.

A few points on individual functions:

- `sin`, `cos` and `tan` reduce any argument exactly (Payne–Hanek), so
  `sin(1e22)` is right.
- `sin_cos` returns both values with one reduction.
- `hypot` neither overflows nor underflows in between.
- `round_to(x, d)` is the usual `round(x * 10^d) / 10^d`. It rounds 2.675 to
  2.68 even though the double is 2.67499999…; it is meant for display, not
  for exact decimal rounding.
- `to_i64` returns `None` rather than trapping where Cave's `as` would.

### Statistics

```cave
use azurite::MathError

fn main() -> i32 {
    // the functions take a slice of a growable sequence, `&[f64]`
    let data = [2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0]
    var xs: [f64] = seq_new()
    for v in &data {
        push(xs, *v)
    }
    match azurite::mean(&xs) {
        Ok(m) => { print(m) }                   // 5.0
        Err(e) => { return 1 }
    }
    match azurite::population_stddev(&xs) {
        Ok(s) => { print(s) }                   // 2.0
        Err(e) => { return 1 }
    }
    match azurite::quantile(&xs, 0.9) {
        Ok(q) => { print(q) }                   // 7.6
        Err(e) => { return 1 }
    }
    match azurite::summary(&xs) {
        Ok(s) => {
            print(s.count)                      // 8
            print(s.median)                     // 4.5
            print(s.q3)                         // 5.5
        }
        Err(e) => { return 1 }
    }

    let none: [f64] = seq_new()
    match azurite::variance(&none) {
        Ok(v) => { print(v) }
        Err(e) => {
            let t = azurite::error_text(e)
            print(&t)                           // empty input
        }
    }
    return 0
}
```

A function that needs data returns `Result<_, MathError>`:

- `Err(Empty)` for no values;
- `Err(TooFew)` when a sample variance gets one value;
- `Err(LengthMismatch)` for paired data of different lengths;
- `Err(Singular)` when a correlation or regression meets constant data.

A NaN in the data is not an error: it makes the result NaN.

Sums are compensated (Neumaier). The variance is computed in two passes,
with a correction for the rounding of the mean. It is scaled when the
deviations are large, so `variance` and `stddev` keep full precision at a
1e9 offset (NIST's NumAcc4 data) and do not overflow until the true result
does.

Quantiles use linear interpolation between order statistics. This is
Hyndman and Fan's type 7, the default of R, NumPy and Excel. `median` is
the 0.5 quantile. `quantile` sorts a copy on each call; for several
quantiles of the same data, call `sorted_copy` once and then
`quantile_sorted`.

```cave
fn main() -> i32 {
    let data = [2.1, 3.9, 6.2, 7.8, 10.1]
    var x: [f64] = seq_new()
    var y: [f64] = seq_new()
    for v in &data {
        push(x, (len(x) + 1) as f64)
        push(y, *v)
    }
    match azurite::linear_regression(&x, &y) {
        Ok(fit) => {
            print(fit.slope)                    // 1.9899999999999998
            print(fit.intercept)                // 0.0500000000000016
            print(fit.r_squared)                // 0.997305328900977
        }
        Err(e) => { return 1 }
    }
    match azurite::spearman(&x, &y) {
        Ok(r) => { print(r) }                   // 1.0
        Err(e) => { return 1 }
    }

    // Welford accumulators: add values one at a time, merge partial results
    var a = azurite::running_new()
    var b = azurite::running_new()
    azurite::running_add_all(&mut a, &x)
    azurite::running_add_all(&mut b, &y)
    azurite::running_merge(&mut a, &b)
    print(a.count)                              // 10
    match azurite::running_mean(&a) {
        Ok(m) => { print(m) }                   // 4.51
        Err(e) => { return 1 }
    }
    match azurite::running_max(&a) {
        Ok(m) => { print(m) }                   // 10.1
        Err(e) => { return 1 }
    }
    return 0
}
```

The slope is 1.9899999999999998 rather than 1.99 because the data are
decimal fractions that are not exact in binary. The exact slope of the
doubles given rounds to that value.

### Distributions and special functions

```cave
fn main() -> i32 {
    print(azurite::normal_cdf(1.96))                    // 0.9750021048517795
    print(azurite::normal_cdf(-30.0))                   // 4.906713927148187e-198
    print(azurite::normal_inv_cdf(0.975))               // 1.9599639845400536
    // two-sided p-value of t = 2.5 with 12 degrees of freedom
    print(azurite::student_t_two_tailed(2.5, 12.0))     // 0.02791539957132517
    print(azurite::chi_squared_sf(18.3, 10.0))          // 0.05010906141146251
    print(azurite::gamma(5.5))                          // 52.34277778455353
    print(azurite::lgamma(1000.0))                      // 5905.220423209181
    print(azurite::erfc(10.0))                          // 2.088487583762545e-45
    print(azurite::beta_inc(2.0, 3.0, 0.4))             // 0.5247999999999998
    return 0
}
```

Upper tails have their own functions so that small probabilities keep their
relative accuracy instead of cancelling against 1:

- `chi_squared_sf`, `gamma_q`, `student_t_two_tailed`;
- `normal_cdf(-x)` for the upper normal tail.

Parameters outside the domain give NaN, as for the elementary functions.
Examples are `df <= 0`, `x` outside 0..1 in `beta_inc`, and `p` outside
0..1 in `normal_inv_cdf`.

### Linear algebra

```cave
use azurite::MathError

fn main() -> i32 {
    // 2x + y = 5, x + 3y = 10
    var vals: [f64] = seq_new()
    push(vals, 2.0)
    push(vals, 1.0)
    push(vals, 1.0)
    push(vals, 3.0)
    var rhs: [f64] = seq_new()
    push(rhs, 5.0)
    push(rhs, 10.0)
    match azurite::matrix_from(2, 2, &vals) {
        Ok(a) => {
            match azurite::solve(&a, &rhs) {
                Ok(x) => {
                    print(x[0])                 // 1.0
                    print(x[1])                 // 3.0
                }
                Err(e) => { return 1 }
            }
            match azurite::determinant(&a) {
                Ok(d) => { print(d) }           // 5.0
                Err(e) => { return 1 }
            }
        }
        Err(e) => { return 1 }
    }

    // a singular matrix is an error, not a division by zero
    var flat: [f64] = seq_new()
    push(flat, 1.0)
    push(flat, 2.0)
    push(flat, 2.0)
    push(flat, 4.0)
    match azurite::matrix_from(2, 2, &flat) {
        Ok(s) => {
            match azurite::solve(&s, &rhs) {
                Ok(x) => { print(x[0]) }
                Err(e) => {
                    let t = azurite::error_text(e)
                    print(&t)                   // singular matrix or constant data
                }
            }
        }
        Err(e) => { return 1 }
    }

    // least squares: the line through (0, 1), (1, 3), (2, 4), (3, 4)
    var rows: [f64] = seq_new()
    var ys: [f64] = seq_new()
    for i in 0..4 {
        push(rows, 1.0)
        push(rows, i as f64)
    }
    push(ys, 1.0)
    push(ys, 3.0)
    push(ys, 4.0)
    push(ys, 4.0)
    match azurite::matrix_from(4, 2, &rows) {
        Ok(a) => {
            match azurite::least_squares(&a, &ys) {
                Ok(c) => {
                    print(c[0])                 // 1.5 (intercept)
                    print(c[1])                 // 1.0 (slope)
                }
                Err(e) => { return 1 }
            }
        }
        Err(e) => { return 1 }
    }
    return 0
}
```

`Matrix` is row-major: `data[i * cols + j]`. `matrix_get` and `matrix_set`
are bounds-checked (NaN and `false` outside).

`solve`, `inverse` and `lu_decompose` use partial pivoting. They return
`Err(Singular)` when a pivot is at most `n * 2^-52` times the largest
element. To solve several right-hand sides, factor once with `lu_decompose`
and then call `lu_solve`.

`least_squares` uses Householder QR. It works on overdetermined systems and
is far better conditioned than the normal equations. A rank-deficient
matrix gives `Err(Singular)`.

### Root finding and integration

```cave
fn main() -> i32 {
    // The root of cos(x) = x. The solver asks for points; the caller
    // evaluates the function and feeds the value back.
    var s = azurite::brent_new(0.0, 1.0, 0.0, 100)
    while !azurite::brent_done(&s) {
        let x = azurite::brent_point(&s)
        azurite::brent_feed(&mut s, azurite::cos(x) - x)
    }
    match azurite::brent_result(&s) {
        Ok(root) => { print(root) }             // 0.7390851332151606
        Err(e) => { return 1 }
    }
    print(azurite::brent_evaluations(&s))       // 9

    // The integral of exp(-x^2) over [0, 2], to 1e-12.
    var q = azurite::integrate_new(0.0, 2.0, 1.0e-12, 100000)
    while !azurite::integrate_done(&q) {
        let x = azurite::integrate_point(&q)
        azurite::integrate_feed(&mut q, azurite::exp(0.0 - x * x))
    }
    match azurite::integrate_result(&q) {
        Ok(v) => { print(v) }                   // 0.8820813907624216
        Err(e) => { return 1 }
    }
    print(azurite::sqrt(azurite::pi()) / 2.0 * azurite::erf(2.0))   // 0.8820813907624215
    return 0
}
```

Cave has no closures or function pointers, so each solver is a state
machine: ask it for a point, compute f there in your own code, and feed the
value back until it is done. Your function can read any data you have and
may itself fail; just stop the loop.

The solvers are:

- `brent_*`, Brent's zeroin: bisection safeguarding secant and inverse
  quadratic steps, with the result within `tol` plus 4 ulp;
- `bisect_*`, plain bisection to the last bit;
- `integrate_*`, adaptive Simpson with an evaluation budget.

Their errors:

- `Err(NoBracket)` when f has the same sign at both ends;
- `Err(NotFinite)` when you feed a NaN or an infinity;
- `Err(NotConverged)` when the budget runs out. For the integrator,
  `integrate_estimate` still holds the partial sum.

### Vectors and polynomials

```cave
use azurite::Vec2
use azurite::Vec3

fn main() -> i32 {
    let a = azurite::vec2(3.0, 4.0)
    print(azurite::vec2_length(a))                          // 5.0
    let r = azurite::vec2_rotate(a, azurite::half_pi())
    print(r.x)                                              // -4.0
    print(r.y)                                              // 3.0000000000000004
    let x = azurite::vec3(1.0, 0.0, 0.0)
    let y = azurite::vec3(0.0, 1.0, 0.0)
    let z = azurite::vec3_cross(x, y)
    print(z.z)                                              // 1.0
    print(azurite::to_degrees(azurite::vec3_angle_between(x, y)))   // 90.0
    match azurite::vec3_normalize(azurite::vec3(0.0, 0.0, 0.0)) {
        Some(n) => { print(n.x) }
        None => { print("zero vector") }                    // zero vector
    }
    // polynomials, constant term first: 1 - 3x + 2x^2
    let p = [1.0, -3.0, 2.0]
    var c: [f64] = seq_new()
    for v in &p {
        push(c, *v)
    }
    print(azurite::poly_eval(&c, 2.0))                      // 3.0
    let d = azurite::poly_derivative(&c)
    print(azurite::poly_eval(&d, 2.0))                      // 5.0
    return 0
}
```

The vectors are small copyable structs. Lengths use `hypot`, so they
neither overflow nor underflow, and the angle between two vectors uses
`atan2` of the cross and dot products, which is accurate near 0 and pi.

## API

Types:

| Type | Variants or fields |
|---|---|
| `enum MathError` | `Empty`, `TooFew`, `LengthMismatch`, `InvalidArgument`, `Singular`, `NoBracket`, `NotFinite`, `NotConverged` |
| `struct Frexp` | `mantissa: f64`, `exponent: i32` |
| `struct SinCos` | `sin: f64`, `cos: f64` |
| `struct LGamma` | `value: f64`, `sign: i32` |
| `struct Running` | `count: i64`, `mean`, `m2`, `min`, `max` (all `f64`) |
| `struct LinearFit` | `slope`, `intercept`, `r_squared` |
| `struct Histogram` | `lo`, `hi`, `counts: [i64]`, `below: i64`, `above: i64`, `nan: i64` |
| `struct Summary` | `count: i64`, `mean`, `stddev`, `min`, `q1`, `median`, `q3`, `max` |
| `struct Matrix` | `rows: i32`, `cols: i32`, `data: [f64]` (row-major) |
| `struct Lu` | an LU factorization from `lu_decompose` |
| `struct Vec2`, `struct Vec3` | `x`, `y` (and `z`) |
| `struct Brent`, `struct Bisect`, `struct Integrator` | solver state; use the functions |

Functions (`x`, `y`, `a`, `b` are `f64` unless shown):

| Function | What it does |
|---|---|
| `error_text(e) -> str` | A short English description of a `MathError`. |
| `pi`, `tau`, `half_pi`, `quarter_pi`, `e`, `sqrt2`, `inv_sqrt2`, `sqrt3`, `ln2`, `ln10`, `log2_e`, `log10_e`, `phi`, `euler_gamma`, `sqrt_tau` | Constants, correctly rounded. |
| `infinity`, `nan`, `epsilon`, `max_f64`, `min_positive`, `min_subnormal` | Limits of `f64`. |
| `is_nan`, `is_finite`, `is_infinite`, `is_normal`, `is_subnormal`, `sign_bit` | Classification. |
| `abs`, `signum`, `copysign(x, y)` | Sign handling (zeros keep their sign). |
| `frexp(x) -> Frexp`, `ldexp(x, n: i32)`, `ilogb(x) -> Option<i32>` | Split into or build from mantissa and exponent; `ldexp` rounds once, also into subnormals. |
| `to_bits(x) -> i64`, `from_bits(i64)` | The IEEE 754 bit pattern. |
| `next_after(x, y)`, `next_up`, `next_down`, `ulp` | Neighbouring doubles; the spacing at `x`. |
| `ulps_between(a, b) -> Option<i64>` | How many doubles apart two values are. |
| `to_i64(x) -> Option<i64>`, `to_i64_saturating(x) -> i64` | Truncating conversion without a trap. |
| `floor`, `ceil`, `trunc`, `round`, `round_even`, `fract` | Rounding to whole numbers (exact). |
| `round_to(x, digits: i32)` | Round to decimal places, for display. |
| `fmod(x, y)`, `remainder(x, y)` | C's `fmod` and IEEE `remainder` (exact). |
| `to_degrees`, `to_radians`, `clamp(x, lo, hi)`, `lerp(a, b, t)`, `inverse_lerp(a, b, x)`, `square`, `min`, `max` | Small helpers; `min` and `max` ignore a NaN. |
| `approx_eq(a, b, rel_tol, abs_tol)`, `approx_eq_ulps(a, b, max_ulps: i64)` | Closeness tests (`math.isclose` rule; ulp distance). |
| `exp`, `exp2`, `expm1`, `ln`, `log2`, `log10`, `ln1p`, `log(x, base)` | Exponentials and logarithms. |
| `pow(x, y)`, `powi(x, n: i32)`, `sqrt`, `cbrt`, `hypot(x, y)` | Powers and roots. |
| `sin`, `cos`, `tan`, `sin_cos(x) -> SinCos` | Trigonometric functions, any argument. |
| `asin`, `acos`, `atan`, `atan2(y, x)` | Inverse trigonometric functions. |
| `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh` | Hyperbolic functions and their inverses. |
| `erf`, `erfc` | Error function and its complement. |
| `gamma`, `lgamma`, `lgamma_r(x) -> LGamma`, `factorial(n: i32)` | The gamma function, ln\|gamma\| with its sign, n! as `f64`. |
| `beta(a, b)`, `ln_beta(a, b)` | The beta function and its logarithm. |
| `gamma_p(a, x)`, `gamma_q(a, x)` | Regularized incomplete gamma functions (lower and upper). |
| `beta_inc(a, b, x)` | Regularized incomplete beta function I_x(a, b). |
| `normal_pdf`, `normal_cdf`, `normal_inv_cdf(p)` | The standard normal distribution. |
| `student_t_cdf(t, df)`, `student_t_two_tailed(t, df)` | Student's t: CDF and two-sided p-value P(\|T\| > \|t\|). |
| `chi_squared_cdf(x, df)`, `chi_squared_sf(x, df)` | Chi-squared: CDF and upper tail. |
| `sum(xs) -> f64` | Compensated sum. |
| `mean`, `variance`, `population_variance`, `stddev`, `population_stddev`, `geometric_mean`, `harmonic_mean` | `(xs: &[f64]) -> Result<f64, MathError>`; `variance` and `stddev` are the sample (n - 1) forms. |
| `min_of`, `max_of`, `range` | Extremes; NaN if the data hold one. |
| `sorted_copy(xs) -> [f64]` | Ascending copy, NaNs last. |
| `quantile(xs, q)`, `quantile_sorted(sorted, q)`, `quantiles(xs, qs) -> Result<[f64], _>`, `median(xs)` | Type 7 quantiles. |
| `covariance(xs, ys)`, `correlation(xs, ys)`, `spearman(xs, ys)`, `ranks(xs) -> [f64]` | Sample covariance, Pearson and Spearman correlation, ranks with ties averaged. |
| `linear_regression(xs, ys) -> Result<LinearFit, _>` | Least-squares line. |
| `histogram(xs, lo, hi, bins: i32) -> Result<Histogram, _>` | Equal-width bins; values outside and NaNs counted apart. |
| `z_scores(xs)`, `moving_average(xs, window: i32)`, `exponential_average(xs, alpha)` | `-> Result<[f64], MathError>`. |
| `summary(xs) -> Result<Summary, _>` | Count, mean, sd and the five-number summary in one sort. |
| `running_new() -> Running`, `running_add(&mut r, x)`, `running_add_all(&mut r, xs)`, `running_merge(&mut r, &other)` | Streaming accumulator (Welford; Chan et al. for merging). |
| `running_mean`, `running_variance`, `running_population_variance`, `running_stddev`, `running_min`, `running_max` | `(&Running) -> Result<f64, MathError>`. |
| `poly_eval(coeffs, x)`, `poly_derivative(coeffs) -> [f64]` | Horner evaluation, constant term first. |
| `matrix_new(rows, cols)`, `matrix_identity(n)`, `matrix_from(rows, cols, values)` | `-> Result<Matrix, MathError>`. |
| `matrix_get(&m, i, j) -> f64`, `matrix_set(&mut m, i, j, v) -> bool`, `matrix_transpose(&m) -> Matrix` | Element access, transpose. |
| `matrix_mul(&a, &b) -> Result<Matrix, _>`, `matrix_mul_vec(&a, x) -> Result<[f64], _>` | Products. |
| `lu_decompose(&a) -> Result<Lu, _>`, `lu_solve(&f, b) -> Result<[f64], _>`, `lu_determinant(&f) -> f64` | LU with partial pivoting. |
| `solve(&a, b) -> Result<[f64], _>`, `determinant(&a) -> Result<f64, _>`, `inverse(&a) -> Result<Matrix, _>` | Square systems. |
| `least_squares(&a, b) -> Result<[f64], _>` | Overdetermined systems by Householder QR. |
| `vec2(x, y)`, `vec2_add`, `vec2_sub`, `vec2_scale(a, k)`, `vec2_dot`, `vec2_cross -> f64`, `vec2_length`, `vec2_distance`, `vec2_normalize -> Option<Vec2>`, `vec2_angle`, `vec2_angle_between`, `vec2_rotate(a, angle)` | 2-D vectors. |
| `vec3(x, y, z)`, `vec3_add`, `vec3_sub`, `vec3_scale`, `vec3_dot`, `vec3_cross -> Vec3`, `vec3_length`, `vec3_distance`, `vec3_normalize -> Option<Vec3>`, `vec3_angle_between` | 3-D vectors. |
| `brent_new(a, b, tol, max_iter: i32)`, `brent_done`, `brent_point`, `brent_feed`, `brent_result -> Result<f64, _>`, `brent_evaluations` | Brent's root finder (reverse communication). |
| `bisect_new(a, b, tol, max_iter: i32)`, `bisect_done`, `bisect_point`, `bisect_feed`, `bisect_result` | Bisection. |
| `integrate_new(a, b, tol, max_evals: i32)`, `integrate_done`, `integrate_point`, `integrate_feed`, `integrate_result`, `integrate_estimate`, `integrate_evaluations` | Adaptive Simpson integration. |

Each function's doc comment in `src/azurite.cave` gives its exact domain,
special cases and errors.

## Accuracy

### Elementary and special functions

Each function was cross-checked out of process. The `xcheck` example reads
arguments as raw doubles and writes results as raw doubles. A Python script
compared the bits with three references:

- glibc 2.43's libm, called through `ctypes`, on about 1,000,000 inputs per
  function;
- Python 3.14's `math`, on the same inputs where it has the function and
  does not raise;
- correctly rounded values from Python's `decimal` module at 70 to 110
  digits, on a random 30,000 of those inputs plus all the hand-picked
  special values.

The inputs mix several kinds of value:

- random bit patterns, which include NaNs, infinities and subnormals;
- uniform samples over the useful range;
- log-uniform magnitudes;
- values within a few ulp of the function's breakpoints and of the
  overflow and underflow thresholds;
- multiples of pi/2 up to 2^52 for the trigonometric functions;
- a table of 174 special values crossed with itself for the two-argument
  functions.

Distance is counted in ulps of the result. A NaN must meet a NaN, and a
zero must meet a zero of the same sign. The "bad" count (a NaN, infinity or
sign mismatch) was 0 for every function against every reference.

| Function | Inputs | Max ulp vs correctly rounded | Share correctly rounded (of the 30,000) | Max ulp vs glibc |
|---|---|---|---|---|
| `exp` | 1,000,174 | 1 | 93.9% | 1 |
| `expm1` | 1,000,174 | 1 | 95.6% | 1 |
| `exp2` | 1,033,507 | 1 | 92.2% | 1 |
| `ln` | 1,000,174 | 1 | 97.4% | 1 |
| `ln1p` | 1,000,174 | 1 | 97.6% | 1 |
| `log2` | 1,000,174 | 1 | 95.6% | 1 |
| `log10` | 1,000,174 | 1 | 95.0% | 2 |
| `pow` | 1,105,276 | 1 | 93.5% | 1 |
| `cbrt` | 1,000,174 | 1 | 91.7% | 3 (glibc's error) |
| `hypot` | 1,030,276 | 1 | 90.4% | 1 |
| `sin` | 975,185 | 1 | 97.6% | 1 |
| `cos` | 975,185 | 1 | 97.6% | 8 (glibc's error) |
| `tan` | 975,185 | 1 | 97.3% | 14 (glibc's error) |
| `asin` | 1,000,174 | 1 | 96.5% | 1 |
| `acos` | 1,000,174 | 1 | 96.2% | 1 |
| `atan` | 1,000,174 | 1 | 96.9% | 1 |
| `atan2` | 1,030,276 | 1 | 79.4% | 1 |
| `sinh` | 1,000,174 | 2 | 89.2% | 2 |
| `cosh` | 1,000,174 | 1 | 92.1% | 2 |
| `tanh` | 1,000,174 | 2 | 95.0% | 3 |
| `asinh` | 1,000,174 | 1 | 90.6% | 1 |
| `acosh` | 1,000,174 | 2 | 84.6% | 2 |
| `atanh` | 1,000,174 | 1 | 91.2% | 2 |
| `erf` | 1,000,174 | 1 | 95.0% | 1 |
| `erfc` | 1,050,174 | 2 | 77.8% | 3 |
| `gamma` | 1,000,174 | 7 | 48.4% | 9 |
| `lgamma` | 1,000,174 | 93 (near its zeros; see below) | 75.6% | 9562 (glibc's error) |
| `normal_cdf` | 1,000,174 | 3 | 75.3% | — |
| `normal_pdf` | 1,000,174 | 3 | 63.1% | — |
| `normal_inv_cdf` | 1,000,174 | 6 | 36.3% | — |

The glibc disagreements marked as glibc's error were settled by the
correctly rounded reference:

- glibc's `cbrt` is up to 3 ulp off; for example `cbrt(-27)` is
  `-3.0000000000000004`.
- Its `cos` and `tan` are 8 and 14 ulp off at `6381956970095103 * 2^797`,
  the classic hard case for argument reduction.
- Its `lgamma` loses thousands of ulp near the zeros on the negative axis.

There, azurite's results are within 1 ulp (`lgamma` within 93: see
[Behaviour and limits](#behaviour-and-limits)). Against Python's `math`,
`gamma` is 12 ulp apart and `lgamma` disagrees by up to 2.5 in value. That
is Python's own `lgamma` losing accuracy near 1 and 2; the correctly
rounded reference agrees with azurite.

`normal_inv_cdf` (AS 241) was also compared with Python's
`statistics.NormalDist.inv_cdf`, which implements the same algorithm. They
agree to 6 ulp.

The following were exact on every input, compared with glibc or Python:

- `floor`, `ceil`, `trunc`, `round`, `round_even`, `fract`, `sqrt`;
- `fmod`, `remainder`, `copysign`, `next_after`, `ldexp`;
- `frexp`, `ilogb`, `next_up`, `ulp`, `to_bits`/`from_bits`.

Each ran on 1,000,174 to 1,030,276 inputs.

The incomplete gamma and beta functions and the distributions built on them
were compared with 60-digit `decimal` references on 30,000 random
parameters each. The worst relative errors:

| Function | Parameters | Max relative error |
|---|---|---|
| `gamma_p` | a from 0.001 to 10,000, x/a from 0.05 to 3 | 5.1e-13 |
| `gamma_q` | same | 4.7e-13 |
| `chi_squared_sf` | df from 0.2 to 1000, x/df from 0.05 to 4 | 2.4e-13 |
| `student_t_two_tailed` | df from 0.5 to 1000, \|t\| from 0.001 to 1000 | 1.8e-13 |
| `beta_inc` | a, b from 0.05 to 1000, x in 0..1 | 2.5e-13 |

The error grows slowly with the size of the parameters. These are the
measured maxima, not a bound. Below about 100, the errors are under 1e-14.

### Statistics and linear algebra

`xstats` (in `_crosscheck/azurite/`) ran 3,000 data sets of 2 to 5,000
values each. The data were of six kinds:

- normal;
- normal plus 1e9;
- Cauchy;
- small integers with many ties;
- mixed magnitudes from 1e-30 to 1e30;
- uniform.

It compared the results with exact rational values. Maximum error, in ulps
of the result:

| Function | Max error |
|---|---|
| `sum` | 0 ulp (correctly rounded) |
| `mean` | 1 ulp |
| `variance`, `population_variance` | 3 ulp |
| `stddev` | 2 ulp |
| `median`, `quantile` (0.9) | 0 to 1 ulp |
| `quantile` (0.1) | 7 ulp |

The 7 ulp for the 0.1 quantile is the interpolation between two neighbours
of very different magnitude.

For `covariance`, `correlation`, `spearman`, `slope`, `intercept` and
`r_squared`, the error was at most 4.3e-16. It is measured relative to the
natural scale of each result, for example sd(x)·sd(y) for the covariance.

The linear algebra check used 3,000 random systems with 1 to 12 unknowns.
A seventh of them had condition number 1e8, and a third were
least-squares problems with up to 31 rows. NumPy (LAPACK) was the
reference:

- `solve` and the first row of `inverse` were within 0.82 × condition
  number × 2^-52 (relative norm of the difference);
- `determinant` was within 1.24 × n × condition number × 2^-52;
- the residual of `least_squares` exceeded NumPy's `lstsq` residual by at
  most 0.8 × 2^-52 × (|A| |x| + |b|). That is, it was as good as LAPACK's
  to rounding.

## Speed

These are nanoseconds per call on the development machine. They were
measured from a binary built with `cave build --release`: each function ran
100,000 typical arguments 20 times, minus the same loop calling nothing,
and the best of 5 runs was taken.

| Function | ns | Function | ns | Function | ns |
|---|---|---|---|---|---|
| `exp` | 21 | `sin`, `cos`, `tan` (\|x\| < 10) | 20–22 | `erf`, `erfc` | 28–31 |
| `expm1` | 12 | `sin` (\|x\| up to 1e300) | 138 | `gamma` | 150 |
| `exp2` | 30 | `asin`, `acos` | 108–109 | `lgamma` | 33 |
| `ln` | 52 | `atan` | 14 | `normal_cdf`, `normal_pdf` | 34–35 |
| `ln1p` | 12 | `atan2` | 24 | `normal_inv_cdf` | 60 |
| `log2` | 51 | `sinh`, `cosh`, `tanh` | 19–21 | `beta` | 419 |
| `log10` | 66 | `asinh`, `acosh` | 283–309 | `gamma_p`, `gamma_q` | 346 |
| `pow` | 94 | `atanh` | 34 | `beta_inc` | 465 |
| `cbrt` | 16 | `floor` | 4 | `student_t_cdf` | 511 |
| `sqrt` | 202 | `round` | 15 | `chi_squared_cdf` | 249 |
| `hypot` | 247 | `fmod`, `remainder` | 103–118 | | |

`sqrt` is Cave's `std::sqrt`, which in this compiler version is a
correctly rounded integer square root in software, not a hardware
instruction. It accounts for most of the time of `hypot`, `asin`, `acos`,
`asinh` and `acosh`. These will speed up without change when the compiler
emits the instruction. The statistics and linear algebra functions are
O(n) (O(n log n) for quantiles, ranks and `summary`) and O(n^3)
respectively.

## Behaviour and limits

- **NaN.** Azurite does not distinguish NaN payloads or the signs of NaNs:
  a NaN result is a quiet NaN.
- **Exceptions.** Floating-point exception flags (inexact, overflow, ...)
  are not raised or tested.
- **gamma** is within 7 ulp (musl's Lanczos approximation). `lgamma` is
  within 2 ulp for 99.8% of the sampled arguments. The rest are on the
  negative axis, where ln|gamma| passes through 0 between the poles. Near
  those zeros the relative error grows: the worst seen was 93 ulp, at
  -2.4566, next to the zero at -2.4570. The absolute error stays near
  1e-16. `lgamma_r` returns the sign separately.
- **Incomplete beta with very unequal parameters.** When one parameter is
  much larger than the other (b/a beyond about 1e4), `beta_inc` and the
  Student t functions lose relative accuracy roughly in proportion to b·ε.
  The relative error is about 1e-14 for t with df = 1000, 4e-12 at
  df = 1e5, and 5e-8 at df = 1e9. For such df, the normal distribution is
  the better tool anyway.
- **Incomplete gamma** uses a series or Legendre's continued fraction with
  a prefactor that avoids overflow and cancellation. For a = 1e6 the
  relative error is about 1e-14.
- **normal_inv_cdf** is Wichura's AS 241. It is accurate to a few ulp, not
  correctly rounded.
- **Statistics with NaN.** Any NaN makes the result NaN (quantiles sort
  NaNs last, so `quantile` returns NaN), except `ranks`, which gives the
  NaN the rank NaN, and `histogram`, which counts it in `nan`. A `Running`
  accumulator that has seen a NaN reports NaN for the mean and variance.
- **Overflow in statistics.** `sum` and `mean` handle sums beyond the
  `f64` range when the mean is representable (the mean of
  `[1e308, 1e308, -1e308]` is right). `variance` is infinite only when the
  true variance is; `stddev` stays finite whenever the true standard
  deviation is.
- **Matrices** are dense and stored as one `[f64]`. The algorithms are
  textbook O(n^3) without blocking; they suit systems of up to a few
  hundred unknowns. `determinant` is exactly 0 only when elimination meets
  an exactly zero column. A nearly singular matrix gets a tiny determinant,
  not an error. `solve` and `inverse` return `Err(Singular)` below the
  pivot threshold.
- **Solvers** need a sign change for root finding: no derivative-based
  method, no complex roots, no polynomial root finder. The integrator is
  adaptive Simpson on a finite interval. It handles smooth integrands and
  mild endpoint behaviour; it does not handle singularities or infinite
  intervals (substitute a variable first).
- **No complex numbers, big floats or SIMD.** Everything is scalar `f64`.

## The examples

`examples/stats` prints descriptive statistics of the numbers in a file
(white-space, comma or semicolon separated; `-` reads standard input):

```sh
quarry build --compiler /path/to/cave --manifest examples/stats/quarry.manifest
printf '3 1 4 1 5 9 2 6 5 3 5\n' | ./examples/stats/quarry-out -
```

```
count     11
sum       44.0
mean      4.0
stddev    2.3664319132398464
min       1.0
p5        1.0
q1        2.5
median    4.0
q3        5.0
p95       7.5
max       9.0
  1.000  ########################### 2
  1.800  ############## 1
  2.600  ########################### 2
  3.400  ############## 1
  4.200   0
  5.000  ######################################## 3
  5.800  ############## 1
  6.600   0
  7.400   0
  8.200  ############## 1
```

The figures agree with Python's `statistics.stdev`, `numpy.quantile` and
`numpy.histogram` on the same data. Each histogram row starts at its bin's
lower edge; a value on an inner edge counts in the bin above it.

`examples/mathtable` prints a table of elementary and special functions:

```sh
quarry build --compiler /path/to/cave --manifest examples/mathtable/quarry.manifest
./examples/mathtable/quarry-out 0 2 4
```

```
               x             sin             cos             tan             exp              ln            sqrt            cbrt           gamma             erf      normal_cdf
     0.000000000     0.000000000     1.000000000     0.000000000     1.000000000            -inf     0.000000000     0.000000000             inf     0.000000000     0.500000000
     0.500000000     0.479425539     0.877582562     0.546302490     1.648721271    -0.693147181     0.707106781     0.793700526     1.772453851     0.520499878     0.691462461
     1.000000000     0.841470985     0.540302306     1.557407725     2.718281828     0.000000000     1.000000000     1.000000000     1.000000000     0.842700793     0.841344746
     1.500000000     0.997494987     0.070737202    14.101419947     4.481689070     0.405465108     1.224744871     1.144714243     0.886226925     0.966105146     0.933192799
     2.000000000     0.909297427    -0.416146837    -2.185039863     7.389056099     0.693147181     1.414213562     1.259921050     1.000000000     0.995322265     0.977249868
```

`examples/xcheck` is the cross-check and timing driver. It reads arguments
as raw doubles and writes raw results (see its header comment).

## Tests

```sh
cave test tests/azurite_test.cave --dep azurite=src
```

There are 256 tests:

- Annex F special-case tables for every elementary function, and the full
  C `pow`, `atan2`, `hypot`, `fmod` and `remainder` tables, checked against
  glibc (or against the correctly rounded value where glibc is wrong);
- vectors of random arguments for each function, with expected values from
  the `decimal` reference and tolerances equal to the measured maximum;
- identities (sin² + cos², erf + erfc, tan(x) tan(pi/2 - x), the gamma
  reflection formula, hyperbolic identities, round trips through exp and
  ln);
- the NIST StRD NumAcc1–4 data sets for the statistics;
- Anscombe's quartet;
- Hilbert matrices;
- random systems checked by their residuals;
- root finding on polynomials and step functions;
- integration of polynomials, sin, a Gaussian, sqrt (singular derivative at
  an end) and Runge's function;
- every error variant.

## License

MIT or Apache-2.0, at your option.
