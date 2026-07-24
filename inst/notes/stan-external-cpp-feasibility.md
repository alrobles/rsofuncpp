# Stan / cmdstanr integration with `rsofuncpp` C++17 headers

## Scope

Investigate whether `cmdstan` / `cmdstanr` can call the existing C++17 model
headers in `src/biomee.h`, `src/biomee_*.cpp`, `src/pmodel.hpp` and
`src/pmodel_bysite.cpp` so that the likelihood used by `cost_likelihood_*()`
can be evaluated inside a Stan program.  The goal is to reuse the migrated
C++17 core instead of rewriting the ecosystem model in Stan.

## What `xsdmbayes` actually does

`alrobles/xsdmbayes` uses `cmdstanr` and the `instantiate` package to ship
Stan models in `src/stan/`.  However, the Stan programs in `xsdmbayes` do
**not** call the package C++ functions (`src/response.cpp` etc.).  They
reimplement the (relatively small) Lewontin-Cohen niche response directly in
Stan, and the C++ files are only used for R-side prediction with `Rcpp`.

So `xsdmbayes` is not a precedent for calling our model headers from Stan;
it is a precedent for packaging a self-contained Stan model with `instantiate`.

## CmdStan external C++ functions

`cmdstan` supports external C++ through:

- `STANCFLAGS=--allow-undefined`
- `USER_HEADER=<file.hpp>`

The Stan program declares the function signature in the `functions` block
without a body, and the C++ header provides the implementation.

### Example: function used only in `generated quantities`

```stan
functions {
  real make_odds(data real theta);
}
generated quantities {
  real odds = make_odds(theta);
}
```

```cpp
#include <ostream>
double make_odds(const double& theta, std::ostream* pstream__) {
  return theta / (1 - theta);
}
```

Here `theta` is a parameter, but because the function is declared with
`data real` and only used in `generated quantities`, the signature can use
plain `double`.

### The autodiff constraint

For a function called inside `transformed parameters` or `model` (i.e., with
parameters as arguments), `cmdstan` will instantiate it with
`stan::math::var` types.  The easiest compliant signature is a template:

```cpp
template <typename T>
T make_odds(const T& theta, std::ostream* pstream__) {
  return theta / (1 - theta);
}
```

This works because the arithmetic is simple and uses only operators that are
overloaded for `stan::math::var`.

## Why the existing `rsofuncpp` headers cannot be linked directly

The migrated BiomeE / P-model core uses `double` everywhere and calls
`std::` math functions (`exp`, `log`, `pow`, `min`, `max`, `sqrt`, ...), often
with control flow, sorting (`std::sort`), and list manipulations (`std::list`).

If we wrap the existing `double` implementation in an external Stan function:

```cpp
template <typename T>
T biomee_log_lik(const T& phiRL, ...,
                 std::ostream* pstream__) {
  // cast var -> double, call existing code, cast back
  double phiRL_d = phiRL.val();
  double ll_d = run_biomee_for_lik(phiRL_d, ...);
  return T(ll_d);
}
```

the returned value has **no gradient with respect to the parameters**.  Stan's
HMC/NUTS sampler relies on the gradient of `target` w.r.t. every parameter.
A zero-gradient likelihood makes the sampler invalid: proposals would not
move in parameter space and the posterior would be wrong.

Therefore, a plain wrapper is only safe for `generated quantities` or for
algorithms that do not need gradients (Stan does not provide a gradient-free
sampler).

## Paths to a working Stan integration

### 1. Rewrite the model in Stan (the `xsdmbayes` pattern)

Translate the ecosystem dynamics from C++17 to Stan.  For P-model this is
non-trivial (daily SPLASH water balance, acclimation, etc.) but still much
smaller than BiomeE.  For BiomeE it is a very large rewrite (cohorts, soil
biogeochemistry, mortality, LULUC).

Pros:
- Native HMC/NUTS gradients.
- Works with `instantiate` for package distribution.
- Best diagnostics and sampler efficiency.

Cons:
- Duplicates the entire migrated C++17 core.
- Two sources of truth to maintain.
- Large engineering effort.

### 2. Templatize the C++17 core with `stan::math` types

Replace `double` with a template type `T` throughout the model and call
`stan::math::` functions (`stan::math::exp`, `stan::math::pow`, etc.).  The
template is then instantiated with `double` for the R/C++17 build and with
`stan::math::var` for Stan.

Pros:
- Single C++17 codebase.
- Full autodiff through HMC.

Cons:
- Every arithmetic operation, comparison, container and algorithm in the model
  must be Stan-compatible.  `std::list`, `std::sort` with `var` keys, and
  many `std::` utilities would need replacement or careful handling.
- Requires including `stan/math.hpp` and linking with the Stan Math library.
- Very large refactoring of `src/biomee*.cpp` and `src/pmodel*.cpp`.

### 3. External C++ with manual reverse-mode gradients

Keep the `double` model and provide a `stan::math::var` overload that computes
the value and the partial derivatives manually.  In modern Stan (>= 2.33) this
uses `stan::math::reverse_pass_callback` and the arena:

```cpp
#include <stan/model/model_header.hpp>
#include <ostream>

namespace rsofuncpp_biomee_namespace {

template <typename... Args>
inline double biomee_likelihood(const double& phiRL,
                                const double& LAI_light,
                                const double& tf_base,
                                const double& par_mort,
                                const double& err_GPP,
                                const std::vector<double>& drivers_data,
                                std::ostream* pstream__) {
  // existing double implementation
  return run_biomee_double(phiRL, LAI_light, tf_base, par_mort,
                           err_GPP, drivers_data);
}

template <typename T0, typename T1, typename T2,
          typename T3, typename T4>
inline auto biomee_likelihood(const T0& phiRL,
                              const T1& LAI_light,
                              const T2& tf_base,
                              const T3& par_mort,
                              const T4& err_GPP,
                              const std::vector<double>& drivers_data,
                              std::ostream* pstream__) {
  using stan::math::var;
  using stan::math::value_of;

  // Evaluate the double-valued function
  double phiRL_d   = value_of(phiRL);
  double LAI_d     = value_of(LAI_light);
  double tf_d      = value_of(tf_base);
  double mort_d    = value_of(par_mort);
  double err_d     = value_of(err_GPP);

  double ll_val = biomee_likelihood(phiRL_d, LAI_d, tf_d, mort_d, err_d,
                                    drivers_data, pstream__);

  // Compute gradients numerically or with an adjoint method
  // (this is the hard part: it needs n_param model runs per gradient).
  double d_ll_d_phiRL = ...;
  double d_ll_d_LAI   = ...;
  double d_ll_d_tf    = ...;
  double d_ll_d_mort  = ...;
  double d_ll_d_err   = ...;

  // Build a Stan var with precomputed partials
  stan::math::var res(ll_val);
  // register reverse-mode callback to propagate adjoints
  stan::math::reverse_pass_callback(
    [res, phiRL, LAI_light, tf_base, par_mort, err_GPP,
     d_ll_d_phiRL, d_ll_d_LAI, d_ll_d_tf, d_ll_d_mort, d_ll_d_err]() mutable {
      phiRL.adj()     += res.adj() * d_ll_d_phiRL;
      LAI_light.adj() += res.adj() * d_ll_d_LAI;
      tf_base.adj()   += res.adj() * d_ll_d_tf;
      par_mort.adj()  += res.adj() * d_ll_d_mort;
      err_GPP.adj()   += res.adj() * d_ll_d_err;
    });
  return res;
}

} // namespace
```

Pros:
- Reuses the migrated C++17 core.
- Single source of truth for the model physics.

Cons:
- Correct reverse-mode gradients are non-trivial for a model with cohorts,
  thresholds, sorting and mortality.
- Numerical gradients require 5-8 model runs per gradient evaluation; HMC
  needs a gradient at every leapfrog step, so this is much slower than a
  native Stan model.
- Error-prone and hard to debug.

### 4. `generate_quantities` post-processing only

A Stan program samples parameters from a likelihood written in Stan (perhaps a
surrogate or simplified likelihood), and the existing C++17 model is called
only in `generated quantities` to produce `output_annual_tile` predictions.

Pros:
- `double` signatures are allowed.
- Reuses the migrated core for predictions.

Cons:
- The likelihood used for sampling is not the real ecosystem model, so this
  does **not** solve calibration.

## Packaging with `instantiate`

If we choose path 1 (native Stan model) or a Stan model that declares an
external function, `instantiate::stan_package_compile()` and
`instantiate::stan_package_model()` can compile the `.stan` files in
`src/stan/` at package install time.  `instantiate` accepts:

- `user_header` to pass a C++ header (`USER_HEADER`).
- `stanc_options = list("--allow-undefined")` to enable external functions.
- `cpp_options` for threading, openmp, etc.

So the packaging mechanism exists; the blocker is not `instantiate` but the
autodiff requirements described above.

## Conclusion

**It is technically possible to call our C++17 headers from Stan**, but only
under one of these conditions:

1. The function is used in `generated quantities` / `transformed data` where
   gradients are not needed.
2. The C++ core is rewritten with `stan::math` template types (path 2).
3. We manually implement reverse-mode gradients for the likelihood (path 3).

For **calibration with HMC/NUTS**, a plain wrapper is not enough.  The most
practical route today is to keep `calib_sofun()` with `BayesianTools`/`GenSA`
and the pure-R cost functions (`cost_likelihood_pmodel`,
`cost_likelihood_biomee`) that already call the fast C++17 core.

Stan becomes worthwhile if the project later decides to invest in either a
native Stan ecosystem model (path 1) or a fully autodiff-templated C++17
core (path 2).  Path 3 is possible but expensive and likely slower than a
well-written native Stan model.

## References

- CmdStan guide: *Using external C++ code* — https://mc-stan.org/docs/cmdstan-guide/external_code.html
- Stan forums: *External C++ Code with Precomputed Gradients* — https://discourse.mc-stan.org/t/external-c-code-with-precomputed-gradients/26232
- `instantiate` docs: `stan_package_compile` — https://wlandau.github.io/instantiate/reference/stan_package_compile.html
- `alrobles/xsdmbayes` `src/stan/` and `R/fit_xsdm.R` for the self-contained-Stan packaging pattern.
