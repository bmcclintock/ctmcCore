# ctmcCore

Shared numerical core for the continuous-time Markov chain (CTMC) movement packages
[walk](https://github.com/bmcclintock/walk) and [moveMMPP](https://github.com/bmcclintock/moveMMPP).

Both packages fit CTMC movement models by uniformization, using OpenMP-parallel likelihood,
gradient and prediction engines. ctmcCore holds the code that has to be **identical** in both,
so a fix or a tuning change is made once:

| Header (`inst/include/`) | Contents |
|---|---|
| `ctmcCore/poisson.h` | `poisson_window()` (two-sided truncation window), `poisson_m_upper()` (relative-accuracy upper point), `poisson_weight()`, `poisson_weight_next()` |
| `ctmcCore/links.h` | `link_val()`, `link_val_deriv()`, `logistic()`, `soft_plus()`, `trunc_exp()`; link codes `ctmc::Link` (1 soft_plus, 2 log, 3 logit, 4 logistic) |
| `ctmcCore/control.h` | `ctmc::Ctl`: user interrupts that are safe inside OpenMP regions, plus the `max_unif` cap on `alpha * dt` |
| `ctmcCore/constants.h` | `kTruncRelTol`, `kTruncMinLogTol`, `kDropRelTol`, `kLookback`, `kCarryRelTol`, `kDefaultMaxUnif` |
| `ctmcCore.h` | includes all of the above; `CTMCCORE_API_VERSION` |

The headers depend only on the C++ standard library and R's C API (no Rcpp or Armadillo), and
everything lives in `namespace ctmc`.

The R side exports `hess_from_grad()`, `is_col_const()`, `link_eval()`, `unif_cap()`,
`is_unif_cap_error()`, `stat_dist_deflate()` (deflation solve of `pi Q = 0`), `ud_logistic()`
(closed-form utilization distribution of the reversible "logistic" CTMC), and `ud_table()`
(attaches the cell map and HPD columns). It also has thin wrappers around the C++ code
(`poisson_window()`, `poisson_weights()`, `ctmc_link()`, `ctl_cap()`, `ctmc_constants()`),
which the tests use.

## Installation

```r
# install.packages("remotes")
remotes::install_github("bmcclintock/ctmcCore")
```

Install ctmcCore before installing walk or moveMMPP from source.

## Using it in a package

DESCRIPTION:

```
Imports: ctmcCore
LinkingTo: ctmcCore, Rcpp, RcppArmadillo
```

C++:

```cpp
#include <ctmcCore.h>

volatile int abort = 0, over = 0; double over_at = 0.0;
#pragma omp parallel
{
  ctmc::Ctl ctl{&abort, omp_get_thread_num() == 0, max_unif, &over, &over_at};
  int m_lower, m;
  ctmc::poisson_window(alpha, tol, m_lower, m);
  if (ctl.cap(alpha)) { /* stop this step */ }
  ...
}
if (over) Rcpp::stop("mypkg_unif_cap: ... %.3g > %.3g", over_at, max_unif);
if (abort) throw Rcpp::internal::InterruptedException();
```

R: call `ctmcCore::unif_cap(data_list)`, `ctmcCore::is_unif_cap_error(e, "mypkg")`, and so on.

Because walk and moveMMPP compile the headers into their own shared libraries, **reinstall
both from source after updating ctmcCore**. `CTMCCORE_API_VERSION` is bumped whenever a header
change can change numerical results.

## License

GPL-3.
