// Helpers shared by cfunctions.cpp and higher_order.cpp (moved verbatim from
// cfunctions.cpp): count limit, link functions, table limits, threading,
// exact-zero tests and the forward-mode gradient driver.
#ifndef COCONOTS_COCO_COMMON_H
#define COCONOTS_COCO_COMMON_H

# include <numeric>
# include <algorithm>
# include <vector>
# include <cmath>
# include <limits>
# include <atomic>
# include <thread>
# include <mutex>
# include <string>
# include <stdexcept>
# include <Rcpp.h>
# include "coco_ad.h"

using namespace Rcpp ;

namespace {

// Factorials up to 170! are exactly representable in double; 171! overflows.
// Counts above 170 are outside the supported range of the model (all
// densities are built from these factorials), so a factorial of an argument
// above 170 raises an error instead of returning Inf. The error is thrown as
// a plain C++ exception (no R API call), so it is safe inside the worker
// threads of parallel_for, which re-raise its message on the main thread.
const int MAX_COUNT = 170;

struct FactTable {
  static const int size = MAX_COUNT + 1;
  double v[size];
  FactTable() {
    v[0] = 1.0;
    v[1] = 1.0;
    for (int i = 2; i < size; ++i) v[i] = i * v[i - 1];
  }
};
const FactTable FACT_TABLE;

[[noreturn]] inline void count_limit_error(int i) {
  throw std::range_error(
    "coconots: counts above " + std::to_string(MAX_COUNT) +
    " are not supported (factorial overflow in the C++ backend); required count = " +
    std::to_string(i));
}

inline double factorial(int i) {
  if (i < 2) return 1.0;
  if (i <= MAX_COUNT) return FACT_TABLE.v[i];
  count_limit_error(i);
}

enum LinkFunction { LINK_LOG, LINK_IDENTITY, LINK_RELU, LINK_SOFTPLUS };

inline LinkFunction parseLinkFunction(const std::string& link_function) {
  if (link_function == "log") return LINK_LOG;
  if (link_function == "identity") return LINK_IDENTITY;
  if (link_function == "relu") return LINK_RELU;
  if (link_function == "softplus") return LINK_SOFTPLUS;
  stop("Unknown link function");
}
// The likelihood building blocks below are templates on the scalar type S:
// S = double is the plain evaluation (the same expressions as before the
// templating, hence the same arithmetic), S = coco_ad::Dual<...> evaluates
// derivatives by forward-mode automatic differentiation (see coco_ad.h).
// Branches on S compare values; the derivative is that of the branch taken.

template <class S>
inline S applyLink(const S& mathelp, LinkFunction link) {
  switch (link) {
  case LINK_LOG:      return exp(mathelp);
  case LINK_IDENTITY: return mathelp;
  case LINK_RELU:     if (mathelp > 0) return mathelp;
                      return S(1e-10);
  default:            if (mathelp > 0) return mathelp + log1p(exp(-mathelp));
                      return log1p(exp(mathelp));   // (log(1 + exp(x)) is 0 for x < -36.7)
  }
}

// Accumulates in the same order as std::inner_product over a copied row,
// but without allocating the row.
template <class S, class V>
inline S rowInnerProductT(const NumericMatrix& xreg, int row, const V& lambdas) {
  S acc = 0.0;
  const int n = xreg.ncol();
  for (int j = 0; j < n; ++j) acc = acc + xreg(row, j) * lambdas[j];
  return acc;
}

inline double rowInnerProduct(const NumericMatrix& xreg, int row,
                              const NumericVector& lambdas) {
  return rowInnerProductT<double>(xreg, row, lambdas);
}

// Largest admissible lookup-table index. Count data anywhere near this bound
// makes the model degenerate (factorials overflow at 171), so refusing is
// safer than attempting the corresponding gigabyte-sized allocations.
const int MAX_TABLE_INDEX = 1000000;

inline void check_table_index(int n) {
  if (n > MAX_TABLE_INDEX)
    stop("Count values are too large for the (Generalized) Poisson recursions.");
}

// Simulation needs a finite, positive innovation mean lambda_t = link(x_t' beta)
// (the identity link gives lambda_t <= 0 for x_t' beta <= 0).
inline void check_sim_lambda(double lam) {
  if (!(lam > 0) || !R_FINITE(lam))
    stop("The innovation mean lambda_t = link(x_t' beta) must be finite and positive "
         "for every t, but lambda_t = %g occurs. With the identity link choose "
         "covariates and beta such that x_t' beta > 0.", lam);
}

inline int resolve_threads(int n, int cores) {
  int nthreads = std::max(1, cores);
  static const unsigned hc = std::thread::hardware_concurrency();   // cached: a system call on some platforms
  if (hc > 0) nthreads = std::min(nthreads, static_cast<int>(hc));
  return std::max(1, std::min(nthreads, n));
}

// Runs f(thread_id, i) for i = 0..n-1 on `nthreads` threads with dynamic
// scheduling (work per item varies widely across (y, z) histories).
// Workers must not touch the R API; any C++ exception is captured and
// re-raised as an R error on the main thread after all workers joined.
template <class F>
void parallel_for(int n, int nthreads, F f) {
  if (nthreads <= 1 || n <= 1) {
    for (int i = 0; i < n; ++i) f(0, i);
    return;
  }
  std::atomic<int> next(0);
  std::atomic<bool> failed(false);
  std::mutex msg_mutex;
  std::string msg;
  auto work = [&](int tid) {
    try {
      int i;
      while ((i = next.fetch_add(1, std::memory_order_relaxed)) < n) {
        if (failed.load(std::memory_order_relaxed)) return;
        f(tid, i);
      }
    } catch (const std::exception& e) {
      std::lock_guard<std::mutex> lock(msg_mutex);
      if (msg.empty()) msg = e.what();
      failed.store(true);
    } catch (...) {
      failed.store(true);
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(nthreads - 1);
  try {
    for (int k = 1; k < nthreads; ++k) pool.emplace_back(work, k);
  } catch (...) {}   // a thread that cannot be started: the others take its items
  work(0);
  for (std::size_t k = 0; k < pool.size(); ++k) pool[k].join();
  if (failed.load()) {
    if (!msg.empty()) stop(msg);
    stop("coconots: a worker thread failed (out of memory?)");
  }
}

// True iff x and (for dual numbers) all its partials are exactly zero; for
// eta this identifies the Poisson model in every AD instantiation.
inline bool is_exact_zero(double x) { return x == 0.0; }

template <class T, int N>
inline bool is_exact_zero(const coco_ad::Dual<T, N>& x) {
  if (!is_exact_zero(x.v)) return false;
  for (int i = 0; i < N; ++i) {
    if (!is_exact_zero(x.d[i])) return false;
  }
  return true;
}

// True iff the value of x (for dual numbers: the innermost primal value) is
// exactly zero, whatever its partials.
inline bool is_zero_value(double x) { return x == 0.0; }

template <class T, int N>
inline bool is_zero_value(const coco_ad::Dual<T, N>& x) {
  return is_zero_value(x.v);
}

// Value and gradient, C directions per evaluation (ForwardDiff "chunks").
template <int C, class F>
void ad_value_grad(const F& f, const std::vector<double>& th, double& val,
                   std::vector<double>& g) {
  typedef coco_ad::Dual<double, C> D;
  const int n = static_cast<int>(th.size());
  g.assign(n, 0.0);
  val = NA_REAL;
  for (int b0 = 0; b0 < n; b0 += C) {
    std::vector<D> x(n);
    for (int k = 0; k < n; ++k) {
      x[k] = D(th[k]);
      const int a = k - b0;
      if (a >= 0 && a < C) x[k].d[a] = 1.0;
    }
    const D y = f(x);
    val = y.v;
    for (int a = 0; a < C && b0 + a < n; ++a) g[b0 + a] = y.d[a];
  }
}

} // namespace

#endif
