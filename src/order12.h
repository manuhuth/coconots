// Orders 1 and 2: the likelihood without recursion tables.
//
// With p(k; th) = th (th + k eta)^(k-1) exp(-k eta) / k!, p(0; th) = 1 (Poisson: eta = 0), the component rates by mask
// (bit j-1 <-> element j of the window, the last one is x_t) and * the convolution:
//
// Order 1, window (y, x). The model has th[1] = th[2] = lambda; b = th[3]:
//   q = exp(-lambda) sum_s p(y-s; lambda) p(x-s; lambda) p(s; b) / p(y; lambda + b).
// Order 2, window (y0, y1, x). The model has th[1] = th[4] = lambda and th[3] = th[6] = b1 in every parametrisation;
// zeta = th[2], b2 = th[5], b3 = th[7], m1 = lambda + b2 (= zeta + b1), m3 = b1 + b3. The window is reversible in time:
// with c = min(x, y0), a = max(x, y0), m = y1
//   q = exp(-lambda) P3 / P2,   P2 = sum_s p(y0-s; m1) p(y1-s; m1) p(s; m3)   (the sum of order 1),
//   P3 = sum_{A=0}^{c} sum_B U_A[B] V_{a-A}[m-B],   U_A = K_A * M_{c-A},   V_n = M_n * p(.; zeta),
//   K_A[e] = p(e; b3) p(A-e; b2),   M_n[j] = p(j; b1) p(n-j; lambda),
// cubic in the counts where the table of the recursion takes n^4 terms. Poisson: see o12_pois_window (quadratic).
// All sums have nonnegative terms. The derivative with respect to a rate that belongs to two masks is put into one of
// them (order 1: 2, order 2: 4 and 6), 0 into the other: the chain rule through the unit rates adds them anyway.
// S = double, or coco_ad::Dual<double, N> for the Hessian (forward over the hand-written adjoint).
#ifndef COCONOTS_ORDER12_H
#define COCONOTS_ORDER12_H

# include <algorithm>
# include <cmath>
# include <cstring>
# include <limits>
# include <map>
# include <string>
# include <unordered_map>
# include <vector>
# include "coco_ad.h"

namespace {

// ------------------------------------------------------------ convolutions
// y += a b
inline void o12_ma(double& y, double a, double b) { y += a * b; }
template <int N>
inline void o12_ma(coco_ad::Dual<double, N>& y, const coco_ad::Dual<double, N>& a, const coco_ad::Dual<double, N>& b) {
  const double av = a.v, bv = b.v;
  y.v += av * bv;
  for (int i = 0; i < N; ++i) y.d[i] += av * b.d[i] + a.d[i] * bv;
}

// M doubles in registers, as pairs (vector extension of gcc and clang: gcc -O2 does not vectorize these loops itself)
typedef double o12_v2 __attribute__((vector_size(16)));
typedef double o12_v2u __attribute__((vector_size(16), aligned(8), may_alias));
template <int M> struct O12Pack {
  o12_v2 x; O12Pack<M - 2> r;
  inline void zero() { x = o12_v2{0.0, 0.0}; r.zero(); }
  inline void ma(const double* a, const o12_v2& s) { x += *reinterpret_cast<const o12_v2u*>(a) * s; r.ma(a + 2, s); }   // += a s
  inline void store(double* o) const { *reinterpret_cast<o12_v2u*>(o) = x; r.store(o + 2); }
};
template <> struct O12Pack<0> {
  inline void zero() {}
  inline void ma(const double*, const o12_v2&) {}
  inline void store(double*) const {}
};

// acc[l] += f g[l], l = 0..L-1
template <int L, class S> struct O12Acc;
template <int L> struct O12Acc<L, double> {
  O12Pack<L> a;
  inline void zero() { a.zero(); }
  inline void ma(const double& f, const double* g) { a.ma(g, o12_v2{f, f}); }
  inline void store(double* o) { a.store(o); }
};
template <int N> struct O12Acc<1, coco_ad::Dual<double, N> > {   // (v, d) += f.v (g.v, g.d) + g.v (f.v, f.d): v twice
  typedef coco_ad::Dual<double, N> S;
  O12Pack<N + 1> a;
  inline void zero() { a.zero(); }
  inline void ma(const S& f, const S* g) {
    a.ma(reinterpret_cast<const double*>(g), o12_v2{f.v, f.v});
    a.ma(reinterpret_cast<const double*>(&f), o12_v2{g->v, g->v});
  }
  inline void store(S* o) { a.store(reinterpret_cast<double*>(o)); o->v *= 0.5; }
};
template <int L, int N> struct O12Acc<L, coco_ad::Dual<double, N> > {
  typedef coco_ad::Dual<double, N> S;
  O12Acc<L / 2, S> a, b;
  inline void zero() { a.zero(); b.zero(); }
  inline void ma(const S& f, const S* g) { a.ma(f, g); b.ma(f, g + L / 2); }
  inline void store(S* o) { a.store(o); b.store(o + L / 2); }
};

const int O12_PAD = 8;   // zeros on both sides of a padded array (at least the block size - 1)
// outputs per block, held in registers; fill: outputs that must be left to use a block of b
template <class S> struct O12Block { enum { L = 4 }; static inline int fill(int b) { return b; } };
template <> struct O12Block<double> { enum { L = 8 }; static inline int fill(int b) { return b / 2 + 1; } };

template <int L, int D, bool ADD, class S>
inline void o12_block(const S* f, int nf, const S* g, int ng, int r, int nout, S* out) {
  O12Acc<L, S> ac;
  ac.zero();
  const int j0 = D < 0 ? std::max(0, r - ng) : 0, j1 = D < 0 ? std::min(nf, r + L - 1) : std::min(nf, ng - r);
  for (int j = j0; j <= j1; ++j) ac.ma(f[j], g + (r + D * j));
  S acc[L];
  ac.store(acc);
  const int e = std::min(L, nout - r + 1);
  for (int l = 0; l < e; ++l) out[r + l] = ADD ? out[r + l] + acc[l] : acc[l];
}
// out[r] = (ADD: +=) sum_j f[j] g[r + D j], r = 0..nout: convolution (D = -1) or correlation (D = 1) of f[0..nf] and
// g[0..ng], g with O12_PAD zeros behind and (D = -1) in front
template <int D, bool ADD, class S>
inline void o12_conv(const S* f, int nf, const S* g, int ng, S* out, int nout) {
  const int L = O12Block<S>::L;
  int r = 0;
  for (; nout + 1 - r >= O12Block<S>::fill(L); r += L) o12_block<L, D, ADD>(f, nf, g, ng, r, nout, out);
  if (nout + 1 - r >= O12Block<S>::fill(L / 2)) { o12_block<L / 2, D, ADD>(f, nf, g, ng, r, nout, out); r += L / 2; }
  if (r <= nout) o12_block<L / 4, D, ADD>(f, nf, g, ng, r, nout, out);
}

template <class S>
inline S o12_dot(const S* a, const S* b, int n) {   // i = 0..n
  const int L = sizeof(S) > sizeof(double) ? 1 : 8;
  S acc[L];
  for (int l = 0; l < L; ++l) acc[l] = S(0.0);
  int i = 0;
  for (; i + L <= n + 1; i += L)
    for (int l = 0; l < L; ++l) o12_ma(acc[l], a[i + l], b[i + l]);
  for (; i <= n; ++i) o12_ma(acc[0], a[i], b[i]);
  for (int l = 1; l < L; ++l) acc[0] = acc[0] + acc[l];
  return acc[0];
}

template <class S>
inline void o12_zero(S* a, int n) { for (int i = 0; i < n; ++i) a[i] = S(0.0); }

// ------------------------------------------------------------ tables of p(k; th) and its derivatives
// entry k of one rate from p and its derivatives d = (p, t, e, tt, te, ee) in double
inline void o12_put(const double* const* d, int l, double, double, double& p, double& pt, double& pe) {
  p = d[0][l]; pt = d[1][l]; pe = d[2][l];
}
template <int N>
inline void o12_put(const double* const* d, int l, const coco_ad::Dual<double, N>& th, const coco_ad::Dual<double, N>& eta,
                    coco_ad::Dual<double, N>& p, coco_ad::Dual<double, N>& pt, coco_ad::Dual<double, N>& pe) {
  const double t = d[1][l], e = d[2][l], tt = d[3][l], te = d[4][l], ee = d[5][l];
  p.v = d[0][l]; pt.v = t; pe.v = e;
  for (int i = 0; i < N; ++i) {
    const double a = th.d[i], b = eta.d[i];
    p.d[i] = t * a + e * b;
    pt.d[i] = tt * a + te * b;
    pe.d[i] = te * a + ee * b;
  }
}

// Workspace of one thread, reused over windows and parameter values.
const int O12_RATES = 7;
template <class S>
struct O12Work {
  S *p[O12_RATES], *pt[O12_RATES], *pe[O12_RATES], *bar[O12_RATES], *aux[2];   // p, dp/dth, dp/deta by rate; adjoints; scratch
  std::vector<S> big;                    // tables of o12_two_gp
  std::vector<int> lo, hi;
  double inv[171], pk[171], p2[171], p3[171], row[2][171 + O12_PAD];   // o12_pois_window
  O12Work() : eta(-1.0), nk(-1), cap(-1) { inv[0] = 0.0; for (int i = 1; i <= 170; ++i) inv[i] = 1.0 / i; }
  O12Work(const O12Work&) = delete;      // p, ... point into buf
  O12Work& operator=(const O12Work&) = delete;

  // tables of the rates th[0..nr) for k = 0..n[l], the entry k times rho[l]^k; L >= nr: number of rates computed together
  template <int L>
  void tables(const S* th, int nr, const S& et, bool gp, const int* n, const double* rho, bool wantg) {
    const bool dual = sizeof(S) > sizeof(double);
    const int nmax = *std::max_element(n, n + nr);
    reserve(nmax);
    for (int l = 0; l < nr; ++l) { p[l][0] = S(1.0); pt[l][0] = pe[l][0] = S(0.0); }
    if (!gp) {
      for (int l = 0; l < nr; ++l) {
        const S t = th[l] * rho[l];
        for (int k = 1; k <= n[l]; ++k) { pt[l][k] = p[l][k - 1] * rho[l]; p[l][k] = p[l][k - 1] * t * inv[k]; }
      }
      return;
    }
    const double e = coco_ad::value_of(et);
    constants(e, nmax);
    double t[L], u[L], b[L], r[L], h[L], d0[L], d1[L], d2[L], d3[L], d4[L], d5[L];
    const double* const d[6] = {d0, d1, d2, d3, d4, d5};
    for (int l = 0; l < L; ++l) { t[l] = l < nr ? coco_ad::value_of(th[l]) : 0.0; h[l] = l < nr ? rho[l] : 1.0; }
    for (int k = 1; k <= nmax; ++k) {
      const double K = k, c = tk[k], ke = K * e;
      if (k == 1) {
        for (int l = 0; l < L; ++l) {
          const double f = c * h[l];
          d0[l] = t[l] * f; d1[l] = f; d2[l] = -t[l] * f; d3[l] = 0.0; d4[l] = -f; d5[l] = t[l] * f;
        }
      } else if (k == 2) {
        for (int l = 0; l < L; ++l) {
          const double v = t[l] + ke, f = c * (h[l] * h[l]);
          d0[l] = t[l] * v * f; d1[l] = 2.0 * (t[l] + e) * f; d2[l] = 2.0 * t[l] * (1.0 - v) * f;
          d3[l] = 2.0 * f; d4[l] = 2.0 * (1.0 - 2.0 * (t[l] + e)) * f; d5[l] = 4.0 * t[l] * (v - 2.0) * f;
        }
      } else {
        // r = u^(k-3) exp(-k eta) / k! rho^k, u = th + k eta, by squaring for all rates at once
        const int q = (k - 3) / 2;
        const double s = sk[k];
        for (int l = 0; l < L; ++l) { u[l] = t[l] + ke; b[l] = u[l] * s * h[l]; r[l] = q ? b[l] : 1.0; }
        int bit = 1;
        while (2 * bit <= q) bit *= 2;
        for (bit /= 2; bit > 0; bit /= 2) {
          if (q & bit) for (int l = 0; l < L; ++l) r[l] = r[l] * r[l] * b[l];
          else for (int l = 0; l < L; ++l) r[l] = r[l] * r[l];
        }
        for (int l = 0; l < L; ++l) { r[l] *= c; r[l] *= r[l]; if (k % 2 == 0) r[l] *= b[l]; r[l] *= h[l] * h[l] * h[l]; d0[l] = t[l] * (u[l] * u[l] * r[l]); }
        if (wantg || dual) for (int l = 0; l < L; ++l) {
          const double ur = K * (u[l] * r[l]);
          d1[l] = (t[l] + e) * ur; d2[l] = t[l] * (K - 1.0 - u[l]) * ur;
        }
        if (dual) for (int l = 0; l < L; ++l) {
          const double kr = K * r[l], v = t[l] + e;
          d3[l] = (u[l] + (K - 2.0) * v) * kr;
          d4[l] = (u[l] + K * v * (K - 2.0 - u[l])) * kr;
          d5[l] = K * t[l] * ((K - 1.0 - u[l]) * (K - 2.0 - u[l]) - u[l]) * kr;
        }
      }
      if (!wantg && !dual) for (int l = 0; l < nr; ++l) p[l][k] = S(d0[l]);
      else for (int l = 0; l < nr; ++l) if (k <= n[l]) o12_put(d, l, th[l], et, p[l][k], pt[l][k], pe[l][k]);
    }
  }

private:
  double eta; int nk;                    // value of eta and largest k of the constants
  // k > 2: u^(k-3) exp(-k eta) / k! = tk^2 (u sk)^(k-3), sk a power of 2, tk <= 1; as the square of tk (u sk)^((k-3)/2), which
  // leaves the range of double only if the entry does; k = 1, 2: tk = exp(-k eta) / k!
  std::vector<double> sk, tk;
  int cap; std::vector<S> buf;

  void reserve(int n) {
    if (n <= cap) return;
    cap = std::max(n, 2 * cap);
    const std::size_t st = cap + 1 + 2 * O12_PAD;
    buf.assign(st * (4 * O12_RATES + 2), S(0.0));
    S* q = &buf[0] + O12_PAD;
    for (int l = 0; l < O12_RATES; ++l, q += 4 * st) { p[l] = q; pt[l] = q + st; pe[l] = q + 2 * st; bar[l] = q + 3 * st; }
    aux[0] = q; aux[1] = q + st;
  }
  void constants(double e, int n) {
    if (e == eta && n <= nk) return;
    const int from = e == eta ? nk + 1 : 1;
    eta = e; nk = n;
    if (static_cast<int>(sk.size()) <= n) { sk.resize(n + 1); tk.resize(n + 1); }
    double m = 1.0; int E = 0;           // k! = m 2^E
    for (int k = 1; k <= n; ++k) {
      int ex; m = std::frexp(m * k, &ex); E += ex;
      if (k < from) continue;
      const double f = std::exp(-k * e) / m;
      const int s = k <= 3 ? 0 : static_cast<int>(std::floor((E - std::log2(f)) / (k - 3)));
      sk[k] = std::ldexp(1.0, -s);
      tk[k] = std::ldexp(f, s * (k - 3) - E);
      if (k > 2) tk[k] = std::sqrt(tk[k]);
    }
  }
};

// ------------------------------------------------------------ windows
// The windows in units with the same rates: all of them (constant rate) or those with the same covariate row. Each
// unit has its distinct windows with multiplicities, so that they share the tables.
struct O12Units {
  struct Win { int c, a, m, n; };        // order 2: (c, a, m) as above; order 1: the lag m = y (denominator)
  struct Pair { int lo, hi, n; };        // order 2: the unordered lag pair (denominator); order 1: the unordered window
  std::vector<Win> w; std::vector<Pair> d;
  std::vector<int> row, ow, od;          // unit u: covariate row row[u], windows w[ow[u]..ow[u+1]), pairs d[od[u]..od[u+1])
  std::vector<double> sn, sd; std::vector<int> top;   // sum of all counts of the windows, of those without x_t; largest count
  int size() const { return static_cast<int>(row.size()); }

  // X: nr x nc covariates (column-major) or null; win: the nt windows (rows of p + 1); kept while X is the same
  void build(int p, const int* win, int nt, const double* X, int nr, int nc) {
    const std::size_t nx = static_cast<std::size_t>(nr) * nc;
    if (built && nc == ncx && nx == x.size() && (!nx || !std::memcmp(x.data(), X, nx * sizeof(double)))) return;
    built = true; ncx = nc; x.assign(X, X + nx);
    w.clear(); d.clear(); row.clear(); sn.clear(); sd.clear(); top.clear(); ow.assign(1, 0); od.assign(1, 0);
    std::vector<std::vector<int> > units(nc ? 0 : 1);
    if (!nc) { row.push_back(p); for (int i = 0; i < nt; ++i) units[0].push_back(i); }
    // rows equal up to rounding (2^-36 of the median size of the entries of the column in the rows used, without zeros, exact
    // or up to rounding; not of the largest one, which can be a code for a missing value): sin(2 pi t / 12) at t = 1, 13, ...
    // differs in the last bits
    std::vector<double> typ(nc, 0.0), a;
    for (int j = 0; j < nc; ++j) {
      a.clear();
      for (int i = p; i < p + nt; ++i) { const double v = std::fabs(X[i + static_cast<std::size_t>(j) * nr]); if (v > 0.0) a.push_back(v); }
      if (a.empty()) continue;
      auto at = [&](std::size_t i) { std::nth_element(a.begin(), a.begin() + i, a.end()); return a[i]; };
      const double noise = 1e-12 * at(3 * a.size() / 4);
      a.erase(std::remove_if(a.begin(), a.end(), [&](double v) { return v < noise; }), a.end());
      typ[j] = at(a.size() / 2);
    }
    std::unordered_map<std::string, int> seen;
    for (int i = 0; nc && i < nt; ++i) {
      std::string key(nc * sizeof(double), '\0');
      for (int j = 0; j < nc; ++j) {
        const double v = typ[j] > 0.0 ? std::nearbyint(X[p + i + static_cast<std::size_t>(j) * nr] / typ[j] * 68719476736.0) + 0.0 : 0.0;   // + 0.0: no -0
        std::memcpy(&key[j * sizeof(double)], &v, sizeof(double));
      }
      const int u = seen.insert(std::make_pair(key, static_cast<int>(units.size()))).first->second;
      if (u == static_cast<int>(units.size())) { units.push_back(std::vector<int>()); row.push_back(p + i); }
      units[u].push_back(i);
    }
    for (std::size_t u = 0; u < units.size(); ++u) {
      std::map<std::vector<int>, int> mw, md;
      sn.push_back(0.0); sd.push_back(0.0); top.push_back(0);
      for (std::size_t s = 0; s < units[u].size(); ++s) {
        const int *v = win + static_cast<std::size_t>(units[u][s]) * (p + 1), y0 = v[0], y1 = v[p - 1], xt = v[p];
        const int e = p == 1 ? xt : y1;
        for (int j = 0; j <= p; ++j) { sn.back() += v[j]; if (j < p) sd.back() += v[j]; top.back() = std::max(top.back(), v[j]); }
        ++md[std::vector<int>{std::min(y0, e), std::max(y0, e)}];
        ++mw[p == 1 ? std::vector<int>{0, 0, y0} : std::vector<int>{std::min(xt, y0), std::max(xt, y0), y1}];
      }
      for (auto& i : mw) w.push_back(Win{i.first[0], i.first[1], i.first[2], i.second});   // sorted by c
      for (auto& i : md) d.push_back(Pair{i.first[0], i.first[1], i.second});
      ow.push_back(static_cast<int>(w.size())); od.push_back(static_cast<int>(d.size()));
    }
  }
  // work of an evaluation in cells of the recursion tables (about 30 ns each; fitted to timings at means 1 to 100)
  double cells(int p, bool gp) const {
    double s = 0.0;
    for (std::size_t i = 0; i < w.size(); ++i) {
      const Win& v = w[i];
      s += p == 1 ? 2.0 + 0.1 * v.m : gp ? 5.0 + 0.007 * (v.c + 4.0) * (std::min(v.c, v.m) + 4.0) * (std::max(v.a, v.m) + 4.0)
                                         : 1.0 + 0.02 * (v.c + 4.0) * (v.m + 4.0);
    }
    return s;
  }
private:
  bool built = false;
  int ncx = 0;
  std::vector<double> x;
};

// Range of a sum P of products of nonnegative table entries, by lp = log P and the log of the product of the largest
// entries: what is lost below the range of double is at most about 1e-317 of that product. As p(k; th) <= exp(th), the sum
// of the rates of all factors is an upper bound of it: the first test (the probability of the window is above 1e-300).
inline bool o12_in_range(double lp, double ltop) { return lp > ltop - 690.0 && std::isfinite(lp); }
template <class S>
inline double o12_log_max(const S* p, int n) {   // log of the largest entry k = 0..n of a table
  double m = 1.0;
  for (int k = 1; k <= n; ++k) m = std::max(m, coco_ad::value_of(p[k]));
  return std::log(m);
}

// sum_i n_i log D_i over the pairs (lo, hi), D = sum_s p1[lo-s] p1[hi-s] p3[s] with p1, p3 the tables of the rates l1, l3
// (rates: twice the first and the second one); wantg: g1, g3, ge = its derivatives with respect to the two rates and eta.
// NaN if terms have left the range of double
template <class S>
S o12_pairs(const O12Units& X, int u, int l1, int l3, double rates, const O12Work<S>& wk, bool gp, bool wantg, S& g1, S& g3, S& ge) {
  const S *p1 = wk.p[l1], *p3 = wk.p[l3], *t1 = wk.pt[l1], *t3 = wk.pt[l3], *e1 = wk.pe[l1], *e3 = wk.pe[l3];
  S val = S(0.0);
  g1 = g3 = ge = S(0.0);
  for (int i = X.od[u]; i < X.od[u + 1]; ++i) {
    const int m = X.d[i].lo, h = X.d[i].hi - m;
    const double n = X.d[i].n;
    S D = S(0.0), a1 = S(0.0), a3 = S(0.0), ae = S(0.0);
    for (int s = 0; s <= m; ++s) {
      const S &f = p1[m - s], &g = p1[m - s + h], &k = p3[s];
      const S fg = f * g;
      o12_ma(D, fg, k);
      if (!wantg) continue;
      const S fk = f * k, gk = g * k;
      o12_ma(a1, t1[m - s], gk); o12_ma(a1, t1[m - s + h], fk); o12_ma(a3, t3[s], fg);
      if (gp) { o12_ma(ae, e1[m - s], gk); o12_ma(ae, e1[m - s + h], fk); o12_ma(ae, e3[s], fg); }
    }
    const S lD = log(D);
    if (!o12_in_range(coco_ad::value_of(lD), rates) && coco_ad::value_of(D) != 0.0 &&
        !o12_in_range(coco_ad::value_of(lD), 2.0 * o12_log_max(p1, m + h) + o12_log_max(p3, m))) return S(std::numeric_limits<double>::quiet_NaN());
    val = val + n * lD;
    if (wantg) { const S f = n / D; g1 = g1 + a1 * f; g3 = g3 + a3 * f; ge = ge + ae * f; }
  }
  return val;
}

// Scaling of the tables, for means far above the counts or rates close to 0, whose entries p(k; th) or products of them leave
// the range of double. The entries k of a component that belongs to s elements of the window times rho^(s k) give every
// term of a window or lag sum the same factor rho^(sum of its counts). The power of 2 rho with a mean count of about y:
inline double o12_scale(double c1, double c2, double c3, double y) {   // c: rates of the components of one count by s
  double r = 1.0;
  if (!(c1 > 1e-150 && c2 >= 0.0 && c3 >= 0.0 && std::isfinite(c1 + c2 + c3))) return r;   // (1e-150: range of the derivatives)
  auto mean = [&](double r) { return r * (c1 + r * (c2 + r * c3)); };
  while (mean(r) > y) r *= 0.5;
  while (mean(2.0 * r) <= y) r *= 2.0;
  return r;
}

// ------------------------------------------------------------ order 1
// rho: scaling of the sums in the numerator and in the denominator of q (1: none); its factors stay in the result
template <class S>
S o12_one(const O12Units& X, int u, const S* th, const S& eta, bool gp, const double* rho, O12Work<S>& wk, bool wantg, S* gth, S& geta) {
  const S r[3] = {th[2], th[3], th[2] + th[3]};
  int n[3] = {0, 0, 0};
  for (int i = X.od[u]; i < X.od[u + 1]; ++i) { n[0] = std::max(n[0], X.d[i].hi); n[1] = std::max(n[1], X.d[i].lo); }
  n[2] = X.w[X.ow[u + 1] - 1].m;         // sorted: the largest lag
  const double rh[3] = {rho[0], rho[0] * rho[0], rho[1]};
  wk.template tables<4>(r, 3, eta, gp, n, rh, wantg);
  S g1, g3, gm = S(0.0);
  S val = o12_pairs(X, u, 0, 1, rho[0] == 1.0 ? coco_ad::value_of(2.0 * r[0] + r[1]) : HUGE_VAL, wk, gp, wantg, g1, g3, geta);
  double nt = 0.0;
  for (int i = X.ow[u]; i < X.ow[u + 1]; ++i) {
    const int y = X.w[i].m;
    const double k = X.w[i].n;
    nt += k;
    val = val - k * log(wk.p[2][y]);
    if (wantg) { const S f = k / wk.p[2][y]; gm = gm + f * wk.pt[2][y]; geta = geta - f * wk.pe[2][y]; }
  }
  if (wantg) { gth[0] = gth[1] = S(0.0); gth[2] = g1 - gm - nt; gth[3] = g3 - gm; }
  return val - nt * th[2];
}

// ------------------------------------------------------------ order 2, Generalized Poisson
// f[j] = a[j] b[n-j], j = 0..nf, zeros behind; and its adjoint
template <class S>
inline void o12_mix(const S* a, const S* b, int n, S* f, int nf) {
  for (int j = 0; j <= nf; ++j) f[j] = a[j] * b[n - j];
  o12_zero(f + nf + 1, O12_PAD - 1);
}
template <class S>
inline void o12_mix_adj(const S* a, const S* b, int n, const S* bf, int nf, S* ba, S* bb) {
  for (int j = 0; j <= nf; ++j) { o12_ma(ba[j], bf[j], b[n - j]); o12_ma(bb[n - j], bf[j], a[j]); }
}

template <class S>
S o12_two_gp(const O12Units& X, int u, const S* th, const S& eta, const double* rho, O12Work<S>& wk, bool wantg, S* gth, S& geta) {
  enum { LAM, ZET, B1, B2, B3, M1, M3 };
  const int i0 = X.ow[u], i1 = X.ow[u + 1];
  int C = X.w[i1 - 1].c, N = 0, R = 0, H = 0, L = 0;   // largest c, a, m and lags
  for (int i = i0; i < i1; ++i) { N = std::max(N, X.w[i].a); R = std::max(R, X.w[i].m); }
  for (int i = X.od[u]; i < X.od[u + 1]; ++i) { H = std::max(H, X.d[i].hi); L = std::max(L, X.d[i].lo); }
  const S r[7] = {th[4], th[2], th[6], th[5], th[7], th[4] + th[5], th[6] + th[7]};
  const int n[7] = {N, R, std::min(R, N), C, std::min(C, R), H, L};
  const double s1 = rho[0], s2 = s1 * s1, rh[7] = {s1, s1, s2, s2, s1 * s2, rho[1], rho[1] * rho[1]};
  wk.template tables<8>(r, 7, eta, true, n, rh, wantg);
  const S *lam = wk.p[LAM], *zet = wk.p[ZET], *b1 = wk.p[B1], *b2 = wk.p[B2], *b3 = wk.p[B3];
  std::vector<int> &lo = wk.lo, &hi = wk.hi;   // V_n[B] is needed for lo[n] <= B <= hi[n]
  lo.assign(N + 1, R + 1); hi.assign(N + 1, -1);
  for (int i = i0; i < i1; ++i)
    for (int k = X.w[i].a - X.w[i].c; k <= X.w[i].a; ++k) {
      lo[k] = std::min(lo[k], X.w[i].m - std::min(X.w[i].m, X.w[i].c)); hi[k] = std::max(hi[k], X.w[i].m);
    }
  // rows of st entries (padded): M, V (reversed: V[n][i] = V_n[R-i]) and their adjoints by n; U, K and theirs by A
  const std::size_t st = std::max(R, C) + 1 + 2 * O12_PAD, need = st * (4 * (N + 1) + 4 * (C + 1));
  if (wk.big.size() < need) wk.big.assign(need, S(0.0));
  S *M = &wk.big[0] + O12_PAD, *V = M + st * (N + 1), *U = V + st * (N + 1), *K = U + st * (C + 1),
    *bM = K + st * (C + 1), *bV = bM + st * (N + 1), *bU = bV + st * (N + 1), *bK = bU + st * (C + 1), *zr = wk.aux[0];
  for (int i = 0; i <= R; ++i) zr[i] = zet[R - i];
  o12_zero(zr + R + 1, O12_PAD - 1);
  for (int k = 0; k <= N; ++k) {
    if (k > C && hi[k] < 0) continue;
    S* Mk = M + st * k;
    const int nk = std::min(k, R), o = R - hi[k];
    o12_zero(Mk - O12_PAD, O12_PAD);     // the pad may hold entries of another layout of big
    o12_mix(b1, lam, k, Mk, nk);
    if (hi[k] >= 0) o12_conv<1, false>(Mk, nk, zr + o, R - o, V + st * k + o, hi[k] - lo[k]);
    if (wantg) { o12_zero(bM + st * k, nk + 1); if (hi[k] >= 0) o12_zero(bV + st * k + o, hi[k] - lo[k] + 1); }
  }
  for (int A = 0; A <= C; ++A) {
    o12_mix(b3, b2, A, K + st * A, std::min(A, R));
    if (wantg) o12_zero(bK + st * A, std::min(A, R) + 1);
  }
  S val = S(0.0);
  double nt = 0.0;
  const double rates = s1 == 1.0 ? coco_ad::value_of(2.0 * (r[LAM] + r[B1]) + r[ZET] + r[B2] + r[B3]) : HUGE_VAL;
  for (int i = i0, j; i < i1; i = j) {   // the windows with the same c share U_A
    const int c = X.w[i].c;
    int nu = 0;
    for (j = i; j < i1 && X.w[j].c == c; ++j) nu = std::max(nu, std::min(c, X.w[j].m));
    for (int A = 0; A <= c; ++A) {
      o12_conv<-1, false>(K + st * A, std::min(A, nu), M + st * (c - A), std::min(c - A, R), U + st * A, nu);
      if (wantg) o12_zero(bU + st * A, nu + O12_PAD);
    }
    for (int s = i; s < j; ++s) {
      const int a = X.w[s].a, m = X.w[s].m, q = std::min(c, m);
      const double mult = X.w[s].n;
      S P = S(0.0);
      for (int A = 0; A <= c; ++A) P = P + o12_dot(U + st * A, V + st * (a - A) + (R - m), q);
      const S lP = log(P);
      if (!o12_in_range(coco_ad::value_of(lP), rates) && coco_ad::value_of(P) != 0.0 &&
          !o12_in_range(coco_ad::value_of(lP), o12_log_max(lam, c) + o12_log_max(lam, a) + o12_log_max(b1, q) + o12_log_max(b1, std::min(a, m)) +
                          o12_log_max(b2, c) + o12_log_max(b3, q) + o12_log_max(zet, m))) return S(std::numeric_limits<double>::quiet_NaN());
      val = val + mult * lP;
      nt += mult;
      if (!wantg) continue;
      const S f = mult / P;
      for (int A = 0; A <= c; ++A) {
        const S *uA = U + st * A, *v = V + st * (a - A) + (R - m);
        S *bu = bU + st * A, *bv = bV + st * (a - A) + (R - m);
        for (int B = 0; B <= q; ++B) { o12_ma(bu[B], f, v[B]); o12_ma(bv[B], f, uA[B]); }
      }
    }
    if (wantg) for (int A = 0; A <= c; ++A) {
      const int nk = std::min(A, nu), nc = std::min(c - A, nu);
      o12_conv<1, true>(K + st * A, nk, bU + st * A, nu, bM + st * (c - A), nc);
      o12_conv<1, true>(M + st * (c - A), nc, bU + st * A, nu, bK + st * A, nk);
    }
  }
  S g1, g3, ge;
  val = val - o12_pairs(X, u, M1, M3, rho[1] == 1.0 ? coco_ad::value_of(2.0 * r[M1] + r[M3]) : HUGE_VAL, wk, true, wantg, g1, g3, ge) - nt * th[4];
  if (!wantg) return val;
  for (int l = 0; l < M1; ++l) o12_zero(wk.bar[l], n[l] + 1);
  S* bz = wk.aux[1];
  o12_zero(bz, R + 1);
  for (int k = 0; k <= N; ++k) {
    if (k > C && hi[k] < 0) continue;
    const int nk = std::min(k, R), o = R - hi[k], len = hi[k] - lo[k];
    if (hi[k] >= 0) {
      o12_conv<1, true>(bV + st * k + o, len, zr + o, R - o, bM + st * k, nk);
      o12_conv<-1, true>(bV + st * k + o, len, M + st * k, nk, bz + o, R - o);
    }
    o12_mix_adj(b1, lam, k, bM + st * k, nk, wk.bar[B1], wk.bar[LAM]);
  }
  for (int i = 0; i <= R; ++i) wk.bar[ZET][R - i] = bz[i];
  for (int A = 0; A <= C; ++A) o12_mix_adj(b3, b2, A, bK + st * A, std::min(A, n[B3]), wk.bar[B3], wk.bar[B2]);
  S g[M1];
  geta = S(0.0) - ge;
  for (int l = 0; l < M1; ++l) {
    g[l] = o12_dot(wk.bar[l], wk.pt[l], n[l]);
    geta = geta + o12_dot(wk.bar[l], wk.pe[l], n[l]);
  }
  gth[0] = gth[1] = gth[3] = S(0.0);
  gth[2] = g[ZET]; gth[4] = g[LAM] - g1 - nt; gth[5] = g[B2] - g1; gth[6] = g[B1] - g3; gth[7] = g[B3] - g3;
  return val;
}

// ------------------------------------------------------------ order 2, Poisson
// With X = lambda + b1 v and W = b2 + b3 v, P3 is the coefficient
//   P3 = [v^m] exp(zeta v) sum_{A=0}^{c} X^(a+c-2A) W^A / ((a-A)! (c-A)! A!),
// and each of its derivatives is a coefficient at m, m-1 or m-2 of a derivative of this polynomial in X and W: value,
// gradient (DER = 1) and Hessian (DER = 2) are sums over the same rows R_n(v) = (u0 + u1 v)^n exp(zeta v) with
// u0 + u1 = 1, which follow from each other by R_{n+2} = (u0 + u1 v)^2 R_n. Tangents (Dual) are propagated by the
// exact gradient and Hessian, not through the sums. Rates in the order r = (lambda, b1, b2, b3, zeta).
enum { P2_LAM, P2_B1, P2_B2, P2_B3, P2_ZET, P2_N };
const int P2_MASK[P2_N] = {4, 6, 5, 7, 2};

inline void o12_pois_tab(double th, int n, const double* inv, double* out) {   // th^k / k!, k = 0..n
  out[0] = 1.0;
  for (int k = 1; k <= n; ++k) out[k] = out[k - 1] * (th * inv[k]);
}
inline double o12_pois_log_max(double th, int n) {   // log of the largest of them
  double s = 0.0;
  for (int k = 1; k <= n && k <= th; ++k) s += std::log(th / k);
  return s;
}

// P3 of the window (c, a, m) with its first (DER >= 1) and second (DER = 2, upper triangle) derivatives in r
template <int DER, class S>
double o12_pois_window(int c, int a, int m, const double* r, O12Work<S>& wk, double* g, double (*h)[P2_N]) {
  const int Q = 2 * DER, NK = 3 * DER + 1;
  const double kap = r[P2_LAM] + r[P2_B1], ik = 1.0 / kap, u0 = r[P2_LAM] * ik, u1 = r[P2_B1] * ik;
  const double k0 = u0 * u0, k1 = 2.0 * u0 * u1, k2 = u1 * u1;
  double *pk = wk.pk, *p2 = wk.p2, *p3 = wk.p3, *R = wk.row[0] + O12_PAD, *R2 = wk.row[1] + O12_PAD;
  o12_pois_tab(kap, a, wk.inv, pk);
  o12_pois_tab(r[P2_B2], c, wk.inv, p2);
  o12_pois_tab(r[P2_B3], std::min(c, m), wk.inv, p3);
  for (int i = 1; i <= O12_PAD; ++i) R[-i] = R2[-i] = 0.0;
  o12_pois_tab(r[P2_ZET], m, wk.inv, R);
  int nr = 0;                                             // R = R_nr
  double G[3] = {0, 0, 0}, X[3] = {0, 0, 0}, W[3] = {0, 0, 0}, XX[3] = {0, 0, 0}, XW[3] = {0, 0, 0}, WW[3] = {0, 0, 0};
  double q1 = 0.0, q2 = 0.0;                              // factors of the levels A + 1, A + 2
  for (int A = c; A >= 0; --A) {
    const int n = a + c - 2 * A, base = std::max(n - Q, 0);
    while (nr < base) {                                   // only the entries that later rows and sums still need
      const bool one = (base - nr) & 1;
      const int nn = nr + (one ? 1 : 2), lo = std::max(0, m - (NK - 1) - 2 * A - (base - nn));
      const double f0 = one ? u0 : k0, f1 = one ? u1 : k1, f2 = one ? 0.0 : k2;
      const double* __restrict in = R; double* __restrict out = R2;
      for (int i = lo; i <= m; ++i) out[i] = f0 * in[i] + f1 * in[i - 1] + f2 * in[i - 2];
      std::swap(R, R2);
      nr = nn;
    }
    double E[2 * DER + 1][3 * DER + 1];                   // E[i][j] = [v^(m-NK+1+j)] R_(nr+i) W^A / A!
    for (int j = 0; j < NK; ++j) E[0][j] = 0.0;
    const double* Rb = R + m - (NK - 1);
    for (int e = 0; e <= std::min(A, m); ++e) {
      const double w = p3[e] * p2[A - e];
      for (int j = 0; j < NK; ++j) E[0][j] += w * Rb[j - e];
    }
    const double q0 = pk[a - A] * pk[c - A];
    if (DER == 0) { G[0] += q0 * E[0][0]; continue; }
    const int off = n - nr;
    for (int i = 1; i <= off; ++i) for (int j = i; j < NK; ++j) E[i][j] = u0 * E[i - 1][j] + u1 * E[i - 1][j - 1];
    const double nk = n * ik, nk2 = (n - 2) * ik;         // n / kap at the levels A and A + 1
    for (int k = 0; k <= DER; ++k) {
      const int j = NK - 1 - k;
      G[k] += q0 * E[off][j];
      if (n >= 1) X[k] += q0 * nk * E[off - 1][j];
      if (n >= 2) W[k] += q1 * E[off - 2][j];
      if (DER == 2) {
        if (n >= 2) XX[k] += q0 * nk * ((n - 1) * ik) * E[off - 2][j];
        if (n >= 3) XW[k] += q1 * nk2 * E[off - 3][j];
        if (n >= 4) WW[k] += q2 * E[off - 4][j];
      }
    }
    q2 = q1; q1 = q0;
  }
  if (DER >= 1) { g[P2_LAM] = X[0]; g[P2_B1] = X[1]; g[P2_B2] = W[0]; g[P2_B3] = W[1]; g[P2_ZET] = G[1]; }
  if (DER == 2) {
    const double u[P2_N][P2_N] = {{XX[0], XX[1], XW[0], XW[1], X[1]}, {0, XX[2], XW[1], XW[2], X[2]},
                                  {0, 0, WW[0], WW[1], W[1]}, {0, 0, 0, WW[2], W[2]}, {0, 0, 0, 0, G[2]}};
    for (int i = 0; i < P2_N; ++i) for (int j = i; j < P2_N; ++j) h[i][j] = u[i][j];
  }
  return G[0];
}

// log-likelihood of the unit, NaN if terms can have left the range of double (means far above the counts); g and h
// (symmetric) as above
template <int DER, class S>
double o12_pois_unit(const O12Units& X, int u, const double* r, O12Work<S>& wk, double* g, double (*h)[P2_N]) {
  double val = 0.0, nt = 0.0, gw[P2_N], hw[P2_N][P2_N];
  for (int i = 0; i < P2_N; ++i) { g[i] = 0.0; if (DER == 2) for (int j = 0; j < P2_N; ++j) h[i][j] = 0.0; }
  const double kap = r[P2_LAM] + r[P2_B1], rates = 2.0 * kap + r[P2_B2] + r[P2_B3] + r[P2_ZET];
  for (int s = X.ow[u]; s < X.ow[u + 1]; ++s) {
    const int c = X.w[s].c, a = X.w[s].a, m = X.w[s].m;
    const double P = o12_pois_window<DER>(c, a, m, r, wk, gw, hw), n = X.w[s].n, ip = 1.0 / P, lP = std::log(P);
    if (!o12_in_range(lP, rates) &&
        !o12_in_range(lP, o12_pois_log_max(kap, c) + o12_pois_log_max(kap, a) + o12_pois_log_max(r[P2_B2], c) +
                        o12_pois_log_max(r[P2_B3], std::min(c, m)) + o12_pois_log_max(r[P2_ZET], m))) return std::numeric_limits<double>::quiet_NaN();
    val += n * lP; nt += n;
    for (int i = 0; i < P2_N && DER >= 1; ++i) {
      gw[i] *= ip; g[i] += n * gw[i];
      for (int j = 0; j <= i && DER == 2; ++j) h[j][i] += n * (hw[j][i] * ip - gw[j] * gw[i]);
    }
  }
  double *A = wk.pk, *B = wk.p3;                          // P2 and its shifts by the lags: the derivatives in m1 and m3
  int H = 0, L = 0;
  for (int s = X.od[u]; s < X.od[u + 1]; ++s) { H = std::max(H, X.d[s].hi); L = std::max(L, X.d[s].lo); }
  const double m1 = r[P2_LAM] + r[P2_B2], m3 = r[P2_B1] + r[P2_B3];
  o12_pois_tab(m1, H, wk.inv, A);
  o12_pois_tab(m3, L, wk.inv, B);
  double g1 = 0.0, g3 = 0.0, h11 = 0.0, h13 = 0.0, h33 = 0.0;
  for (int s = X.od[u]; s < X.od[u + 1]; ++s) {
    const int y0 = X.d[s].lo, y1 = X.d[s].hi;
    const double n = X.d[s].n;
    auto P2 = [&](int i, int j) {
      double v = 0.0;
      for (int k = std::min(y0 - i, y1 - j); k >= 0; --k) v += A[y0 - i - k] * A[y1 - j - k] * B[k];
      return v;
    };
    const double D = P2(0, 0), id = 1.0 / D, lD = std::log(D);
    if (!o12_in_range(lD, 2.0 * m1 + m3) && !o12_in_range(lD, 2.0 * o12_pois_log_max(m1, y1) + o12_pois_log_max(m3, y0)))
      return std::numeric_limits<double>::quiet_NaN();
    val -= n * lD;
    if (DER == 0) continue;
    const double p11 = P2(1, 1) * id, d1 = (P2(1, 0) + P2(0, 1)) * id;
    g1 += n * d1; g3 += n * p11;
    if (DER == 1) continue;
    h11 += n * ((P2(2, 0) + P2(0, 2)) * id + 2.0 * p11 - d1 * d1);
    h13 += n * ((P2(2, 1) + P2(1, 2)) * id - d1 * p11);
    h33 += n * (P2(2, 2) * id - p11 * p11);
  }
  if (DER >= 1) { g[P2_LAM] -= g1 + nt; g[P2_B2] -= g1; g[P2_B1] -= g3; g[P2_B3] -= g3; }
  if (DER == 2) {
    const int a1[2] = {P2_LAM, P2_B2}, a3[2] = {P2_B1, P2_B3};
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) {
      if (a1[i] <= a1[j]) h[a1[i]][a1[j]] -= h11;
      if (a3[i] <= a3[j]) h[a3[i]][a3[j]] -= h33;
      h[std::min(a1[i], a3[j])][std::max(a1[i], a3[j])] -= h13;
    }
    for (int i = 0; i < P2_N; ++i) for (int j = 0; j < i; ++j) h[i][j] = h[j][i];
  }
  return val - nt * r[P2_LAM];
}

inline double o12_two_pois(const O12Units& X, int u, const double* th, O12Work<double>& wk, bool wantg, double* gth) {
  double r[P2_N], g[P2_N];
  for (int i = 0; i < P2_N; ++i) r[i] = th[P2_MASK[i]];
  if (!wantg) return o12_pois_unit<0>(X, u, r, wk, g, 0);
  const double val = o12_pois_unit<1>(X, u, r, wk, g, 0);
  gth[0] = gth[1] = gth[3] = 0.0;
  for (int i = 0; i < P2_N; ++i) gth[P2_MASK[i]] = g[i];
  return val;
}
template <int N>
coco_ad::Dual<double, N> o12_two_pois(const O12Units& X, int u, const coco_ad::Dual<double, N>* th,
                                      O12Work<coco_ad::Dual<double, N> >& wk, bool, coco_ad::Dual<double, N>* gth) {
  typedef coco_ad::Dual<double, N> D;
  double r[P2_N], g[P2_N], h[P2_N][P2_N];
  for (int i = 0; i < P2_N; ++i) r[i] = th[P2_MASK[i]].v;
  D val = D(o12_pois_unit<2>(X, u, r, wk, g, h));
  gth[0] = gth[1] = gth[3] = D(0.0);
  for (int i = 0; i < P2_N; ++i) {
    D& o = gth[P2_MASK[i]];
    o = D(g[i]);
    for (int t = 0; t < N; ++t) {
      val.d[t] += g[i] * th[P2_MASK[i]].d[t];
      for (int j = 0; j < P2_N; ++j) o.d[t] += h[i][j] * th[P2_MASK[j]].d[t];
    }
  }
  return val;
}

// ------------------------------------------------------------ order 2: law of the carried-over part
// g[r] = P(R = r | y0, y1) of X_t = R + innovation, r = 0..min(rmax, y0 + y1), for any nonnegative rates by mask (th[4] unused):
//   g = sum_s w_s T(y0-s; th5, th1) * T(y1-s; th6, th2) * T(s; th7, th3),
//   w_s = p(y0-s; m1) p(y1-s; m2) p(s; m3) / P2,   m_T = th[T] + th[T+4],
//   T(n; a, b)[k] = p(k; a) p(n-k; b) / p(n; a+b)   (thinning; binomial(n, a / (a+b)) for Poisson).
// Every factor is a probability, so nothing leaves the range of double whatever the rates are. Poisson: Horner's rule in
// s on linear polynomials, quadratic in the counts; Generalized Poisson: two convolutions per s, cubic.
struct O12Law {
  std::vector<double> g;

  // false (g empty): a margin rate is 0 or something is not finite, the caller takes the tables of the recursion
  bool run(const double* th, double eta, int y0, int y1, int rmax = 340) {
    const double m1 = th[1] + th[5], m2 = th[2] + th[6], m3 = th[3] + th[7];
    g.clear();
    if (!(m1 > 0.0 && m2 > 0.0 && m3 >= 0.0 && std::isfinite(m1 + m2 + m3)) || y0 > 170 || y1 > 170) return false;
    rmax = std::min(rmax, y0 + y1);
    g.assign(rmax + 1, 0.0);
    if (eta == 0.0 ? poisson(th, m1, m2, m3, y0, y1, rmax) : gp(th, eta, m1, m2, m3, y0, y1, rmax)) return true;
    g.clear();
    return false;
  }

private:
  std::vector<double> w, tab[10], t1, t2, t3, t4;

  static double* room(std::vector<double>& v, int n) {   // n zeros with O12_PAD zeros on both sides
    v.assign(n + 2 * O12_PAD, 0.0);
    return v.data() + O12_PAD;
  }
  bool normalise(double sum) {
    if (!(sum > 0.0) || !std::isfinite(sum)) return false;
    for (std::size_t s = 0; s < w.size(); ++s) w[s] /= sum;
    return true;
  }
  // k^(k-1) exp(-k) / k!  (Stirling's series from k = 16 on)
  static const double* ck() {
    struct Ck {
      double v[171];
      Ck() {
        double f = 1.0;
        v[0] = 1.0;
        for (int k = 1; k <= 170; ++k) {
          const double x = k, i2 = 1.0 / (x * x);
          if (k < 16) { f *= x; v[k] = std::pow(x, k - 1) / f * std::exp(-x); continue; }
          const double c = (1.0 / 12 - i2 * (1.0 / 360 - i2 * (1.0 / 1260 - i2 * (1.0 / 1680 - i2 / 1188)))) / x;
          v[k] = std::exp(-c) / (x * std::sqrt(6.283185307179586477 * x));
        }
      }
    };
    static const Ck t;
    return t.v;
  }
  // t = scale T(n; a, b) from the tables of a, b, a + b, zeros behind; returns the last index, at most rmax
  int thin(int i, int n, int rmax, double scale, double* t) const {
    const double f = scale / tab[i + 2][n], *a = tab[i].data(), *b = tab[i + 1].data();
    const int e = std::min(n, rmax);
    for (int k = 0; k <= e; ++k) t[k] = f * a[k] * b[n - k];
    o12_zero(t + e + 1, O12_PAD);
    return e;
  }

  // with A, B, C = q + p v, the generating functions of one trial of the three thinnings, and m = min(y0, y1):
  // Horner's rule for H = sum_s w_s (A B)^(m-s) C^s, then the factor A^(y0-m) or B^(y1-m)
  bool poisson(const double* th, double m1, double m2, double m3, int y0, int y1, int rmax) {
    const int m = std::min(y0, y1), n = std::max(y0, y1) - m;
    w.assign(m + 1, 1.0);
    double x = 1.0, sum = 1.0;
    for (int s = 1; s <= m; ++s) {
      x *= m3 / m1 / m2 * (y0 - s + 1) * (y1 - s + 1) / s;
      if (x > 1e200) { for (int j = 0; j < s; ++j) w[j] *= 1e-200; x *= 1e-200; sum *= 1e-200; }
      w[s] = x; sum += x;
    }
    if (!normalise(sum)) return false;
    const double p1 = th[5] / m1, q1 = th[1] / m1, p2 = th[6] / m2, q2 = th[2] / m2, p3 = m3 > 0.0 ? th[7] / m3 : 0.0,
      q3 = m3 > 0.0 ? th[3] / m3 : 1.0, d0 = q1 * q2, d1 = q1 * p2 + p1 * q2, d2 = p1 * p2;
    double *H = room(t1, y0 + y1 + 1), *Hn = room(t2, y0 + y1 + 1), *C = room(t3, y0 + y1 + 1), *Cn = room(t4, y0 + y1 + 1);
    H[0] = w[0]; C[0] = 1.0;
    for (int s = 1; s <= m; ++s) {
      const double ws = w[s], *__restrict ho = H, *__restrict co = C;
      double *__restrict hn = Hn, *__restrict cn = Cn;
      const int e = std::min(2 * s, rmax);
      for (int k = 0; k <= s; ++k) cn[k] = q3 * co[k] + p3 * co[k - 1];
      for (int k = 0; k <= e; ++k) hn[k] = d0 * ho[k] + d1 * ho[k - 1] + d2 * ho[k - 2] + ws * cn[k];
      std::swap(H, Hn); std::swap(C, Cn);
    }
    const double p = y0 > y1 ? p1 : p2, q = y0 > y1 ? q1 : q2;
    for (int i = 1; i <= n; ++i) {
      const double *__restrict ho = H;
      double *__restrict hn = Hn;
      const int e = std::min(2 * m + i, rmax);
      for (int k = 0; k <= e; ++k) hn[k] = q * ho[k] + p * ho[k - 1];
      std::swap(H, Hn);
    }
    std::copy(H, H + rmax + 1, g.begin());
    return true;
  }

  bool gp(const double* th, double eta, double m1, double m2, double m3, int y0, int y1, int rmax) {
    const int m = m3 > 0.0 ? std::min(y0, y1) : 0;
    w.assign(m + 1, 0.0);
    // tab[l][k] = p(k; rate_l) rho^k = rate_l C_k ((eta + rate_l / k) / q)^(k-1) / q with C = ck() and rho = exp(eta - 1) / q,
    // q the same for the three rates of a thinning (rho cancels); the powers by squaring for all rates at once (the tenth: padding)
    const int N = std::max(y0, y1);
    const double r1 = eta + m1 / std::max(y0, 1), r2 = eta + m2 / std::max(y1, 1), r3 = eta + m3 / std::max(m, 1);
    const double rate[10] = {th[5], th[1], m1, th[6], th[2], m2, th[7], th[3], m3, 0.0},
      iq[10] = {1 / r1, 1 / r1, 1 / r1, 1 / r2, 1 / r2, 1 / r2, 1 / r3, 1 / r3, 1 / r3, 0.0}, *C = ck();
    for (int l = 0; l < 10; ++l) { tab[l].resize(N + 1); tab[l][0] = 1.0; }
    for (int k = 1; k <= N; ++k) {
      double b[10], v[10];
      const double ik = 1.0 / k;
      for (int l = 0; l < 10; ++l) { b[l] = (eta + rate[l] * ik) * iq[l]; v[l] = k > 1 ? b[l] : 1.0; }
      int bit = 1;
      while (2 * bit <= k - 1) bit *= 2;
      for (bit /= 2; bit > 0; bit /= 2) {
        if ((k - 1) & bit) for (int l = 0; l < 10; ++l) v[l] = v[l] * v[l] * b[l];
        else for (int l = 0; l < 10; ++l) v[l] = v[l] * v[l];
      }
      for (int l = 0; l < 9; ++l) tab[l][k] = rate[l] * iq[l] * C[k] * v[l];
    }
    // w_s = t2[y0-s] t5[y1-s] t8[s] kap^s; the powers start at the end where they are largest
    const double kap = std::exp(eta - 1.0) * r3 / (r1 * r2);
    double x = 1.0, sum = 0.0;
    for (int i = 0; i <= m; ++i) {
      const int s = kap > 1.0 ? m - i : i;
      w[s] = tab[2][y0 - s] * tab[5][y1 - s] * tab[8][s] * x;
      sum += w[s];
      x *= kap > 1.0 ? 1.0 / kap : kap;
    }
    if (!normalise(sum)) return false;
    double *a = room(t1, y0 + 1), *b = room(t2, y1 + 1), *d = room(t3, m + 1), *o = room(t4, y0 + y1 + 1);
    for (int s = 0; s <= m; ++s) {
      if (w[s] == 0.0) continue;
      const int n0 = thin(0, y0 - s, rmax, w[s], a), n1 = thin(3, y1 - s, rmax, 1.0, b), n01 = std::min(n0 + n1, rmax);
      if (s == 0) { o12_conv<-1, true>(a, n0, b, n1, g.data(), n01); continue; }
      o12_conv<-1, false>(a, n0, b, n1, o, n01);
      o12_zero(o + n01 + 1, O12_PAD);
      const int n2 = thin(6, s, rmax, 1.0, d);
      o12_conv<-1, true>(d, n2, o, n01, g.data(), std::min(n01 + n2, rmax));
    }
    return true;
  }
};

// ------------------------------------------------------------ all cases
// sum of log q over the windows of unit u, th: rates by mask (size 2^(p+1)); wantg (Dual: always): gth and geta are
// overwritten by the derivatives with respect to th and eta
template <class S>
S o12_loglik(int p, bool gp, const O12Units& X, int u, const S* th, const S& eta, O12Work<S>& wk, bool wantg, S* gth, S& geta) {
  // the Poisson kernel divides by (th[4] + th[6])^2, which can be 0 at the unit root of the scaled rates
  if (p == 2 && !gp && coco_ad::value_of(th[4] + th[6]) > 1e-150) {
    const S val = o12_two_pois(X, u, th, wk, wantg, gth);
    if (!std::isnan(coco_ad::value_of(val))) { geta = S(0.0); return val; }
  }
  auto run = [&](const double* rho) {
    return p == 1 ? o12_one(X, u, th, eta, gp, rho, wk, wantg, gth, geta) : o12_two_gp(X, u, th, eta, rho, wk, wantg, gth, geta);
  };
  double rho[2] = {1.0, 1.0};
  S val = run(rho);
  if (!std::isfinite(coco_ad::value_of(val))) {
    const double y = std::max(X.top[u], 1);
    double r[8];
    for (int m = 0; m < 4 * p; ++m) r[m] = coco_ad::value_of(th[m]);
    rho[0] = p == 1 ? o12_scale(r[2], r[3], 0.0, y) : o12_scale(r[4], r[5] + r[6], r[7], y);
    rho[1] = p == 1 ? o12_scale(r[2] + r[3], 0.0, 0.0, y) : o12_scale(r[4] + r[5], r[6] + r[7], 0.0, y);
    if (rho[0] != 1.0 || rho[1] != 1.0) val = run(rho) - (X.sn[u] * std::log(rho[0]) - X.sd[u] * std::log(rho[1]));
    if (!(coco_ad::value_of(val) < HUGE_VAL)) return S(std::numeric_limits<double>::quiet_NaN());   // (Inf: a denominator of 0, out of range)
  }
  return val;
}

} // namespace

#endif
