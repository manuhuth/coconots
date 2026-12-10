// Convolution-closed (Generalized) Poisson models of order p (general model,
// every nonempty lag set has its own coefficient; implemented for p <= 4, p = 1 included).
//
// A window (X_1, ..., X_{p+1}) is the sum of independent components Z_S ~
// GP(theta_S, eta), S a nonempty subset of {1, ..., p+1}, X_j = sum_{S ∋ j} Z_S.
// Sets are bit masks: bit j-1 <-> element j; element p+1 is the newest
// observation, so a mask with bit p set belongs to a component entering X_t.
// The transition probability is q(x | lags) = P_{p+1}(window) / P_p(lags),
// both from the multivariate Panjer recursion
//   x_j P(x) = sum_{S ∋ j} theta_S sum_{k=1}^{min_{i in S} x_i} w_k P(x - k 1_S),
// w_k = k B_eta(k) = exp(-eta k) (eta k)^(k-1) / (k-1)!, evaluated on the
// scaled table P~ (P~(0) = 1; q = exp(-theta_{p+1}) P~_{p+1} / P~_p).
//
// Tables are stored as runs along the last coordinate: for every "prefix" (the
// first d-1 coordinates) the values of the run x_d = 0..h(prefix) are
// contiguous. The recursion for a run only touches whole runs of other
// prefixes (shifted by k for sets containing the last coordinate), so the inner
// loops are unit-stride and need no index lookups. P(x) does not depend on
// which coordinate j with x_j > 0 the recursion is written for, so only the
// dependency closure of the observed windows is filled: the prefixes reached
// by y -> y - k 1_S with j(y) in S, j a rule on the prefix (ho_rule), each with
// the run length its children need. Constant innovation rate: one table per
// parameter value on the closure of all observed windows. Covariates: one
// table per time point on the closure of that window. The structures depend on
// the data only and are built once per problem (the weight range K selects the
// Poisson or the GP variant).
// Gradient: adjoint of the recursion, a template over the scalar type; with
// coco_ad::Dual tangents it gives exact Hessian columns (forward over adjoint).

# include <memory>
# include "coco_common.h"
# include <cstdint>
# include <cstring>
# include <unordered_map>
# include <chrono>
# include <unistd.h>
# include <condition_variable>
# include <functional>
# include <cstdio>

// [[Rcpp::depends(Rcpp)]]

#if defined(__APPLE__)
# include <malloc/malloc.h>
#elif defined(__GLIBC__)
# include <malloc.h>
#endif

namespace {

const double HO_WORK_SHARE = 0.85; // share of the budget of ho_assess the workspaces hold together (the rest: allocator slack, R)
const double HO_MEM_CAP = 2e9;     // bytes allowed for everything one evaluation allocates
const int HO_MAX_D = 5;            // window length p + 1 <= 5
const double HO_CHUNK_WORK = 2e4;  // inner-loop terms per work item of a wavefront level (see ho_run_work)
const double HO_LEVEL_CHUNKS = 128; // chunks per level at most (about)
const double HO_COV_THREAD_CELLS = 1e4;  // covariate path: cells of the windows per thread at least (about 0.3 ms of work)
const double HO_THREAD_WORK = 2e6; // terms of a pass per thread at least (smaller passes use fewer threads)
// Simulators (simHOmulti, simHOcovmulti): the box, the per-history cache and the workspace of the tables
// together stay within HO_SIM_BUDGET (default HO_MEM_CAP, settable for tests with ho_sim_budget). One window
// table of a rare history of large counts may exceed it, up to the limit of ho_mem_limit: the cache and the
// box are dropped before it is filled, a notice is recorded (ho_sim_notice, the R wrapper turns it into a
// warning), and the workspace is released after the draw if it is larger than HO_SIM_KEEP.
double HO_SIM_BUDGET = 2e9;
const double HO_SIM_KEEP = 5.12e8;
const int HO_HESS_VEC_MIN = 5;      // blocks of tangents (4 or 8 per pass) from this many parameters on
const double HO_HESS_VEC_MEM = 6e8; // bytes of the tables of one pass with blocks of tangents (else one tangent per pass)
const double HO_HESS_MEM = 2.56e8;  // bytes of the tables of the Hessian columns evaluated at the same time
const long HO_SPIN_NS = 50000;      // barrier: spin this long (ns), then sleep
const int HO_DENSE_INDEX = 1 << 24; // prefix offset spaces up to this size get a dense index (else hashed)
const int HO_PAR_CELLS = 20000;     // tables of ho_cond with fewer cells are filled by the calling thread whatever the cores

// Scalar with an unbounded exponent range (value m 2^e, m in [0.5, 1) or 0): the tables of the recursion
// underflow in double for large counts at small rates (th^x / x! below 1e-308). Only the fallback of
// ho_cond / ho_pmf instantiates the recursion with it; just the operations the recursion uses.
struct XD {
  double m; int e;
  XD() : m(0.0), e(0) {}
  XD(double x) : m(0.0), e(0) { if (x != 0.0) m = std::frexp(x, &e); }
  XD(double mm, int ee) : m(mm), e(ee) { if (m != 0.0) { int k; m = std::frexp(m, &k); e += k; } else e = 0; }
};
inline XD operator*(const XD& a, const XD& b) { return XD(a.m * b.m, a.e + b.e); }
inline XD operator*(const XD& a, double b) { return a * XD(b); }
inline XD operator+(const XD& a, const XD& b) {
  if (a.m == 0.0) return b;
  if (b.m == 0.0) return a;
  const XD &hi = a.e >= b.e ? a : b, &lo = a.e >= b.e ? b : a;
  const int d = hi.e - lo.e;
  return d > 64 ? hi : XD(hi.m + std::ldexp(lo.m, -d), hi.e);
}
inline bool is_exact_zero(const XD& x) { return x.m == 0.0; }
const double HO_XD_LO = 1e-270, HO_XD_HI = 1e270;   // tables outside this range are redone in XD
// ratio a / b as a double (b > 0)
inline double xd_ratio(const XD& a, const XD& b) {
  return a.m == 0.0 ? 0.0 : std::ldexp(a.m / b.m, std::max(std::min(a.e - b.e, 5000), -5000));
}

inline int ho_ctz(unsigned x) { return __builtin_ctz(x); }

inline void ho_cpu_relax() {   // spin-wait hint (lets an SMT sibling run)
#if defined(__x86_64__) || defined(__i386__)
  __builtin_ia32_pause();
#elif defined(__aarch64__)
  __asm__ __volatile__("yield");
#endif
}

[[noreturn]] inline void ho_error(const std::string& msg) { throw std::runtime_error("coconots: " + msg); }

double HO_MEM_LIMIT = HO_MEM_CAP;   // the limit ho_check_mem applies (raised by the simulators, see ho_mem_limit)

// a table above the limit (the simulators try a smaller one, see ho_fit_rmax)
struct HoMemError : std::runtime_error { using std::runtime_error::runtime_error; };

inline void ho_check_mem(double bytes, int p, bool atleast = false) {
  if (bytes > HO_MEM_LIMIT)
    throw HoMemError("coconots: the order-" + std::to_string(p) + " recursion needs " + (atleast ? "at least " : "about ") +
                     std::to_string(bytes / 1e9) + " GB for one evaluation, above the cap of " +
                     std::to_string(HO_MEM_LIMIT / 1e9) + " GB (the counts are too large for this order)");
}

// --------------------------------------------------------------- layout
// Coordinate of the prefix c (pd entries) that the recursion at the cells of its
// run uses (pd if the prefix is zero): the first nonzero entry (rule 0), the
// largest (rule 1: Poisson, one term per set) or the smallest positive entry
// (rule 2); ties go to the first. P(x) does not depend on the choice (any
// coordinate with x_j > 0 gives the same value), so only the cells reachable
// under the rule are needed. Chosen by measured speed (see ho_rule_for).
inline int ho_rule(const int* c, int pd, int rule) {
  int j = pd;
  for (int i = 0; i < pd; ++i) {
    if (!c[i]) continue;
    if (j == pd || (rule == 1 ? c[i] > c[j] : rule == 2 && c[i] < c[j])) j = i;
  }
  return j;
}
// Poisson (K = 1): largest; GP: smallest positive for the single windows of the
// covariate path (shortest weight sums), first nonzero for the shared table.
inline int ho_rule_for(int K, bool single) { return K == 1 ? 1 : (single ? 2 : 0); }

// Inner-loop terms of the forward recursion (ho_fwd_run) at the run of length
// len of prefix c: the work estimate by which the levels are cut into work items.
inline double ho_run_work(const int* c, int pd, int rule, int K, int len) {
  const int j = ho_rule(c, pd, rule);
  if (j == pd) return static_cast<double>(len) * std::min(len, K);
  double t = 1.0;
  for (int sub = 0; sub < (1 << (pd - 1)); ++sub) {
    int mn = c[j];
    for (int i = 0, b = 0; i < pd; ++i)
      if (i != j) { if ((sub >> b) & 1) mn = std::min(mn, c[i]); ++b; }
    t += 2.0 * std::min(mn, K);
  }
  return len * t;
}

// Prefix index of a closure whose offset space is too large for a dense array:
// open addressing (linear probing, load <= 1/2) from the prefix offset to its
// run (start, length); size proportional to the closure.
struct HoIndex {
  struct Slot { int32_t key, start; uint8_t len; };
  std::vector<Slot> s;
  int bits = 0, n = 0;
  double bytes() const { return sizeof(Slot) * static_cast<double>(s.size()); }
  uint32_t home(int32_t k) const {
    return static_cast<uint32_t>((static_cast<uint64_t>(static_cast<uint32_t>(k)) * 0x9E3779B97F4A7C15ull) >> (64 - bits));
  }
  void reset(int b) { bits = b; n = 0; s.assign(std::size_t(1) << b, Slot{-1, -1, 0}); }
  const Slot* find(int32_t k) const {
    const uint32_t mask = static_cast<uint32_t>(s.size()) - 1;
    for (uint32_t i = home(k);; i = (i + 1) & mask) {
      if (s[i].key == k) return &s[i];
      if (s[i].key < 0) return 0;
    }
  }
  // run length of prefix k, inserted with length 0 if absent
  uint8_t& at(int32_t k) {
    if (2 * (static_cast<std::size_t>(n) + 1) > s.size()) {
      if (2.0 * bytes() > HO_MEM_LIMIT) ho_error("the index of the recursion exceeds the memory cap");
      std::vector<Slot> old;
      old.swap(s);
      reset(bits + 1);
      for (std::size_t i = 0; i < old.size(); ++i) if (old[i].key >= 0) *slot(old[i].key) = old[i];
    }
    Slot* q = slot(k);
    if (q->key < 0) { q->key = k; ++n; }
    return q->len;
  }
  Slot* slot(int32_t k) {   // slot of k or the empty slot where it goes
    const uint32_t mask = static_cast<uint32_t>(s.size()) - 1;
    uint32_t i = home(k);
    while (s[i].key >= 0 && s[i].key != k) i = (i + 1) & mask;
    return &s[i];
  }
};

// run lengths by dense offset (the single-window scratch arrays)
struct HoDenseLen {
  std::vector<uint8_t>& v;
  uint8_t& at(int32_t k) { return v[k]; }
};

// Dependency closure of observed prefixes: the prefixes needed are those reachable
// from the observed ones by y -> y - k 1_S', S' ⊆ prefix coordinates, j(y) ∈ S'.
// The run of a parent is as long as the longest run of its children (the sets
// with the last coordinate need less). plen (run length by prefix offset, zero
// for absent prefixes on entry; HoDenseLen or HoIndex) gets the run lengths,
// lv[l] the needed prefixes with coordinate sum l (ascending offsets). K:
// largest weight index used (1 for Poisson).
// Only the steps k = 1 are taken: for the rules 0 and 2 the leader j(y) of y - 1_S' is that of y whenever
// y_j >= 2 (the coordinates in S' lose 1 each, those before j are zero, those outside S' are not smaller than
// y_j), so the step k is the step k = 1 repeated k times (the run lengths are passed on along the chain);
// rule 1 has K = 1. The set and the run lengths are those of all steps k = 1..min(mn, K).
// base >= 0: stop with the memory error as soon as base plus the prefixes and cells finished so far (12 and 8
// bytes each) exceed the limit; the run length of a prefix is final when its level is reached.
template <class M>
void ho_close(int pd, const int* ext, const int* pstr, int K, int rule, const int32_t* opo, const int* olen,
              std::size_t n, M& plen, std::vector<std::vector<int32_t> >& lv, double base = -1.0, int ord = 0) {
  int maxlev = 0;
  for (int j = 0; j < pd; ++j) maxlev += ext[j] - 1;
  lv.resize(maxlev + 1);   // (capacity of the inner vectors is kept for the reuse of a layout)
  for (std::size_t l = 0; l < lv.size(); ++l) lv[l].clear();
  int c[HO_MAX_D];
  for (std::size_t i = 0; i < n; ++i) {
    const int po = opo[i];
    uint8_t& lp = plen.at(po);
    if (!lp) {
      int r = po, s = 0;
      for (int j = 0; j < pd; ++j) { s += r / pstr[j]; r %= pstr[j]; }
      lv[s].push_back(po);
    }
    lp = static_cast<uint8_t>(std::max<int>(lp, olen[i]));
  }
  double bytes = 0.0;
  for (int l = maxlev; l >= 1; --l) {
    const std::vector<int32_t>& cur = lv[l];
    for (std::size_t q = 0; q < cur.size(); ++q) {
      const int po = cur[q];
      const uint8_t len = plen.at(po);
      bytes += 12.0 + 8.0 * len;
      if (base >= 0.0 && base + bytes > HO_MEM_LIMIT) ho_check_mem(base + bytes, ord);
      int r = po;
      for (int i = 0; i < pd; ++i) { c[i] = r / pstr[i]; r %= pstr[i]; }
      const int j = ho_rule(c, pd, rule);
      int oth[HO_MAX_D], no = 0;
      for (int i = 0; i < pd; ++i) if (i != j) oth[no++] = i;
      for (int sub = 0; sub < (1 << (pd - 1)); ++sub) {
        int mn = c[j], ss = pstr[j], cnt = 1;
        for (int b = 0; b < pd - 1; ++b)
          if ((sub >> b) & 1) { mn = std::min(mn, c[oth[b]]); ss += pstr[oth[b]]; ++cnt; }
        if (std::min(mn, K) < 1) continue;
        const int par = po - ss;
        uint8_t& lq = plen.at(par);
        if (!lq) lv[l - cnt].push_back(par);
        if (lq < len) lq = len;
      }
    }
  }
  for (int l = 0; l <= maxlev; ++l) std::sort(lv[l].begin(), lv[l].end());
}

// Lower bounds of the number of prefixes of the closure of the window prefix c (K >= 1; for K > 1 the steps k > 1
// are the step k = 1 repeated, see ho_close, so the closure is that of the steps k = 1). Everything counted is
// reached by steps y -> y - 1_S' (S' contains the leader and only coordinates >= 1), and the states counted in
// different terms are different.
// Rules 0 and 2: let j = ho_rule(c) be the leader. Reduce it by 1 in r steps (r = 0..c_j), each step taking along
// any of the other coordinates (they stay >= 0 and the leader stays the leader, since the coordinates that
// precede it are zero or larger, rule 0, and the others are not below it, rule 2): the coordinate i ends at
// c_i - t_i with 0 <= t_i <= min(r, c_i); different (r, t) are different states. The states with r < c_j have
// y_j >= 1 and those of r = c_j (the layer) and of the closure of z0 (= c with c_j = 0, reached at t = 0) have
// y_j = 0, so the count is  sum_{r < c_j} prod_i (min(r, c_i) + 1) + max(layer, bound(z0)).
// Rule 1 (Poisson, K = 1; leader = first maximum): let M = max c, G the g coordinates at M, m the largest of the
// others (0 if none). In g steps, each reducing the next member of G (in index order: the pending ones are at M,
// the done ones at M - 1, others lower, so the leader is the first pending one) and any of the others, the
// members of G come down by 1 each; after tau steps the others stand at c_i - t_i, t_i <= min(tau, c_i). For
// tau = 0 .. g (M - m) - 1 these states have maximum > m (the others stay <= m), all different:
// sum_tau prod_{c_i < M} (min(tau, c_i) + 1) states. After g (M - m) steps all of G stand at m, and the closure
// of that state (maximum <= m, so disjoint from the states counted) is bounded in the same way.
inline double ho_prefix_lower(const int* c0, int pd, int rule) {
  int c[HO_MAX_D];
  for (int i = 0; i < pd; ++i) c[i] = c0[i];
  if (rule == 1) {
    double total = 0.0;
    for (;;) {
      int M = 0;
      for (int i = 0; i < pd; ++i) M = std::max(M, c[i]);
      if (M == 0) return total + 1.0;
      int g = 0, m = 0;
      for (int i = 0; i < pd; ++i) { if (c[i] == M) ++g; else m = std::max(m, c[i]); }
      for (int tau = 0; tau < g * (M - m); ++tau) {
        double t = 1.0;
        for (int i = 0; i < pd; ++i) if (c[i] < M) t *= std::min(tau, c[i]) + 1.0;
        total += t;
      }
      for (int i = 0; i < pd; ++i) if (c[i] == M) c[i] = m;
    }
  }
  const int j = ho_rule(c, pd, rule);
  if (j == pd) return 1.0;
  double n = 0.0;
  for (int r = 0; r < c[j]; ++r) {
    double t = 1.0;
    for (int i = 0; i < pd; ++i) if (i != j) t *= std::min(r, c[i]) + 1.0;
    n += t;
  }
  double layer = 1.0;
  for (int i = 0; i < pd; ++i) if (i != j) layer *= std::min(c[j], c[i]) + 1.0;
  c[j] = 0;
  return n + std::max(layer, ho_prefix_lower(c, pd, rule));
}

struct Layout {
  int d = 0, pd = 0, rl = 0, maxlen = 0, npref = 0;
  bool dense = false;                 // box [0, ext): runs of equal length, no maps (simulators)
  bool hashed = false;                // general: prefix index in hx instead of pstart/plen
  int rule = 0;                       // rule of ho_rule
  int ext[HO_MAX_D] = {0}, pstr[HO_MAX_D] = {0};
  int32_t ncells = 0;
  bool stats = false;                 // tests: also compute the lower bound of the size check (chk_lower)
  double chk = 0, chk_lower = 0;      // bytes of the size check of build, and the lower bound that refuses early
  double work = 0;                    // terms of one pass (ho_run_work; general layouts)
  std::vector<int32_t> pstart, pref;  // general: run start per prefix offset; needed prefixes by level
  std::vector<uint8_t> plen;          // general: run length (0 = prefix not needed)
  HoIndex hx;
  std::vector<int> cpos, clev;        // chunk c = prefix positions cpos[c]..cpos[c+1]-1; level l = chunks clev[l]..
                                      // (a chunk is a work item: about HO_CHUNK_WORK terms, whatever the thread count)
  std::vector<int32_t> wcell, wcnt;   // distinct windows (cell, multiplicity), ascending
  std::vector<std::vector<int32_t> > lvs;   // scratch of build (prefixes by level), kept for reuse
  std::vector<double> wks;                  // scratch of build (work per prefix)
  std::vector<int32_t> kscr, cscr;          // scratch of build (window prefix offsets, cells)
  std::vector<int> oscr;                    // scratch of build (run lengths of the windows)

  // bytes held by the vectors of the layout (capacity, scratch included)
  double cap_bytes() const {
    double b = 4.0 * (pstart.capacity() + pref.capacity() + wcell.capacity() + wcnt.capacity() + cpos.capacity() +
                      clev.capacity()) + plen.capacity() + 8.0 * wks.capacity() + sizeof(HoIndex::Slot) * static_cast<double>(hx.s.capacity());
    for (std::size_t l = 0; l < lvs.size(); ++l) b += 4.0 * lvs[l].capacity();
    return b;
  }

  // drop the scratch of build (a layout kept for later use)
  void trim() {
    lvs = std::vector<std::vector<int32_t> >(); wks = std::vector<double>();
    kscr = std::vector<int32_t>(); cscr = std::vector<int32_t>(); oscr = std::vector<int>();
    pref.shrink_to_fit(); pstart.shrink_to_fit(); plen.shrink_to_fit(); wcell.shrink_to_fit(); wcnt.shrink_to_fit();
    cpos.shrink_to_fit(); clev.shrink_to_fit();
  }

  int poff(int pos) const { return dense ? pos : pref[pos]; }
  // run start and length of prefix po (length 0: not in the closure); H = hashed
  // (a template parameter of the recursions, so the dense lookup has no extra branch)
  template <bool H> void runh(int po, int32_t& st, int& len) const {
    if (H) {
      const HoIndex::Slot* q = hx.find(po);
      if (q) { st = q->start; len = q->len; } else { st = -1; len = 0; }
    } else if (dense) { st = po * rl; len = rl; }
    else { st = pstart[po]; len = plen[po]; }
  }
  void run(int po, int32_t& st, int& len) const {
    if (hashed) runh<true>(po, st, len); else runh<false>(po, st, len);
  }
  void decode(int po, int* c) const {
    for (int j = 0; j < pd; ++j) { c[j] = po / pstr[j]; po -= c[j] * pstr[j]; }
  }
  double bytes() const {
    return 4.0 * (pstart.size() + pref.size() + wcell.size() + wcnt.size() + cpos.size() + clev.size()) +
      plen.size() + hx.bytes();
  }
  int nchunks() const { return static_cast<int>(cpos.size()) - 1; }

  void strides() {
    pd = d - 1;
    if (pd > 0) {
      pstr[pd - 1] = 1;
      for (int j = pd - 2; j >= 0; --j) pstr[j] = pstr[j + 1] * ext[j + 1];
      npref = pstr[0] * ext[0];
    } else npref = 1;
    rl = ext[pd];
  }

  // dense box with the extents e (one window: the corner)
  void set_box(int d_, const int* e) {
    d = d_;
    double cells = 1.0;
    for (int j = 0; j < d; ++j) { ext[j] = e[j]; cells *= e[j]; }
    if (cells * 8.0 > HO_MEM_LIMIT) ho_error("the table of one window exceeds the memory cap");
    strides();
    dense = true; hashed = false;
    ncells = static_cast<int32_t>(cells);
    maxlen = rl;
    cpos.assign(2, 0); cpos[1] = npref;
    clev.assign(2, 0); clev[1] = 1;
    wcell.assign(1, ncells - 1);
    wcnt.assign(1, 1);
  }

  // the tables of one window of the covariate path: needed prefixes po[0..n) (by level) with
  // run lengths len; the scratch arrays pstart/plen are reused (plen is zero between windows)
  void set_window(int d_, const int* win, const int32_t* po, const uint8_t* len, std::size_t n, int maxnpref, int K) {
    d = d_; dense = false; hashed = false; rule = ho_rule_for(K, true);
    for (int j = 0; j < d; ++j) ext[j] = win[j] + 1;
    strides();
    if (static_cast<int>(plen.size()) < maxnpref) { plen.assign(maxnpref, 0); pstart.assign(maxnpref, 0); }
    pref.assign(po, po + n);
    int32_t at = 0;
    maxlen = 0;
    for (std::size_t k = 0; k < n; ++k) {
      plen[po[k]] = len[k]; pstart[po[k]] = at; at += len[k];
      maxlen = std::max<int>(maxlen, len[k]);
    }
    ncells = at;
    cpos.assign(2, 0); cpos[1] = static_cast<int>(n);
    clev.assign(2, 0); clev[1] = 1;
    int key = 0;
    for (int j = 0; j < pd; ++j) key += win[j] * pstr[j];
    wcell.assign(1, pstart[key] + win[pd]);
    wcnt.assign(1, 1);
  }
  void clear_window() { for (std::size_t k = 0; k < pref.size(); ++k) plen[pref[k]] = 0; }

  // closure of nw observed windows of length d_ (row-major) of the order-ord
  // model; K as in ho_close; single: rule of the single windows (simulators). The prefix index is dense
  // while that is small, else hashed (size proportional to the closure). extra:
  // bytes already held by the caller, counted against the memory cap.
  void build(int d_, const int* win, std::size_t nw, int K, int ord, bool single = false, double extra = 0.0) {
    d = d_; dense = false; rule = ho_rule_for(K, single);
    for (int j = 0; j < d; ++j) ext[j] = 1;
    for (std::size_t i = 0; i < nw; ++i)
      for (int j = 0; j < d; ++j) {
        const int v = win[i * d + j];
        if (v < 0) ho_error("negative or missing counts are not supported");
        if (v > MAX_COUNT) count_limit_error(v);
        ext[j] = std::max(ext[j], v + 1);
      }
    strides();
    hashed = npref > HO_DENSE_INDEX;
    std::vector<int32_t>& key = kscr;   // offset of the window prefix
    std::vector<int>& olen = oscr;
    key.resize(nw); olen.resize(nw);
    for (std::size_t i = 0; i < nw; ++i) {
      int po = 0;
      for (int j = 0; j < pd; ++j) po += win[i * d + j] * pstr[j];
      key[i] = po;
      olen[i] = win[i * d + pd] + 1;
    }
    // Refuse at once what the check below would refuse after the closure: the bytes of the closure of the
    // largest window prefix reached by the leader steps alone (ho_prefix_lower) are a lower bound of what that
    // check counts (all runs of the closure have at least the length of the window).
    const double fixed = extra + (hashed ? 0.0 : 5.0 * npref) + 8.0 * nw;
    chk_lower = 0.0;
    if (pd > 0 && (stats || fixed + 8.0 * npref * rl > HO_MEM_LIMIT)) {
      double lp = 0.0, lc = 0.0;
      int c[HO_MAX_D];
      for (std::size_t i = 0; i < nw; ++i) {
        int r = key[i];
        for (int j = 0; j < pd; ++j) { c[j] = r / pstr[j]; r %= pstr[j]; }
        const double n = ho_prefix_lower(c, pd, rule);
        lp = std::max(lp, n);
        lc = std::max(lc, n * olen[i]);
      }
      chk_lower = fixed + 12.0 * lp + 8.0 * lc;
      if (!stats) ho_check_mem(chk_lower, ord, true);
    }
    std::vector<std::vector<int32_t> >& lv = lvs;
    if (hashed) {
      plen.clear(); pstart.clear();
      hx.reset(10);
      ho_close(pd, ext, pstr, K, rule, key.data(), olen.data(), nw, hx, lv, stats ? -1.0 : fixed, ord);
    } else {
      hx = HoIndex();
      plen.assign(npref, 0);
      HoDenseLen m{plen};
      ho_close(pd, ext, pstr, K, rule, key.data(), olen.data(), nw, m, lv, stats ? -1.0 : fixed, ord);
    }
    pref.clear();
    double cells = 0;
    maxlen = 0;
    for (std::size_t l = 0; l < lv.size(); ++l)
      for (std::size_t k = 0; k < lv[l].size(); ++k) {
        pref.push_back(lv[l][k]);
        const int len = hashed ? hx.find(lv[l][k])->len : plen[lv[l][k]];   // (no run starts yet)
        cells += len;
        maxlen = std::max(maxlen, len);
      }
    // everything this layout and one table of doubles on it need, before allocating them
    // (pstart is counted by its final size, 4 npref, not by the size left from an earlier build of a reused layout)
    chk = extra + bytes() - 4.0 * pstart.size() + 4.0 * (hashed ? 0.0 : npref) + 8.0 * (cells + nw) + 8.0 * pref.size();
    if (!stats) ho_check_mem(chk, ord);
    ncells = static_cast<int32_t>(cells);
    int32_t at = 0;
    if (hashed) {
      for (std::size_t k = 0; k < pref.size(); ++k) {
        HoIndex::Slot* q = hx.slot(pref[k]);
        q->start = at; at += q->len;
      }
    } else {
      pstart.assign(npref, -1);
      for (std::size_t k = 0; k < pref.size(); ++k) { pstart[pref[k]] = at; at += plen[pref[k]]; }
    }
    if (single) {   // the single windows are filled serially in level order: no chunks
      work = 0;
      cpos.assign(2, 0); cpos[1] = static_cast<int>(pref.size());
      clev.assign(2, 0); clev[1] = 1;
    } else {
      // chunks of about HO_CHUNK_WORK terms inside every level, at most about
      // HO_LEVEL_CHUNKS per level (the gradient keeps one accumulator per chunk)
      std::vector<double>& wk = wks;
      wk.resize(pref.size());
      int c[HO_MAX_D];
      work = 0;
      for (std::size_t k = 0; k < pref.size(); ++k) {
        int32_t st; int len;
        run(pref[k], st, len);
        decode(pref[k], c);
        wk[k] = ho_run_work(c, pd, rule, K, len);
        work += wk[k];
      }
      cpos.assign(1, 0); clev.assign(1, 0);
      std::size_t k = 0;
      for (std::size_t l = 0; l < lv.size(); ++l) {
        double cw = 0, cum = 0;
        for (std::size_t i = 0; i < lv[l].size(); ++i) cw += wk[k + i];
        cw = std::max(HO_CHUNK_WORK, cw / HO_LEVEL_CHUNKS);
        for (std::size_t i = 0; i < lv[l].size(); ++i, ++k) {
          cum += wk[k];
          if (cum >= cw || i + 1 == lv[l].size()) { cpos.push_back(static_cast<int>(k) + 1); cum = 0; }
        }
        clev.push_back(static_cast<int>(cpos.size()) - 1);
      }
    }
    // distinct windows with multiplicities
    std::vector<int32_t>& cell = cscr;
    cell.resize(nw);
    for (std::size_t i = 0; i < nw; ++i) {
      int32_t st; int len;
      run(key[i], st, len);
      cell[i] = st + win[i * d + pd];
    }
    std::sort(cell.begin(), cell.end());
    wcell.clear(); wcnt.clear();
    for (std::size_t i = 0; i < nw; ) {
      std::size_t j = i + 1;
      while (j < nw && cell[j] == cell[i]) ++j;
      wcell.push_back(cell[i]);
      wcnt.push_back(static_cast<int32_t>(j - i));
      i = j;
    }
  }
};

// Closures of the single windows of the covariate path, built once per problem:
// needed prefixes (by level) and run lengths of window i at off[i]..off[i+1]-1.
struct WinSet {
  std::vector<int32_t> po;
  std::vector<uint8_t> len;
  std::vector<std::size_t> off;
  int maxcells = 0, maxnpref = 0;
  double totcells = 0.0;                 // cells of all windows together
  double bytes() const { return 5.0 * po.size() + 8.0 * off.size(); }

  void build(int d, const int* win, int nw, int K) {
    const int pd = d - 1;
    po.clear(); len.clear();
    off.assign(1, 0);
    maxcells = 0; maxnpref = 0; totcells = 0.0;
    for (int i = 0; i < nw; ++i) {
      double np = 1.0;
      for (int j = 0; j < pd; ++j) np *= win[i * d + j] + 1.0;
      if (np * 5.0 > HO_MEM_LIMIT) ho_error("the index map of one window exceeds the memory cap");
      maxnpref = std::max(maxnpref, static_cast<int>(np));
    }
    std::vector<uint8_t> plen(maxnpref, 0);
    HoDenseLen pm{plen};
    std::vector<std::vector<int32_t> > lv;
    int ext[HO_MAX_D], pstr[HO_MAX_D];
    for (int i = 0; i < nw; ++i) {
      const int* w = win + static_cast<std::size_t>(i) * d;
      for (int j = 0; j < d; ++j) ext[j] = w[j] + 1;
      if (pd > 0) { pstr[pd - 1] = 1; for (int j = pd - 2; j >= 0; --j) pstr[j] = pstr[j + 1] * ext[j + 1]; }
      int key = 0;
      for (int j = 0; j < pd; ++j) key += w[j] * pstr[j];
      const int olen = w[pd] + 1;
      ho_close(pd, ext, pstr, K, ho_rule_for(K, true), &key, &olen, 1, pm, lv);
      double cells = 0;
      for (std::size_t l = 0; l < lv.size(); ++l)
        for (std::size_t k = 0; k < lv[l].size(); ++k) {
          po.push_back(lv[l][k]); len.push_back(plen[lv[l][k]]);
          cells += plen[lv[l][k]];
          plen[lv[l][k]] = 0;
        }
      if (cells * 8.0 > HO_MEM_LIMIT) ho_error("the table of one window exceeds the memory cap");
      maxcells = std::max(maxcells, static_cast<int>(cells));
      totcells += cells;
      if (static_cast<double>(po.size()) * 5.0 > HO_MEM_LIMIT) ho_error("the index structure of the windows exceeds the memory cap");
      off.push_back(po.size());
    }
  }
};

// ------------------------------------------------------- wavefront driver
// body(chunk) for all chunks of level 0, then level 1, ... (reverse: from the
// top level down); the chunks of one level are independent. A level with
// several chunks is shared by the threads; a run of levels with at most one
// chunk each is one item for one thread (no barrier inside). Threads: at most
// the largest number of chunks of a level and one per HO_THREAD_WORK terms of
// the pass, so small problems run on the calling thread. Dense layouts run in order.
// The threads live for the whole pass and meet at a barrier after every step
// (spinning about HO_SPIN_NS, then sleeping, so that waiting threads do not take
// the processors of working ones when there are more threads than free
// processors); errors are re-raised on the caller.
template <class F>
void ho_waves_c(const std::vector<int>& clev, double wwork, bool dense, bool rev, int cores, F body) {
  const int nlev = static_cast<int>(clev.size()) - 1;
  auto lev = [&](int s) { return rev ? nlev - 1 - s : s; };
  auto nch = [&](int s) { return clev[lev(s) + 1] - clev[lev(s)]; };
  int maxch = 1;
  for (int s = 0; s < nlev; ++s) maxch = std::max(maxch, nch(s));
  const int nthreads = dense ? 1 : resolve_threads(static_cast<int>(std::min<double>(maxch, wwork / HO_THREAD_WORK)), cores);
  if (nthreads <= 1) {
    for (int s = 0; s < nlev; ++s)
      for (int ch = clev[lev(s)]; ch < clev[lev(s) + 1]; ++ch) body(ch);
    return;
  }
  std::vector<int> stp;   // step k: levels (in pass order) stp[k]..stp[k+1]-1
  for (int s = 0; s < nlev; ++s) if (s == 0 || nch(s) > 1 || nch(s - 1) > 1) stp.push_back(s);
  stp.push_back(nlev);
  const int nst = static_cast<int>(stp.size()) - 1;
  std::vector<std::atomic<int> > nxt(nst);
  for (int k = 0; k < nst; ++k) nxt[k].store(0);
  std::atomic<int> arrived(0), nt(nthreads);   // nt: threads taking part (fewer if one cannot be started)
  std::atomic<bool> failed(false);
  std::mutex mtx, bm;
  std::condition_variable bcv;
  std::string msg;
  auto work = [&](int) {
    for (int k = 0; k < nst; ++k) {
      const int s0 = stp[k], n = nch(s0) > 1 ? nch(s0) : 1;
      try {
        int i;
        while (!failed.load() && (i = nxt[k].fetch_add(1)) < n) {
          if (n > 1) body(clev[lev(s0)] + i);
          else for (int s = s0; s < stp[k + 1]; ++s)
            for (int ch = clev[lev(s)]; ch < clev[lev(s) + 1]; ++ch) body(ch);
        }
      } catch (const std::exception& e) {
        std::lock_guard<std::mutex> lock(mtx);
        if (msg.empty()) msg = e.what();
        failed.store(true);
      } catch (...) { failed.store(true); }
      if (k + 1 == nst) break;   // the join is the last barrier
      if (arrived.fetch_add(1) + 1 == nt.load() * (k + 1)) {   // last one: wake the sleepers
        std::lock_guard<std::mutex> lock(bm);
        bcv.notify_all();
        continue;
      }
      auto done = [&] { return arrived.load() >= nt.load() * (k + 1); };
      const auto t0 = std::chrono::steady_clock::now();
      for (int spin = 1; !done(); ++spin) {
        ho_cpu_relax();
        if (!(spin & 63) && std::chrono::steady_clock::now() - t0 > std::chrono::nanoseconds(HO_SPIN_NS)) {
          std::unique_lock<std::mutex> lock(bm);
          bcv.wait(lock, done);
          break;
        }
      }
    }
  };
  std::vector<std::thread> pool;
  pool.reserve(nthreads - 1);
  try {
    for (int k = 1; k < nthreads; ++k) pool.emplace_back(work, k);
  } catch (...) {
    nt.store(1 + static_cast<int>(pool.size()));   // no worker passes the first barrier before work(0) arrives
  }
  work(0);
  for (std::size_t k = 0; k < pool.size(); ++k) pool[k].join();
  if (failed.load()) ho_error(msg.empty() ? "a worker thread failed" : msg);
}

template <class F>
void ho_waves(const Layout& L, bool rev, int cores, F body) { ho_waves_c(L.clev, L.work, L.dense, rev, cores, body); }

#if defined(__GNUC__)
# define HO_NOINLINE __attribute__((noinline))
#else
# define HO_NOINLINE
#endif

const int HO_FWD_BLOCK = 8;   // columns of the run held in registers by ho_fwd_blocks

// ho_fwd_run for few columns xa..xs-1: blocks of HO_FWD_BLOCK columns held in registers over all terms (sub, k)
// (separate from the pass over the columns, which is what the long runs of the fills use).
template <class S, bool H>
HO_NOINLINE void ho_fwd_blocks(const Layout& L, int po, const S* th, const S* w, int K, S* P, int xa, int xs, S* out, int pd,
                               const int* mk, const int* mn, const int* ss, double inv) {
  // for every column the terms are added in the order (sub, k), a0 term then a1 term, as in a pass over the whole run
  for (int x0 = xa; x0 < xs; x0 += HO_FWD_BLOCK) {
    const int nb = std::min(HO_FWD_BLOCK, xs - x0);
    S a[HO_FWD_BLOCK];
    for (int i = 0; i < HO_FWD_BLOCK; ++i) a[i] = S(0.0);
    for (int sub = 0; sub < (1 << (pd - 1)); ++sub) {
      const int mask0 = mk[sub], mask1 = mask0 | (1 << pd);
      if (is_exact_zero(th[mask0]) && is_exact_zero(th[mask1])) continue;
      const int m = std::min(mn[sub], K);
      for (int k = 1; k <= m; ++k) {
        int32_t rs; int rlen;
        L.template runh<H>(po - k * ss[sub], rs, rlen);
        const S* R = P + rs + x0;
        const S a0 = th[mask0] * w[k], a1 = th[mask1] * w[k];
        if (nb == HO_FWD_BLOCK && x0 >= k) {
          for (int i = 0; i < HO_FWD_BLOCK; ++i) { a[i] = a[i] + a0 * R[i]; a[i] = a[i] + a1 * R[i - k]; }
        } else {
          for (int i = 0; i < nb; ++i) {
            a[i] = a[i] + a0 * R[i];
            if (x0 + i >= k) a[i] = a[i] + a1 * R[i - k];
          }
        }
      }
    }
    for (int i = 0; i < nb; ++i) out[x0 + i] = a[i] * inv;
  }
}

// ------------------------------------------------------- Panjer recursion
// Forward: the run of prefix po. Coordinate j = ho_rule(prefix); sets S = {j} ∪ sub
// (sub ⊆ the other prefix coordinates), with and without the last coordinate.
// acc has room for the run. Columns xa..xb-1 of the run only (the earlier ones must be filled). blocks: for a
// few columns (the draw of ho_cond), their sums are kept in registers over all terms instead of acc.
template <class S, bool H>
void ho_fwd_run(const Layout& L, int po, const S* th, const S* w, int K, S* P, S* acc, int xa = 0, int xb = 0x7fffffff,
                bool blocks = false) {
  const int pd = L.pd;
  int c[HO_MAX_D];
  L.decode(po, c);
  int32_t st; int len;
  L.template runh<H>(po, st, len);
  S* out = P + st;
  xb = std::min(xb, len);   // columns xa..xb-1 of the run (earlier columns are already filled)
  if (xa >= xb) return;
  const int j = ho_rule(c, pd, L.rule);
  const S t5 = th[1 << pd];
  const bool zero = is_exact_zero(t5);
  if (j == pd) {                       // zero prefix: one-dimensional recursion
    int x = xa;
    if (x == 0) { out[0] = S(1.0); x = 1; }
    for (; x < xb; ++x) {
      S a = S(0.0);
      if (!zero) {
        const int m = std::min(x, K);
        for (int k = 1; k <= m; ++k) a = a + w[k] * out[x - k];
      }
      out[x] = t5 * a * (1.0 / x);
    }
    return;
  }
  // With a zero rate of the component that has no lag (t5), the run coordinate is at most the sum of the
  // prefix, so the cells beyond are exactly zero (every term of the recursion is zero there): not computed.
  int xs = xb;
  if (zero) {
    int sm = 0;
    for (int i = 0; i < pd; ++i) sm += c[i];
    xs = std::min(xb, sm + 1);
    for (int x = std::max(xs, xa); x < xb; ++x) out[x] = S(0.0);
    if (xa >= xs) return;
  }
  int oth[HO_MAX_D], no = 0;
  for (int i = 0; i < pd; ++i) if (i != j) oth[no++] = i;
  int mn[8], ss[8], mk[8];
  mn[0] = c[j];
  ss[0] = L.pstr[j];
  mk[0] = 1 << j;
  for (int sub = 1; sub < (1 << (pd - 1)); ++sub) {
    const int b = oth[ho_ctz(sub)], rest = sub & (sub - 1);
    mn[sub] = std::min(mn[rest], c[b]);
    ss[sub] = ss[rest] + L.pstr[b];
    mk[sub] = mk[rest] | (1 << b);
  }
  const double inv = 1.0 / c[j];
  if (blocks) { ho_fwd_blocks<S, H>(L, po, th, w, K, P, xa, xs, out, pd, mk, mn, ss, inv); return; }
  {
    // one pass over the columns per term (the lookup of a term is amortized over the columns)
    for (int x = xa; x < xs; ++x) acc[x] = S(0.0);
    for (int sub = 0; sub < (1 << (pd - 1)); ++sub) {
      const int mask0 = mk[sub], mask1 = mask0 | (1 << pd);
      if (is_exact_zero(th[mask0]) && is_exact_zero(th[mask1])) continue;
      const int m = std::min(mn[sub], K);
      for (int k = 1; k <= m; ++k) {
        int32_t rs; int rlen;
        L.template runh<H>(po - k * ss[sub], rs, rlen);
        const S* R = P + rs;
        const S a0 = th[mask0] * w[k], a1 = th[mask1] * w[k];
        for (int x = xa; x < xs; ++x) acc[x] = acc[x] + a0 * R[x];
        for (int x = std::max(k, xa); x < xs; ++x) acc[x] = acc[x] + a1 * R[x - k];
      }
    }
    for (int x = xa; x < xs; ++x) out[x] = acc[x] * inv;
    return;
  }
}

// One child (S, k) of a run in the backward pass: its table, coefficients and the lengths of the two sums.
const int HO_BWD_BLOCK = 4;
template <class S>
struct BwdChild {
  const S* B;
  int k, mask0, mask1, n0, n1;
  double inv;
  S a0, a1, D0, D1;
};

// bar[x] += a0 B[x] + a1 B[x + k] and the sums D0 = sum B[x] Py[x] (x < n0), D1 = sum B[x + k] Py[x] (x < n1)
// for the NB children q[0..NB): over the common range of x with all NB terms, then the rest.
template <class S, int NB>
void ho_bwd_block_n(BwdChild<S>* q, int len, const S* Py, S* bar) {
  const S* B[NB]; S a0[NB], a1[NB], D0[NB], D1[NB]; int k[NB], n0[NB], n1[NB];
  int nc = len, nm = 0;
  for (int j = 0; j < NB; ++j) {
    B[j] = q[j].B; a0[j] = q[j].a0; a1[j] = q[j].a1; k[j] = q[j].k; n0[j] = q[j].n0; n1[j] = q[j].n1;
    D0[j] = S(0.0); D1[j] = S(0.0);
    nc = std::min(nc, std::min(n0[j], n1[j]));
    nm = std::max(nm, std::max(n0[j], n1[j]));
  }
  int x = 0;
  for (; x < nc; ++x) {
    S b = bar[x];
    const S py = Py[x];
    for (int j = 0; j < NB; ++j) {
      b = b + a0[j] * B[j][x]; D0[j] = D0[j] + B[j][x] * py;
      b = b + a1[j] * B[j][x + k[j]]; D1[j] = D1[j] + B[j][x + k[j]] * py;
    }
    bar[x] = b;
  }
  for (; x < nm; ++x) {
    S b = bar[x];
    const S py = Py[x];
    for (int j = 0; j < NB; ++j) {
      if (x < n0[j]) { b = b + a0[j] * B[j][x]; D0[j] = D0[j] + B[j][x] * py; }
      if (x < n1[j]) { b = b + a1[j] * B[j][x + k[j]]; D1[j] = D1[j] + B[j][x + k[j]] * py; }
    }
    bar[x] = b;
  }
  for (int j = 0; j < NB; ++j) { q[j].D0 = D0[j]; q[j].D1 = D1[j]; }
}
// Plain doubles: one child at a time, the loops as they were before blocks (the compiler vectorizes them with
// ordered sums; blocks would change which products are fused with the sums, in the last digits).
inline void ho_bwd_block_double(BwdChild<double>* q, int n, const double* Py, double* bar) {
  for (int j = 0; j < n; ++j) {
    const double* B = q[j].B;
    const double a0 = q[j].a0, a1 = q[j].a1;
    const int k = q[j].k, n0 = q[j].n0, n1 = q[j].n1;
    double D0 = 0.0, D1 = 0.0;
    for (int x = 0; x < n0; ++x) { bar[x] = bar[x] + a0 * B[x]; D0 = D0 + B[x] * Py[x]; }
    for (int x = 0; x < n1; ++x) { bar[x] = bar[x] + a1 * B[x + k]; D1 = D1 + B[x + k] * Py[x]; }
    q[j].D0 = D0; q[j].D1 = D1;
  }
}
template <class S>
void ho_bwd_block(BwdChild<S>* q, int n, int len, const S* Py, S* bar) {
  switch (n) {
  case 4: ho_bwd_block_n<S, 4>(q, len, Py, bar); break;
  case 3: ho_bwd_block_n<S, 3>(q, len, Py, bar); break;
  case 2: ho_bwd_block_n<S, 2>(q, len, Py, bar); break;
  case 1: ho_bwd_block_n<S, 1>(q, len, Py, bar); break;
  default: break;
  }
}
template <>
inline void ho_bwd_block<double>(BwdChild<double>* q, int n, int, const double* Py, double* bar) {
  ho_bwd_block_double(q, n, Py, bar);
}

// Backward: adjoint of the run of prefix po, pulled from the runs above it: the
// children x = y + k 1_S (S a set of prefix coordinates) that are in the closure
// and whose rule coordinate lies in S. P holds forward values and is overwritten
// by the adjoints (children are final). acc = [d/d theta_mask (2^d) | d/d w_k
// (k = 0..K)]; sign weights the seed (+1 numerator table, -1 denominator table).
template <class S, bool H>
void ho_bwd_run(const Layout& L, int po, const S* th, const S* w, int K, S* P, S* bar, S* acc,
                double sign) {
  const int pd = L.pd, nth = 1 << L.d;
  int c[HO_MAX_D];
  L.decode(po, c);
  int32_t st; int len;
  L.template runh<H>(po, st, len);
  S* Py = P + st;
  for (int x = 0; x < len; ++x) bar[x] = S(0.0);
  std::size_t wi = std::lower_bound(L.wcell.begin(), L.wcell.end(), st) - L.wcell.begin();
  while (wi < L.wcell.size() && L.wcell[wi] < st + len) {
    const int x = L.wcell[wi] - st;
    bar[x] = bar[x] + (sign * L.wcnt[wi]) / Py[x];
    ++wi;
  }
  const int jy = ho_rule(c, pd, L.rule);
  // The children (S, k), in the order of the loops over S and k, are handled in blocks of HO_BWD_BLOCK: the
  // sums D0, D1 of the members are independent chains (each keeps its order of terms) and bar[x] receives the
  // terms of the members in the same order as without blocks, so the results are those of one child at a time
  // (for the tangent types of the Hessian; plain doubles go through one child at a time, ho_bwd_block_double).
  BwdChild<S> blk[HO_BWD_BLOCK];
  int nbk = 0;
  auto flush = [&]() {
    ho_bwd_block<S>(blk, nbk, len, Py, bar);
    for (int j = 0; j < nbk; ++j) {
      const BwdChild<S>& q = blk[j];
      acc[q.mask0] = acc[q.mask0] + (w[q.k] * q.inv) * q.D0;
      acc[q.mask1] = acc[q.mask1] + (w[q.k] * q.inv) * q.D1;
      acc[nth + q.k] = acc[nth + q.k] + (th[q.mask0] * q.inv) * q.D0 + (th[q.mask1] * q.inv) * q.D1;
    }
    nbk = 0;
  };
  for (int sm = 1; sm < (1 << pd); ++sm) {
    if (L.rule == 0 && !(sm & ((2 << jy) - 1))) continue;   // first-nonzero rule: min S <= j(y)
    int rm = K, ss = 0;
    for (int i = 0; i < pd; ++i)
      if ((sm >> i) & 1) { rm = std::min(rm, L.ext[i] - 1 - c[i]); ss += L.pstr[i]; }
    const int mask0 = sm, mask1 = sm | (1 << pd);
    for (int k = 1; k <= rm; ++k) {
      int32_t ys; int ylen;
      L.template runh<H>(po + k * ss, ys, ylen);
      if (ylen == 0) continue;           // child prefix not in the closure
      int xc[HO_MAX_D];
      for (int i = 0; i < pd; ++i) xc[i] = c[i] + (((sm >> i) & 1) ? k : 0);
      const int js = ho_rule(xc, pd, L.rule);
      if (!((sm >> js) & 1)) continue;   // the child recurses on a coordinate outside S
      BwdChild<S>& q = blk[nbk++];
      q.B = P + ys; q.k = k; q.mask0 = mask0; q.mask1 = mask1;
      q.inv = 1.0 / xc[js];
      q.a0 = th[mask0] * w[k] * q.inv; q.a1 = th[mask1] * w[k] * q.inv;
      q.n0 = std::min(len, ylen); q.n1 = std::min(len, ylen - k);
      if (nbk == HO_BWD_BLOCK) flush();
    }
  }
  flush();
  if (jy == pd) {                      // children inside the run (set {last}): top-down
    const int m5 = 1 << pd;
    for (int x = len - 1; x >= 0; --x) {
      S a = S(0.0);
      const int m = std::min(K, len - 1 - x);
      for (int k = 1; k <= m; ++k) {
        const S f = bar[x + k] * (1.0 / (x + k));
        a = a + w[k] * f;
        acc[nth + k] = acc[nth + k] + th[m5] * f * Py[x];
      }
      bar[x] = bar[x] + th[m5] * a;
      acc[m5] = acc[m5] + Py[x] * a;
    }
  }
  for (int x = 0; x < len; ++x) Py[x] = bar[x];
}

template <class S>
void ho_fill(const Layout& L, const S* th, const S* w, int K, S* P, int nthreads) {
  ho_waves(L, false, nthreads, [&](int ch) {
    std::vector<S> acc(L.maxlen);
    for (int k = L.cpos[ch]; k < L.cpos[ch + 1]; ++k)
      if (L.hashed) ho_fwd_run<S, true>(L, L.poff(k), th, w, K, P, acc.data());
      else ho_fwd_run<S, false>(L, L.poff(k), th, w, K, P, acc.data());
  });
}

// On entry P holds the forward values; on exit the adjoints. g = [d/d theta |
// d/d w], accumulated per chunk and summed in chunk order (independent of the
// number of threads).
template <class S>
void ho_backward(const Layout& L, const S* th, const S* w, int K, S* P, double sign, int nthreads,
                 std::vector<S>& g) {
  const int nacc = (1 << L.d) + K + 1;
  std::vector<S> part(static_cast<std::size_t>(L.nchunks()) * nacc);
  ho_waves(L, true, nthreads, [&](int ch) {
    std::vector<S> bar(L.maxlen), acc(nacc, S(0.0));   // acc local: no false sharing between chunks
    for (int k = L.cpos[ch + 1] - 1; k >= L.cpos[ch]; --k)   // children (larger offsets) first
      if (L.hashed) ho_bwd_run<S, true>(L, L.poff(k), th, w, K, P, bar.data(), acc.data(), sign);
      else ho_bwd_run<S, false>(L, L.poff(k), th, w, K, P, bar.data(), acc.data(), sign);
    std::copy(acc.begin(), acc.end(), part.begin() + static_cast<std::ptrdiff_t>(ch) * nacc);
  });
  g.assign(nacc, S(0.0));
  for (int ch = 0; ch < L.nchunks(); ++ch)
    for (int i = 0; i < nacc; ++i) g[i] = g[i] + part[static_cast<std::size_t>(ch) * nacc + i];
}

template <class S>
S ho_logsum(const Layout& L, const S* P) {
  S s = S(0.0);
  for (std::size_t i = 0; i < L.wcell.size(); ++i) s = s + static_cast<double>(L.wcnt[i]) * log(P[L.wcell[i]]);
  return s;
}

// Log-likelihood sum log q over the windows of (L1, L0); with gth (size
// 2^{p+1}) and gw (size K+1) also its gradient with respect to the component
// rates theta (by mask) and the weights w.
template <class S>
S ho_pair(const Layout& L1, const Layout& L0, int p, const S* theta, const S* w, int K, S* P1, S* P0,
          int nt, bool wantg, std::vector<S>* gth, std::vector<S>* gw) {
  const int top = 1 << p;
  std::vector<S> m(top, S(0.0));
  for (int T = 1; T < top; ++T) m[T] = theta[T] + theta[T | top];
  ho_fill<S>(L1, theta, w, K, P1, nt);
  ho_fill<S>(L0, m.data(), w, K, P0, nt);
  double N = 0.0;
  for (std::size_t i = 0; i < L1.wcnt.size(); ++i) N += L1.wcnt[i];
  const S val = ho_logsum<S>(L1, P1) - ho_logsum<S>(L0, P0) - N * theta[top];
  if (!wantg) return val;
  std::vector<S> g1, g0;
  ho_backward<S>(L1, theta, w, K, P1, 1.0, nt, g1);
  ho_backward<S>(L0, m.data(), w, K, P0, -1.0, nt, g0);
  gth->assign(2 * top, S(0.0));
  for (int s = 0; s < 2 * top; ++s) (*gth)[s] = g1[s];
  for (int T = 1; T < top; ++T) { (*gth)[T] = (*gth)[T] + g0[T]; (*gth)[T | top] = (*gth)[T | top] + g0[T]; }
  (*gth)[top] = (*gth)[top] - N;
  gw->assign(K + 1, S(0.0));
  for (int k = 1; k <= K; ++k) (*gw)[k] = g1[2 * top + k] + g0[top + k];
  return val;
}

// Order 1: the window (x_{t-1}, x_t) = (y, x) is the sum of three independent components with
// the rates th[1] (lag only), th[3] (shared) and th[2] (new only), so that
// q = exp(-th[2]) sum_r A(y-r) B(r) D(x-r) / M(y), with the scaled one-dimensional tables A, B, D
// of th[1], th[3], th[2] and M of th[1] + th[3] (Panjer recursion of the zero prefix above). No
// two-dimensional table: the cost per window is quadratic, not cubic, in the counts.
template <class S>
void ho_pan1(const S& th, const S* w, int K, int n, S* out) {
  out[0] = S(1.0);
  for (int x = 1; x <= n; ++x) {
    S a = S(0.0);
    const int m = std::min(x, K);
    for (int k = 1; k <= m; ++k) a = a + w[k] * out[x - k];
    out[x] = th * a * (1.0 / x);
  }
}
// Adjoint of ho_pan1: bar (adjoint of out) is consumed; gth and gw (size K + 1) accumulate.
template <class S>
void ho_pan1_adj(const S& th, const S* w, int K, int n, const S* out, S* bar, S& gth, S* gw) {
  for (int x = n; x >= 1; --x) {
    const S f = bar[x] * (1.0 / x);
    const int m = std::min(x, K);
    S a = S(0.0);
    for (int k = 1; k <= m; ++k) {
      a = a + w[k] * out[x - k];
      bar[x - k] = bar[x - k] + th * w[k] * f;
      gw[k] = gw[k] + th * out[x - k] * f;
    }
    gth = gth + a * f;
  }
}
// log q of the window (y, x); scratch: 8 * (max(x, y) + 1) values. With wantg: gth (size 4, by
// mask) and gw (size K + 1) are overwritten by the gradient with respect to th and w.
template <class S>
S ho_term1(int y, int x, const S* th, const S* w, int K, std::vector<S>& sc, bool wantg, S* gth, S* gw) {
  const int n1 = std::max(x, y) + 1, m = std::min(x, y);
  if (static_cast<int>(sc.size()) < 8 * n1) sc.resize(8 * n1);
  S *A = &sc[0], *B = A + n1, *D = B + n1, *M = D + n1;
  const S thM = th[1] + th[3];
  ho_pan1<S>(th[1], w, K, y, A);
  ho_pan1<S>(th[3], w, K, m, B);
  ho_pan1<S>(th[2], w, K, x, D);
  ho_pan1<S>(thM, w, K, y, M);
  S sum = S(0.0);
  for (int r = 0; r <= m; ++r) sum = sum + A[y - r] * B[r] * D[x - r];
  const S val = log(sum) - log(M[y]) - th[2];
  if (!wantg) return val;
  S *bA = M + n1, *bB = bA + n1, *bD = bB + n1, *bM = bD + n1;
  for (int i = 0; i < 4 * n1; ++i) bA[i] = S(0.0);
  const S is = 1.0 / sum;
  for (int r = 0; r <= m; ++r) {
    bA[y - r] = bA[y - r] + B[r] * D[x - r] * is;
    bB[r] = bB[r] + A[y - r] * D[x - r] * is;
    bD[x - r] = bD[x - r] + A[y - r] * B[r] * is;
  }
  bM[y] = S(0.0) - 1.0 / M[y];
  for (int k = 0; k < 4; ++k) gth[k] = S(0.0);
  for (int k = 0; k <= K; ++k) gw[k] = S(0.0);
  S gM = S(0.0);
  ho_pan1_adj<S>(th[1], w, K, y, A, bA, gth[1], gw);
  ho_pan1_adj<S>(th[3], w, K, m, B, bB, gth[3], gw);
  ho_pan1_adj<S>(th[2], w, K, x, D, bD, gth[2], gw);
  ho_pan1_adj<S>(thM, w, K, y, M, bM, gM, gw);
  gth[1] = gth[1] + gM;
  gth[3] = gth[3] + gM;
  gth[2] = gth[2] - 1.0;
  return val;
}

// ------------------------------------------------------- rates and weights
// Lag sets (masks over lags, bit l-1 <-> lag l) by size, then lexicographic.
std::vector<int> ho_lagsets_vec(int p) {
  std::vector<int> v;
  for (int m = 1; m < (1 << p); ++m) v.push_back(m);
  auto lex_less = [p](int a, int b) {
    for (int l = 0; l < p; ++l) {
      const int ba = (a >> l) & 1, bb = (b >> l) & 1;
      if (ba != bb) return ba > bb;   // the set containing the smaller element first
    }
    return false;
  };
  std::sort(v.begin(), v.end(), [&](int a, int b) {
    const int pa = __builtin_popcount(a), pb = __builtin_popcount(b);
    if (pa != pb) return pa < pb;
    return lex_less(a, b);
  });
  return v;
}

// Unit rates c (lambda = 1) by mask from the lag-set coefficients alpha.
template <class S>
void ho_rates_alpha(int p, const S* alpha, std::vector<S>& c) {
  const int top = 1 << p;
  c.assign(2 * top, S(0.0));
  const std::vector<int> ls = ho_lagsets_vec(p);
  S sum = 0.0;
  for (std::size_t i = 0; i < ls.size(); ++i) sum = sum + alpha[i];
  const S mu = 1.0 / (1.0 - sum);
  c[top] = S(1.0);
  for (std::size_t i = 0; i < ls.size(); ++i) {
    int m = top;
    for (int l = 1; l <= p; ++l)
      if ((ls[i] >> (l - 1)) & 1) m |= 1 << (p - l);
    c[m] = alpha[i] * mu;
  }
  for (int T = top - 1; T >= 1; --T) c[T] = c[T << 1] + c[(T << 1) | 1] - c[T | top];
}

// Rates scaled by 1 - sum(alpha): c'_m = (1 - sum(alpha)) c_m (c'_top = 1 - sum(alpha), the others affine in
// alpha). The components have the means mu c'_m with the stationary mean mu = lambda / (1 - sum(alpha)); the
// likelihood is smooth in (mu, alpha) up to the unit root sum(alpha) = 1, where (lambda, alpha) is singular
// (lambda = mu (1 - sum(alpha)) -> 0 against the factor 1 / (1 - sum(alpha)) of c). (Not clamped at 0, as
// ho_rates_alpha: a clamp would drop the derivative of a rate that is 0 up to rounding, an active constraint.)
template <class S>
void ho_rates_alpha_mu(int p, const S* alpha, std::vector<S>& c) {
  const int top = 1 << p;
  c.assign(2 * top, S(0.0));
  const std::vector<int> ls = ho_lagsets_vec(p);
  S sum = 0.0;
  for (std::size_t i = 0; i < ls.size(); ++i) sum = sum + alpha[i];
  c[top] = 1.0 - sum;
  for (std::size_t i = 0; i < ls.size(); ++i) {
    int m = top;
    for (int l = 1; l <= p; ++l)
      if ((ls[i] >> (l - 1)) & 1) m |= 1 << (p - l);
    c[m] = alpha[i];
  }
  for (int T = top - 1; T >= 1; --T) c[T] = c[T << 1] + c[(T << 1) | 1] - c[T | top];
}

// Unit rates for the density and the simulators: rounding in the differences of ho_rates_alpha can leave rates
// that are 0 in exact arithmetic slightly negative (alpha sum near 1, coefficients on the boundary); the admissibility
// check accepts them, a negative Poisson/GP rate in the recursion gives negative probabilities, so they are set to 0.
inline void ho_clamp_rates(std::vector<double>& c) {
  for (std::size_t i = 0; i < c.size(); ++i) if (c[i] < 0.0) c[i] = 0.0;
}

// Unit rates from the fractions u_T, T = 1..2^p-1 (flow system
// m = (I - K(u))^{-1} e_{p}, theta_{T+} = u_T m_T, theta_T = (1-u_T) m_T);
// u_T = expit(z_T) if logistic, else u_T = z_T.
template <class S>
void ho_rates_flow(int p, const S* z, std::vector<S>& c, bool logistic) {
  const int top = 1 << p, n = top - 1;
  std::vector<S> u(top), A(static_cast<std::size_t>(n) * n), r(n), x(n);
  for (int T = 1; T < top; ++T) u[T] = logistic ? 1.0 / (1.0 + exp(-z[T - 1])) : z[T - 1];
  for (int i = 0; i < n; ++i) A[static_cast<std::size_t>(i) * n + i] = S(1.0);
  for (int T = 1; T < top; ++T) {
    const int a = (T >> 1) | (1 << (p - 1)), b = T >> 1;
    A[static_cast<std::size_t>(a - 1) * n + (T - 1)] = A[static_cast<std::size_t>(a - 1) * n + (T - 1)] - u[T];
    if (b) A[static_cast<std::size_t>(b - 1) * n + (T - 1)] = A[static_cast<std::size_t>(b - 1) * n + (T - 1)] - (1.0 - u[T]);
  }
  r[(1 << (p - 1)) - 1] = S(1.0);
  for (int k = 0; k < n; ++k) {
    int piv = k;
    double best = std::fabs(coco_ad::value_of(A[static_cast<std::size_t>(k) * n + k]));
    for (int i = k + 1; i < n; ++i) {
      const double v = std::fabs(coco_ad::value_of(A[static_cast<std::size_t>(i) * n + k]));
      if (v > best) { best = v; piv = i; }
    }
    if (piv != k) {
      for (int j = 0; j < n; ++j) std::swap(A[static_cast<std::size_t>(k) * n + j], A[static_cast<std::size_t>(piv) * n + j]);
      std::swap(r[k], r[piv]);
    }
    for (int i = k + 1; i < n; ++i) {
      const S f = A[static_cast<std::size_t>(i) * n + k] / A[static_cast<std::size_t>(k) * n + k];
      for (int j = k; j < n; ++j)
        A[static_cast<std::size_t>(i) * n + j] = A[static_cast<std::size_t>(i) * n + j] - f * A[static_cast<std::size_t>(k) * n + j];
      r[i] = r[i] - f * r[k];
    }
  }
  for (int i = n - 1; i >= 0; --i) {
    S s = r[i];
    for (int j = i + 1; j < n; ++j) s = s - A[static_cast<std::size_t>(i) * n + j] * x[j];
    x[i] = s / A[static_cast<std::size_t>(i) * n + i];
  }
  c.assign(2 * top, S(0.0));
  c[top] = S(1.0);
  for (int T = 1; T < top; ++T) {
    c[T | top] = u[T] * x[T - 1];
    c[T] = (1.0 - u[T]) * x[T - 1];
  }
}

// w_k = k B_eta(k), k = 1..K (w[0] unused); Poisson: w_1 = 1 only.
template <class S>
void ho_borel(const S& eta, int K, bool gp, std::vector<S>& w) {
  w.assign(std::max(K, 1) + 1, S(0.0));
  if (!gp) { w[1] = S(1.0); return; }
  if (is_zero_value(eta)) {
    // the log form is singular at eta = 0: w_k = k^(k-1) / (k-1)! eta^(k-1) exp(-k eta) by products
    // (values w_1 = 1, w_k = 0 otherwise; the derivatives in eta are exact)
    S pw = S(1.0);
    for (int k = 1; k <= K; ++k) {
      w[k] = std::exp((k - 1) * std::log(static_cast<double>(k)) - std::lgamma(static_cast<double>(k))) *
        (pw * exp(eta * (-static_cast<double>(k))));
      pw = pw * eta;
    }
    return;
  }
  for (int k = 1; k <= K; ++k) {
    const S t = eta * static_cast<double>(k);
    w[k] = exp(-t + static_cast<double>(k - 1) * log(t) - std::lgamma(static_cast<double>(k)));
  }
}

// ------------------------------------------------------------ the problem
struct HOProblem {
  int p, nterms, K;
  std::vector<int> win, lag;           // nterms windows (p+1) and lag windows (p), row-major
  Layout L1, L0;                       // constant-rate closures (built at the first use)
  WinSet W1, W0;                       // covariate path: closure of every window (built at the first use)
  int built, builtw;                   // weight index K of the structures built (-1: not built)
  std::vector<std::vector<double> > dbuf;   // value buffers reused between double evaluations

  HOProblem(const std::vector<int>& data, int p_) : p(p_), built(-1), builtw(-1) {
    const int T = static_cast<int>(data.size());
    nterms = T - p;
    K = 0;
    for (int i = 0; i < T; ++i) {
      if (data[i] < 0) ho_error("negative or missing counts are not supported");
      if (data[i] > MAX_COUNT) count_limit_error(data[i]);
      K = std::max(K, data[i]);
    }
    if (nterms < 1) ho_error("The series is too short for this order");
    win.resize(static_cast<std::size_t>(nterms) * (p + 1));
    lag.resize(static_cast<std::size_t>(nterms) * p);
    for (int i = 0; i < nterms; ++i) {
      for (int j = 0; j <= p; ++j) win[static_cast<std::size_t>(i) * (p + 1) + j] = data[i + j];
      for (int j = 0; j < p; ++j) lag[static_cast<std::size_t>(i) * p + j] = data[i + j];
    }
  }
  void ensure_shared(int Ke) {
    if (built == Ke) return;
    built = -1;
    L1.build(p + 1, win.data(), nterms, Ke, p);
    L0.build(p, lag.data(), nterms, Ke, p, false, L1.bytes() + 8.0 * L1.ncells);
    built = Ke;
  }
  void ensure_windows(int Ke) {
    if (builtw == Ke) return;
    builtw = -1;
    W1.build(p + 1, win.data(), nterms, Ke);
    W0.build(p, lag.data(), nterms, Ke);
    builtw = Ke;
  }
};

// Value buffers: persistent in the problem for double, local for tangents.
template <class S> struct HOBufs {
  std::vector<std::vector<S> > own;
  std::vector<std::vector<S> >& get(HOProblem&, std::size_t n) { own.resize(n); return own; }
};
template <> struct HOBufs<double> {
  std::vector<std::vector<double> >& get(HOProblem& pr, std::size_t n) {
    if (pr.dbuf.size() < n) pr.dbuf.resize(n);
    return pr.dbuf;
  }
};

struct HOSpec {
  int p;
  bool gp, cov;
  int mode;                         // coordinates of q: 0 natural, 1 logistic/log (z), 2 box (u, lambda, eta), 3 stationary-mean scaled natural
  LinkFunction link;
  const NumericMatrix* X;
  int cores;
  bool check_only = false;          // return after the memory check of the tables (ho_eval(..., grad = "hessian_check"))
};

// Jacobian of the unit rates with respect to the 2^p - 1 block coordinates
// (forward mode on top of the scalar type S).
template <class S>
void ho_small_map(int p, int mode, const S* blk, std::vector<S>& c, std::vector<S>& J) {
  const int nU = (1 << p) - 1, nth = 1 << (p + 1);
  c.assign(nth, S(0.0));
  J.assign(static_cast<std::size_t>(nth) * nU, S(0.0));
#define HO_SMALL_MAP(N) { \
    typedef coco_ad::Dual<S, N> D; \
    std::vector<D> x(nU), cd; \
    for (int i = 0; i < nU; ++i) { x[i].v = blk[i]; x[i].d[i] = S(1.0); } \
    if (mode == 0) ho_rates_alpha<D>(p, x.data(), cd); else if (mode == 3) ho_rates_alpha_mu<D>(p, x.data(), cd); else ho_rates_flow<D>(p, x.data(), cd, mode == 1); \
    for (int m = 0; m < nth; ++m) { \
      c[m] = cd[m].v; \
      for (int i = 0; i < nU; ++i) J[static_cast<std::size_t>(m) * nU + i] = cd[m].d[i]; \
    } }
  switch (p) {
  case 1: HO_SMALL_MAP(1) break;
  case 2: HO_SMALL_MAP(3) break;
  case 3: HO_SMALL_MAP(7) break;
  default: HO_SMALL_MAP(15) break;
  }
#undef HO_SMALL_MAP
}

// Negative log-likelihood and, if grad != 0, its gradient by the adjoint of
// the recursion, for the scalar type S (S = double: plain evaluation;
// S = Dual<double, 1>: the tangent gives a column of the exact Hessian).
// Parameter layout of q (all parametrisations):
//   [lambda | zeta (no covariates)] [alpha | u (2^p - 1)] [eta | xi (GP)] [beta (covariates)]
// mode 0: natural parameters (alpha); mode 1: zeta = log lambda, u = expit(z_u), eta = expit(xi);
// mode 2: lambda, the fractions u and eta themselves (box coordinates);
// mode 3: natural coefficients with the stationary mean mu = lambda / (1 - sum(alpha)) in place of lambda
// (no covariates), or the coefficients beta / (1 - sum(alpha)) of a positively homogeneous link
// (covariates; the caller's choice): the rates are the scaled ones of ho_rates_alpha_mu.
template <class S>
S ho_negloglik(HOProblem& pr, const HOSpec& sp, const std::vector<S>& q, std::vector<S>* grad) {
  const int p = sp.p, nU = (1 << p) - 1, nth = 1 << (p + 1);
  const bool wantg = grad != 0;
  int o = 0;
  S lam = S(0.0);
  if (!sp.cov) { lam = sp.mode == 1 ? exp(q[0]) : q[0]; o = 1; }
  const int o_blk = o;
  std::vector<S> c, J;
  ho_small_map<S>(p, sp.mode, &q[o], c, J);
  o += nU;
  S eta = S(0.0);
  const int o_eta = o;
  if (sp.gp) { eta = sp.mode == 1 ? 1.0 / (1.0 + exp(-q[o])) : q[o]; ++o; }
  const int o_beta = o;
  const int Ke = sp.gp ? std::max(pr.K, 1) : 1;   // weight range (>= 1: an all-zero series has K = 0)
  std::vector<S> w(Ke + 1, S(0.0)), dw(Ke + 1, S(0.0));
  {
    typedef coco_ad::Dual<S, 1> D;
    D ed;
    ed.v = eta; ed.d[0] = S(1.0);
    std::vector<D> wd;
    ho_borel<D>(ed, Ke, sp.gp, wd);
    for (int k = 1; k <= Ke; ++k) { w[k] = wd[k].v; dw[k] = wd[k].d[0]; }
  }

  std::vector<S> gc(nth, S(0.0));   // d loglik / d c_m
  S glam = S(0.0), geta = S(0.0), val = S(0.0);
  const std::size_t nb = sp.cov ? q.size() - o_beta : 0;
  std::vector<S> gbeta(nb, S(0.0));
  HOBufs<S> bufs;
  const double sz = sizeof(S);
  if (!sp.cov) {
    pr.ensure_shared(Ke);
    const int nch = pr.L1.nchunks() + pr.L0.nchunks(), nacc = nth + Ke + 1;
    ho_check_mem(pr.L1.bytes() + pr.L0.bytes() + sz * (static_cast<double>(pr.L1.ncells) + pr.L0.ncells) +
                   sz * nch * nacc * 1.0 + 1e6, p);
    if (sp.check_only) return S(0.0);
    std::vector<std::vector<S> >& b = bufs.get(pr, 2);
    b[0].resize(pr.L1.ncells);
    b[1].resize(pr.L0.ncells);
    std::vector<S> theta(nth, S(0.0)), gth, gw;
    for (int m = 1; m < nth; ++m) theta[m] = lam * c[m];
    val = ho_pair<S>(pr.L1, pr.L0, p, theta.data(), w.data(), Ke, b[0].data(), b[1].data(), sp.cores,
                     wantg, &gth, &gw);
    if (wantg) {
      for (int m = 1; m < nth; ++m) { gc[m] = lam * gth[m]; glam = glam + c[m] * gth[m]; }
      if (sp.gp) for (int k = 1; k <= Ke; ++k) geta = geta + gw[k] * dw[k];
    }
  } else {
    const int nterms = pr.nterms;
    // every thread holds the tables of one window; fewer threads if they do not fit under the cap
    const bool one = p == 1;   // order 1: closed-form window term (ho_term1), no window tables
    if (!one) pr.ensure_windows(Ke);
    const double fixed = sz * static_cast<double>(nterms) * (nth + 6) + pr.W1.bytes() + pr.W0.bytes() + 1e6,
      per_thread = sz * (pr.W1.maxcells + pr.W0.maxcells + 4.0 * (Ke + 1) * nth) +
                   5.0 * (pr.W1.maxnpref + pr.W0.maxnpref);
    // threads: one per HO_COV_THREAD_CELLS cells of the windows at least (about 30 ns per cell, a thread start about 25 us)
    const double wcells = one ? static_cast<double>(nterms) * (Ke + 1) : pr.W1.totcells + pr.W0.totcells;
    const int nwork = static_cast<int>(std::min<double>(nterms, std::max(1.0, wcells / HO_COV_THREAD_CELLS)));
    const int nthreads = std::max(1, std::min(resolve_threads(nwork, sp.cores),
                                              static_cast<int>((HO_MEM_LIMIT - fixed) / per_thread)));
    ho_check_mem(fixed + nthreads * per_thread, p);
    if (sp.check_only) return S(0.0);
    std::vector<std::vector<S> >& b = bufs.get(pr, 2 * nthreads);
    for (int t = 0; t < nthreads; ++t) {
      b[2 * t].resize(pr.W1.maxcells);
      b[2 * t + 1].resize(pr.W0.maxcells);
    }
    std::vector<S> beta(q.begin() + o_beta, q.end());
    std::vector<S> lt(nterms), dl(nterms), vt(nterms), et(nterms, S(0.0));
    std::vector<S> gt(static_cast<std::size_t>(nterms) * nth);
    std::vector<Layout> l1(nthreads), l0(nthreads);
    std::vector<std::vector<S> > th(nthreads, std::vector<S>(nth, S(0.0)));
    std::vector<std::vector<S> > sc(one ? nthreads : 0), tg(one ? nthreads : 0, std::vector<S>(nth)),
      tw(one ? nthreads : 0, std::vector<S>(Ke + 1));
    std::atomic<bool> bad_lambda(false);   // some lambda_t <= 0 or not finite (identity link): not in the model
    parallel_for(nterms, nthreads, [&](int tid, int i) {
      S mh = S(0.0);
      for (std::size_t j = 0; j < nb; ++j) mh = mh + (*sp.X)(p + i, static_cast<int>(j)) * beta[j];
      coco_ad::Dual<S, 1> d1;
      d1.v = mh; d1.d[0] = S(1.0);
      const coco_ad::Dual<S, 1> r = applyLink(d1, sp.link);
      lt[i] = r.v; dl[i] = r.d[0];
      const double lv = coco_ad::value_of(lt[i]);
      if (!(lv > 0.0) || !std::isfinite(lv)) { bad_lambda = true; vt[i] = S(0.0); return; }
      for (int m = 1; m < nth; ++m) th[tid][m] = lt[i] * c[m];
      if (one) {
        vt[i] = ho_term1<S>(pr.win[2 * i], pr.win[2 * i + 1], th[tid].data(), w.data(), Ke, sc[tid], wantg,
                            tg[tid].data(), tw[tid].data());
        if (wantg) {
          for (int m = 0; m < nth; ++m) gt[static_cast<std::size_t>(i) * nth + m] = tg[tid][m];
          if (sp.gp) for (int k = 1; k <= Ke; ++k) et[i] = et[i] + tw[tid][k] * dw[k];
        }
        return;
      }
      l1[tid].set_window(p + 1, &pr.win[static_cast<std::size_t>(i) * (p + 1)], &pr.W1.po[pr.W1.off[i]],
                         &pr.W1.len[pr.W1.off[i]], pr.W1.off[i + 1] - pr.W1.off[i], pr.W1.maxnpref, Ke);
      l0[tid].set_window(p, &pr.lag[static_cast<std::size_t>(i) * p], &pr.W0.po[pr.W0.off[i]],
                         &pr.W0.len[pr.W0.off[i]], pr.W0.off[i + 1] - pr.W0.off[i], pr.W0.maxnpref, Ke);
      std::vector<S> gth, gw;
      vt[i] = ho_pair<S>(l1[tid], l0[tid], p, th[tid].data(), w.data(), Ke, b[2 * tid].data(),
                         b[2 * tid + 1].data(), 1, wantg, &gth, &gw);
      l1[tid].clear_window();
      l0[tid].clear_window();
      if (wantg) {
        for (int m = 0; m < nth; ++m) gt[static_cast<std::size_t>(i) * nth + m] = gth[m];
        if (sp.gp) for (int k = 1; k <= Ke; ++k) et[i] = et[i] + gw[k] * dw[k];
      }
    });
    if (bad_lambda.load()) {   // infinite objective, zero gradient (the caller rejects the point)
      if (wantg) grad->assign(q.size(), S(0.0));
      return S(std::numeric_limits<double>::infinity());
    }
    for (int i = 0; i < nterms; ++i) {
      val = val + vt[i];
      if (!wantg) continue;
      geta = geta + et[i];
      S gl = S(0.0);
      for (int m = 1; m < nth; ++m) {
        const S g = gt[static_cast<std::size_t>(i) * nth + m];
        gc[m] = gc[m] + lt[i] * g;
        gl = gl + c[m] * g;
      }
      for (std::size_t j = 0; j < nb; ++j) gbeta[j] = gbeta[j] + gl * dl[i] * (*sp.X)(p + i, static_cast<int>(j));
    }
  }
  if (wantg) {
    grad->assign(q.size(), S(0.0));
    if (!sp.cov) (*grad)[0] = -(sp.mode == 1 ? glam * lam : glam);
    for (int i = 0; i < nU; ++i) {
      S g = S(0.0);
      for (int m = 1; m < nth; ++m) g = g + gc[m] * J[static_cast<std::size_t>(m) * nU + i];
      (*grad)[o_blk + i] = -g;
    }
    if (sp.gp) (*grad)[o_eta] = -(sp.mode == 1 ? geta * eta * (1.0 - eta) : geta);
    for (std::size_t j = 0; j < nb; ++j) (*grad)[o_beta + j] = -gbeta[j];
  }
  return -val;
}

// ------------------------------------------------------------- simulation
// Law of the carried-over part R given the history h = (x_{t-p}, ..., x_{t-1}):
// g(r | h) = P~^R(h, r) / P~_p(h), r <= sum(h), with the rates th (by mask) of
// the window without the singleton {p+1} (th[top] = 0) and the margin rates
// for the lags. Both table layouts below give the same values (same rule and
// weight range; a cell does not depend on the extent of the table).

// Dense box tables of all windows (h', 0..rmax), h' < h + 1 coordinatewise.
struct BoxPair {
  Layout l1, l0;
  std::vector<double> p1, p0;
};

void ho_box_fill(BoxPair& B, int p, const double* th, const double* w, int Ke, const int* h, int rmax) {
  const int top = 1 << p;
  int e1[HO_MAX_D], e0[HO_MAX_D];
  for (int j = 0; j < p; ++j) e1[j] = e0[j] = h[j] + 1;
  e1[p] = rmax + 1;
  B.l1.set_box(p + 1, e1);
  B.l0.set_box(p, e0);
  B.l1.rule = B.l0.rule = ho_rule_for(Ke, true);
  ho_check_mem(8.0 * (static_cast<double>(B.l1.ncells) + B.l0.ncells), p);
  std::vector<double> m(top, 0.0);
  for (int T = 1; T < top; ++T) m[T] = th[T] + th[T | top];
  B.p1.resize(B.l1.ncells);
  B.p0.resize(B.l0.ncells);
  ho_fill<double>(B.l1, th, w, Ke, B.p1.data(), 1);
  ho_fill<double>(B.l0, m.data(), w, Ke, B.p0.data(), 1);
}

// Memory budget shared by the workers of ho_assess. A worker holds its workspace (HoWork) and has
// charged its capacity here; it grows the charge if the workspace has to grow. If the bytes are not
// free it gives back everything it holds and waits for the whole amount, so waiting workers hold
// nothing and a request of at most the cap (checked by the caller) is always granted in the end.
struct MemGate {
  std::mutex mu;
  std::condition_variable cv;
  double hard, cap, free_bytes;   // hard: largest request granted (when nothing else is held); cap: budget of all workers
  std::atomic<int> waiting{0};   // workers waiting in acquire
  MemGate(double h, double share) : hard(h), cap(h * share), free_bytes(h * share) {}
  void acquire(double b) {
    std::unique_lock<std::mutex> lk(mu);
    ++waiting;
    cv.wait(lk, [&] { return free_bytes >= std::min(b, cap); });
    --waiting;
    free_bytes -= b;
  }
  bool grow(double& held, double want) {   // raise the charge held to want if the difference is free
    std::lock_guard<std::mutex> lk(mu);
    if (free_bytes < want - held) return false;
    free_bytes -= want - held; held = want;
    return true;
  }
  void release(double b) {
    { std::lock_guard<std::mutex> lk(mu); free_bytes += b; }
    cv.notify_all();
  }
};

// Freed blocks of some allocators stay resident (macOS keeps differently sized large blocks, seen as
// several times the live bytes in the peak resident size); the gate counts live bytes, so give them back.
// Not under AddressSanitizer: the allocator is then not the one of the C library, whose malloc_trim must not run
// on arenas that were never initialised (several workers calling it first at the same time fault in it).
#if defined(__SANITIZE_ADDRESS__)
# define HO_NO_TRIM 1
#elif defined(__has_feature)
# if __has_feature(address_sanitizer)
#  define HO_NO_TRIM 1
# endif
#endif
inline void ho_return_memory() {
#if defined(HO_NO_TRIM)
#elif defined(__APPLE__)
  malloc_zone_pressure_relief(NULL, 0);
#elif defined(__GLIBC__)
  malloc_trim(0);
#endif
}

inline int ho_draw_r(const double* run, double den, int rm, double unif);
const int HO_DRAW_BLOCK = 8;   // columns per block of the early-stopping draw of ho_cond

// Workspace of one worker for ho_cond: the layouts and tables are reused from history to history
// (vectors only grow, never freed inside the loop), so the allocator sees no cycle of differently sized
// blocks. charged: bytes charged to the MemGate.
struct HoWork {
  Layout l1, l0;
  std::vector<double> p1, p0, acc;
  double charged = 0.0;
  // simulators: called with the bytes of the tables before they are filled when the evaluation is large; drops
  // the caches of the caller and returns true if it dropped the box that ho_cond was given
  std::function<bool(double)> big;
  double bytes(std::size_t n1, std::size_t n0) const {   // capacity once the tables have n1, n0 cells
    return l1.cap_bytes() + l0.cap_bytes() + 8.0 * (std::max(p1.capacity(), n1) + std::max(p0.capacity(), n0));
  }
  void free_all() { l1 = Layout(); l0 = Layout(); std::vector<double>().swap(p1); std::vector<double>().swap(p0); ho_return_memory(); }
};

// Work items of a pass over a single-window layout (the layouts of ho_cond are filled in level order, serially, unless
// the caller gives cores): the prefixes of pref are ordered by level (coordinate sum of the prefix, ascending offset
// inside a level), and a run only reads runs of lower levels, so the runs of one level are independent. Chunks of
// about HO_CHUNK_WORK terms (at most about HO_LEVEL_CHUNKS per level), as Layout::build cuts the layouts of the
// likelihood; cpos[c]..cpos[c+1]-1 are the positions in pref of chunk c, clev[l]..clev[l+1]-1 the chunks of level l.
struct HoPlan {
  std::vector<int> cpos, clev;
  double work = 0.0;
  bool built = false;
};

void ho_plan(const Layout& L, int K, HoPlan& P) {
  P.built = true;
  P.cpos.assign(1, 0); P.clev.assign(1, 0);
  P.work = 0.0;
  const std::size_t n = L.pref.size();
  std::vector<double> wk(n);
  std::vector<int> lev(n);
  int c[HO_MAX_D];
  for (std::size_t k = 0; k < n; ++k) {
    int32_t st; int len;
    L.run(L.pref[k], st, len);
    L.decode(L.pref[k], c);
    int sm = 0;
    for (int j = 0; j < L.pd; ++j) sm += c[j];
    lev[k] = sm;
    wk[k] = ho_run_work(c, L.pd, L.rule, K, len);
    P.work += wk[k];
  }
  for (std::size_t k = 0; k < n; ) {
    std::size_t e = k;
    double lw = 0.0;
    while (e < n && lev[e] == lev[k]) lw += wk[e++];
    const double cw = std::max(HO_CHUNK_WORK, lw / HO_LEVEL_CHUNKS);
    double cum = 0.0;
    for (std::size_t i = k; i < e; ++i) {
      cum += wk[i];
      if (cum >= cw || i + 1 == e) { P.cpos.push_back(static_cast<int>(i) + 1); cum = 0.0; }
    }
    P.clev.push_back(static_cast<int>(P.cpos.size()) - 1);
    k = e;
  }
}

// The two layouts of ho_cond for the window (h, rmax); they do not depend on the rates.
void ho_cond_layouts(int p, const int* h, int rmax, int Ke, Layout& l1, Layout& l0) {
  int win[HO_MAX_D + 1];
  for (int j = 0; j < p; ++j) win[j] = h[j];
  win[p] = rmax;
  l1.build(p + 1, win, 1, Ke, p, true);
  l0.build(p, h, 1, Ke, p, true, l1.bytes() + 8.0 * l1.ncells);
}


// The window table (h, rmax) of a simulation step exceeded the limit (HoMemError). The draw lies in an unknown place
// beyond the extent rmin that was tried, and the extents grow in steps, so a smaller extent than rmax may still fit and
// hold the draw. The prefix closure of the window does not depend on the extent and every run has the extent + 1
// cells, so the bytes of the size check are linear in it with slope 8 P (P prefixes of the closure):
// chk(r) = chk(rmin + 1) + 8 P (r - rmin - 1) for both layouts of ho_cond. Returns the largest r < rmax that the check
// accepts, or -1 if none above rmin does (also if the table of extent rmin + 1 is already refused, or if rmin < 0: no
// table of this history was built, and the closure of a history refused at once is not built to look for one).
int ho_fit_rmax(int p, const int* h, int Ke, int rmin, int rmax) {
  if (rmin < 0 || rmax <= rmin + 1) return -1;   // (no table built yet: a refusal of the first table stays at once)
  int win[HO_MAX_D + 1];
  for (int j = 0; j < p; ++j) win[j] = h[j];
  win[p] = rmin + 1;
  Layout l1, l0;
  try {
    l1.build(p + 1, win, 1, Ke, p, true);
    l0.build(p, h, 1, Ke, p, true, l1.bytes() + 8.0 * l1.ncells);
  } catch (const HoMemError&) { return -1; }
  const double P = static_cast<double>(l1.pref.size());
  const double room = HO_MEM_LIMIT - std::max(l1.chk, l0.chk);
  const double more = std::floor(room / (8.0 * P));   // extents above rmin + 1 that still fit
  return std::min(rmax - 1, rmin + 1 + static_cast<int>(std::min(more, 1.0 * MAX_COUNT)));
}


// ho_cond in the extended-range scalar XD (no box, no workspace reuse; 16 bytes per cell). Returns run / den
// with den = 1.
void ho_cond_xd(int p, const double* th, const double* w, int Ke, const int* h, int rmax, std::vector<double>& run) {
  const int top = 1 << p;
  Layout l1, l0;
  ho_cond_layouts(p, h, rmax, Ke, l1, l0);
  ho_check_mem(16.0 * (static_cast<double>(l1.ncells) + l0.ncells), p);
  std::vector<XD> t1(top * 2), m(top, XD(0.0)), w1(Ke + 1);
  for (int i = 0; i < 2 * top; ++i) t1[i] = XD(th[i]);
  for (int T = 1; T < top; ++T) m[T] = XD(th[T] + th[T | top]);
  for (int k = 0; k <= Ke; ++k) w1[k] = XD(w[k]);
  std::vector<XD> p1(l1.ncells), p0(l0.ncells), acc;
  auto fill = [&](const Layout& L, const XD* rates, XD* P) {
    if (static_cast<int>(acc.size()) < L.maxlen) acc.resize(L.maxlen);
    for (std::size_t k = 0; k < L.pref.size(); ++k) {
      if (L.hashed) ho_fwd_run<XD, true>(L, L.pref[k], rates, w1.data(), Ke, P, acc.data());
      else ho_fwd_run<XD, false>(L, L.pref[k], rates, w1.data(), Ke, P, acc.data());
    }
  };
  fill(l1, t1.data(), p1.data());
  fill(l0, m.data(), p0.data());
  const XD den = p0[l0.wcell[0]];
  run.resize(rmax + 1);
  for (int r = 0; r <= rmax; ++r) run[r] = xd_ratio(p1[l1.wcell[0] - rmax + r], den);
}

// Tables of the single window (h, rmax) on its closure: run = P~(h, 0..rmax) of
// the window table (rates th), returns P~_p(h) of the lag table (margin rates).
// Runs inside the filled box B (same rates), if given, are copied from it.
// With udraw, only the draw is made: the runs are filled in blocks of HO_DRAW_BLOCK columns of the run
// coordinate and the cumulative sum of run / den is scanned after each block, so that the columns beyond the
// drawn r are not computed; *rdraw is that r, or -1 if the sum stays <= *udraw up to rmax (then run is not set).
// The values are those of the full fill, so the draw is that of ho_draw_r on the full run.
double ho_cond(int p, const double* th, const double* w, int Ke, const int* h, int rmax, std::vector<double>& run,
               const BoxPair* B = 0, MemGate* gate = 0, HoWork* ws = 0, const Layout* c1 = 0, const Layout* c0 = 0,
               const double* udraw = 0, int* rdraw = 0, int cores = 1) {
  const int top = 1 << p;
  std::unique_ptr<HoWork> local;
  if (!ws) local.reset(new HoWork);
  HoWork& W = ws ? *ws : *local;
  // without a gate (simulators, tests) a workspace beyond HO_SIM_KEEP is released when the call ends, also on an
  // error: the memory goes back to the system instead of staying with the caller for the rest of its loop
  struct Release {
    HoWork& w; bool on;
    ~Release() { if (on && w.bytes(0, 0) > HO_SIM_KEEP) w.free_all(); }
  } release{W, gate == 0};
  Layout &b1 = W.l1, &b0 = W.l0;
  int win[HO_MAX_D + 1];
  for (int j = 0; j < p; ++j) win[j] = h[j];
  win[p] = rmax;
  const bool charge = gate && ws && !c1;   // c1, c0: layouts built before (simulators), nothing charged
  // give back the workspace and wait for `want` bytes if the charge cannot be raised; false: workspace gone
  auto ensure = [&](double want) {
    if (want <= W.charged || gate->grow(W.charged, want)) return true;
    W.free_all(); gate->release(W.charged); W.charged = 0.0;
    gate->acquire(want); W.charged = want;
    return false;
  };
  if (charge) {   // the index of the layouts (about 24 bytes per prefix offset) before it is built
    double np1 = 1.0, np0 = 1.0;
    for (int j = 0; j < p; ++j) { np1 *= h[j] + 1.0; if (j < p - 1) np0 *= h[j] + 1.0; }
    const double e1 = 24.0 * (std::min(np1, 1.0 * HO_DENSE_INDEX) + std::min(np0, 1.0 * HO_DENSE_INDEX));
    ho_check_mem(e1 + (HO_MEM_CAP - gate->hard), p);
    ensure(e1);
  }
  for (; !c1;) {
    b1.build(p + 1, win, 1, Ke, p, true);
    b0.build(p, h, 1, Ke, p, true, b1.bytes() + 8.0 * b1.ncells);
    if (!charge) break;
    const double need = W.bytes(b1.ncells, b0.ncells);
    ho_check_mem(need + (HO_MEM_CAP - gate->hard), p);
    if (ensure(need)) break;   // else: rebuilt after the wait
  }
  const Layout &l1 = c1 ? *c1 : b1, &l0 = c0 ? *c0 : b0;
  if (W.big && !gate) {
    const double tabs = 8.0 * (static_cast<double>(l1.ncells) + l0.ncells);
    if (tabs > 0.1 * HO_SIM_BUDGET && W.big(tabs)) B = 0;   // (the box is gone; its values equal the ones computed)
  }
  double m[1 << HO_MAX_D];
  for (int T = 0; T < top; ++T) m[T] = 0.0;
  auto fit = [gate](std::vector<double>& v, std::size_t n) {   // room for n cells, capacity grows only
    if (v.capacity() < n) { std::vector<double>().swap(v); if (gate) ho_return_memory(); v.reserve(n + n / 4); }   // (the budgeted workers hand blocks back)
    if (v.size() < n) v.resize(n);   // every cell is written by the runs below, no zero fill
  };
  fit(W.p1, l1.ncells); fit(W.p0, l0.ncells);
  std::vector<double>& p1 = W.p1; std::vector<double>& p0 = W.p0;
  for (int T = 1; T < top; ++T) m[T] = th[T] + th[T | top];
  // the runs in level order (as ho_fill); with cores > 1 and a table above HO_PAR_CELLS the runs of a level are shared
  // by the threads (ho_waves_c; the values do not depend on the number of threads: every run is computed by the same
  // code from runs of lower levels, which are final at the barrier)
  HoPlan plan1, plan0;
  auto fill = [&](const Layout& L, const double* rates, double* P, const Layout* bl, const double* bp, int xa = 0, int xb = 0x7fffffff,
                  bool blocks = false) {
    std::vector<double>& acc = W.acc;
    if (static_cast<int>(acc.size()) < L.maxlen) acc.resize(L.maxlen);
    auto one = [&](int k, double* a) {
      const int po = L.pref[k];
      int32_t st; int len;
      L.run(po, st, len);
      if (bl) {
        int c[HO_MAX_D];
        L.decode(po, c);
        bool in = len <= bl->rl;
        long long bo = 0;
        for (int j = 0; j < L.pd && in; ++j) { in = c[j] < bl->ext[j]; bo += static_cast<long long>(c[j]) * bl->pstr[j]; }
        if (in) { std::copy(bp + bo * bl->rl, bp + bo * bl->rl + len, P + st); return; }
      }
      if (L.hashed) ho_fwd_run<double, true>(L, po, rates, w, Ke, P, a, xa, xb, blocks);
      else ho_fwd_run<double, false>(L, po, rates, w, Ke, P, a, xa, xb, blocks);
    };
    if (cores > 1 && L.ncells >= HO_PAR_CELLS) {
      HoPlan& pl = &L == &l0 ? plan0 : plan1;
      if (!pl.built) ho_plan(L, Ke, pl);
      const double cols = std::max(0, std::min(xb, L.maxlen) - xa);
      ho_waves_c(pl.clev, pl.work * cols / std::max(1, L.maxlen), false, false, cores, [&](int ch) {
        std::vector<double> a(L.maxlen);
        for (int k = pl.cpos[ch]; k < pl.cpos[ch + 1]; ++k) one(k, a.data());
      });
      return;
    }
    for (std::size_t k = 0; k < L.pref.size(); ++k) one(static_cast<int>(k), acc.data());
  };
  fill(l0, m, p0.data(), B ? &B->l0 : 0, B ? B->p0.data() : 0);
  const double res = p0[l0.wcell[0]];
  const double* row = &p1[l1.wcell[0] - rmax];
  double mx = 0.0;   // largest table value read (the whole run, or the part scanned by the draw)
  if (udraw) {   // (not with a box)
    double nain = 0.0;
    int r = -1;
    for (int xa = 0; xa <= rmax && r < 0; xa += HO_DRAW_BLOCK) {
      const int xb = std::min(rmax + 1, xa + HO_DRAW_BLOCK);
      fill(l1, th, p1.data(), 0, 0, xa, xb, true);
      for (int x = xa; x < xb; ++x) { mx = std::max(mx, row[x]); nain += row[x] / res; if (nain > *udraw) { r = x; break; } }
    }
    *rdraw = r;
  } else {
    fill(l1, th, p1.data(), B ? &B->l1 : 0, B ? B->p1.data() : 0);
    run.assign(row, row + rmax + 1);
    for (int r = 0; r <= rmax; ++r) mx = std::max(mx, run[r]);
  }
  // tables near the range of double (tiny rates, large counts): redo in extended range, run / den unchanged
  // (the draw is then made from the full run)
  if (!(res > HO_XD_LO && res < HO_XD_HI && mx > HO_XD_LO && mx < HO_XD_HI)) {
    ho_cond_xd(p, th, w, Ke, h, rmax, run);
    if (udraw) *rdraw = ho_draw_r(run.data(), 1.0, rmax, *udraw);
    return 1.0;
  }
  // a workspace much larger than this call needed is given back if a worker waits (the next histories are smaller)
  if (charge && gate->waiting > 0) {
    const double used = 8.0 * (static_cast<double>(l1.ncells) + l0.ncells) + 12.0 * (l1.pref.size() + l0.pref.size());
    if (W.charged > 2.0 * used + 1e6) { W.free_all(); gate->release(W.charged); W.charged = 0.0; }
  }
  return res;
}

// smallest x with P(GP(theta, eta) > x) <= tail
int ho_gp_quantile(double theta, double eta, bool gp, double tail) {
  if (!(theta > 0)) return 0;
  double cdf = 0.0;
  for (int k = 0; k <= MAX_COUNT; ++k) {
    const double lp = gp ? std::log(theta) + (k - 1) * std::log(theta + eta * k) - theta - eta * k -
                             std::lgamma(k + 1.0)
                         : k * std::log(theta) - theta - std::lgamma(k + 1.0);
    cdf += (k == 0 ? std::exp(-theta) : std::exp(lp));
    if (1.0 - cdf <= tail) return k;
  }
  return MAX_COUNT;
}

// Inverse transform with one uniform per draw: the r <= rm with
// sum_{r' < r} run/den <= unif < sum_{r' <= r} run/den; -1 if not reached.
inline int ho_draw_r(const double* run, double den, int rm, double unif) {
  double nain = 0.0;
  for (int r = 0; r <= rm; ++r) { nain += run[r] / den; if (nain > unif) return r; }
  return -1;
}

// Order 2, one history: g(r | y0, y1) = P(y0, y1, r) / P(y0, y1) as a sum over the six components of the window
// (masks 1, 2, 3 without and 5, 6, 7 with the new coordinate; y0 = x_{t-2}, y1 = x_{t-1}), each GP(theta_mask, eta):
//   P(y0, y1, r) = sum_{a + b + e = r} q5[a] q6[b] q7[e] V(y0 - a - e, y1 - b - e),
//   V(n0, n1)    = sum_s q1[n0 - s] q2[n1 - s] q3[s],
//   P(y0, y1)    = sum_s Q1[y0 - s] Q2[y1 - s] Q3[s]   (Q_T: rate theta_T + theta_{T+}),
// with the GP pmf tables q (several rates coincide, then one table serves). Only the columns r up to the draw are
// summed (V is memoized over r), so the cost is quadratic in the counts, the table of ho_cond cubic in them.
struct HoDirect2 {
  double eta = 0.0;
  bool poisson = true;                              // eta == 0: recurrence q[i] = q[i-1] theta / i
  std::vector<double> en, ifac, lf;                 // exp(-i eta), 1 / i!, lgamma(i + 1)
  struct Tab { double th = 0.0; std::vector<double> q; };
  Tab tab[9];
  int nt = 0;
  int id[9];                                        // table of th1, th2, th3, th5, th6, th7, Q1, Q2, Q3
  std::vector<double> V;
  std::vector<unsigned> stamp;
  unsigned now = 0;
  int y0 = 0, y1 = 0;

  void init(bool gp, double e) {
    eta = gp ? e : 0.0;
    poisson = eta == 0.0;
    const int n = MAX_COUNT + 1;
    en.resize(n); ifac.resize(n); lf.resize(n);
    double f = 1.0;
    for (int i = 0; i < n; ++i) {
      if (i > 0) f *= i;
      en[i] = std::exp(-eta * i);
      ifac[i] = 1.0 / f;
      lf[i] = std::lgamma(i + 1.0);
    }
  }
  // the table of rate th (an earlier one if the rates agree to rounding: c[T] sums of unit rates)
  int add(double th) {
    for (int i = 0; i < nt; ++i)
      if (std::fabs(tab[i].th - th) <= 8 * 2.2e-16 * std::max(std::fabs(th), std::fabs(tab[i].th))) return i;
    Tab& t = tab[nt];
    t.th = th;
    t.q.assign(1, std::exp(-th));
    return nt++;
  }
  // fill the table to index n
  void ensure(int i0, int n) {
    Tab& t = tab[i0];
    std::vector<double>& q = t.q;
    const double th = t.th;
    for (int i = static_cast<int>(q.size()); i <= n; ++i) {
      double v;
      if (poisson) v = q[i - 1] * th / i;
      else if (th == 0.0) v = 0.0;
      else {
        const double x = th + i * eta, pw = std::pow(x, i - 1);
        v = pw < 1e290 ? th * pw * ifac[i] * (std::exp(-th) * en[i])
                       : std::exp(std::log(th) + (i - 1) * std::log(x) - x - lf[i]);
      }
      q.push_back(v);
    }
  }
  // th: rates by mask (th[4] unused). The rates must be nonnegative.
  void set(const double* th, int a0, int a1) {
    nt = 0; ++now; y0 = a0; y1 = a1;
    id[0] = add(th[1]); id[1] = add(th[2]); id[2] = add(th[3]); id[3] = add(th[5]); id[4] = add(th[6]); id[5] = add(th[7]);
    id[6] = add(th[1] + th[5]); id[7] = add(th[2] + th[6]); id[8] = add(th[3] + th[7]);
    const std::size_t nv = static_cast<std::size_t>(a0 + 1) * (a1 + 1);
    if (V.size() < nv) { V.resize(nv); stamp.assign(nv, 0); }
    ensure(id[0], a0); ensure(id[1], a1); ensure(id[2], std::min(a0, a1));
    ensure(id[6], a0); ensure(id[7], a1); ensure(id[8], std::min(a0, a1));
  }
  // P(y0, y1) / (the common factor)
  double den() const {
    double d = 0.0;
    const double *Q1 = tab[id[6]].q.data(), *Q2 = tab[id[7]].q.data(), *Q3 = tab[id[8]].q.data();
    for (int s = 0; s <= std::min(y0, y1); ++s) d += Q1[y0 - s] * Q2[y1 - s] * Q3[s];
    return d;
  }
  double v(int n0, int n1) {
    const std::size_t k = static_cast<std::size_t>(n0) * (y1 + 1) + n1;
    if (stamp[k] == now) return V[k];
    const double *q1 = tab[id[0]].q.data(), *q2 = tab[id[1]].q.data(), *q3 = tab[id[2]].q.data();
    double a = 0.0;
    for (int s = 0; s <= std::min(n0, n1); ++s) a += q1[n0 - s] * q2[n1 - s] * q3[s];
    stamp[k] = now; V[k] = a;
    return a;
  }
  // P(y0, y1, r) / (the common factor), r = 0..y0 + y1 in turn
  double col(int r) {
    ensure(id[3], std::min(r, y0)); ensure(id[4], std::min(r, y1)); ensure(id[5], std::min(r, std::min(y0, y1)));
    const double *q5 = tab[id[3]].q.data(), *q6 = tab[id[4]].q.data(), *q7 = tab[id[5]].q.data();
    double sum = 0.0;
    for (int e = 0; e <= std::min(std::min(y0, y1), r); ++e) {
      double in = 0.0;
      const int alo = std::max(0, r - y1), ahi = std::min(r - e, y0 - e);
      for (int a = alo; a <= ahi; ++a) in += q5[a] * q6[r - e - a] * v(y0 - a - e, y1 - (r - e - a) - e);
      sum += q7[e] * in;
    }
    return sum;
  }
};
int ho_direct_mode = 0;   // 0: by cost estimate, 1: direct evaluation always (order 2), 2: tables always (tests)
// cost estimates (cycles, fitted to timings at counts 2..75, Poisson and GP) of the direct evaluation and of the
// tables of ho_cond for one history (order 2): the pmf tables are linear in the counts, the sums and the tables of
// ho_cond cubic; the direct sums have the smaller constant.
inline double ho_direct2_cost(int y0, int y1) {
  return 40.0 * (y0 + y1 + 2) + 0.5 * (y0 + 1.0) * (y1 + 1.0) * (std::min(y0, y1) + 1.0);
}
inline double ho_table2_cost(int y0, int y1) {
  return 300.0 + 2.4 * (y0 + 1.0) * (y1 + 1.0) * (std::min(y0, y1) + 1.0);
}

const double HO_SIM_BOX_MAX = 2.56e8;    // bytes of the dense box of simHO; larger: tables per history
const double HO_SIM_CACHE_MAX = 2.56e8;  // bytes of the per-history cache of simHO
// both are at most 1/7.8125 of the budget of the simulators (the defaults at the budget of 2e9)
inline double ho_sim_box_cap() { return std::min(HO_SIM_BOX_MAX, HO_SIM_BUDGET * 0.128); }
inline double ho_sim_cache_cap() { return std::min(HO_SIM_CACHE_MAX, HO_SIM_BUDGET * 0.128); }
const double HO_SIM_Q = 0.99;        // quantile of the histories per coordinate that the per-t box covers (simHOcovmulti)

// Window tables above the budget of the simulators in the current call (the largest one kept).
struct HoSimNotice { int n = 0, p = 0; double bytes = 0.0; int hist[HO_MAX_D] = {0}; };
HoSimNotice ho_notice;

inline void ho_sim_note(int p, const int* h, double bytes) {
  ++ho_notice.n;
  if (bytes > ho_notice.bytes) {
    ho_notice.bytes = bytes; ho_notice.p = p;
    for (int j = 0; j < p; ++j) ho_notice.hist[j] = h[j];
  }
}

std::string ho_hist_string(int p, const int* h) {
  std::string out;
  for (int j = 0; j < p; ++j) out += (j ? " " : "") + std::to_string(h[j]);
  return out;
}

// the error of a table that exceeds the limit, with the history and the position of the simulation
[[noreturn]] void ho_sim_rethrow(const std::runtime_error& e, int p, const int* h, int path, int t) {
  throw std::runtime_error(std::string(e.what()) + " [simulation, history (" + ho_hist_string(p, h) +
                           "), path " + std::to_string(path + 1) + ", time " + std::to_string(t) +
                           "; the simulators keep tables and caches within " + std::to_string(HO_SIM_BUDGET / 1e9) +
                           " GB and allow one window table up to the cap above]");
}

inline double ho_box_bytes(const BoxPair& B) {
  return 8.0 * (static_cast<double>(B.p1.capacity()) + B.p0.capacity()) + B.l1.cap_bytes() + B.l0.cap_bytes();
}

} // namespace


// Constant innovation rate. A dense box table of the windows (history,
// carried-over part) for the parameter value, at most ho_sim_box_cap() bytes: grown
// (and refilled) when a history value or the draw leaves it, while it fits;
// a step inside the box is a run lookup. Histories outside the box use the
// tables of their window on its closure, cached per history (up to
// ho_sim_cache_cap() bytes). R is drawn from 0..rmax (rmax from the tail of its
// marginal), rmax grows until the draw is inside; both tables give the same
// values, hence the same path.
// [[Rcpp::export]]
IntegerMatrix simHOmulti(int p, bool gp, double lambda, NumericVector alpha, double eta, int T, int N,
                         IntegerMatrix data, NumericMatrix uniform, IntegerMatrix innovations, int cores = 1)
{
  ho_notice = HoSimNotice();
  const int nrep = data.nrow();
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  if (static_cast<int>(alpha.size()) != (1 << p) - 1) stop("wrong number of alpha parameters");
  std::vector<double> a(alpha.begin(), alpha.end()), c;
  ho_rates_alpha<double>(p, a.data(), c); ho_clamp_rates(c);
  const int nth = 1 << (p + 1), top = 1 << p, Ke = gp ? MAX_COUNT : 1;
  std::vector<double> theta(nth, 0.0), w, th(nth, 0.0);
  double mu = 0.0;
  for (int m = 1; m < nth; ++m) { theta[m] = lambda * c[m]; if (m >= top) mu += theta[m]; }
  th = theta;
  th[top] = 0.0;                      // carried-over part: no singleton {p+1}
  ho_borel<double>(eta, MAX_COUNT, gp, w);
  // box extents: histories < eh coordinatewise, carried-over part < er
  auto box_ok = [p](int e_h, int e_r) { return 8.0 * std::pow(static_cast<double>(e_h), p) * (e_r + 1.0) <= ho_sim_box_cap(); };
  int eh = ho_gp_quantile(mu, eta, gp, 1e-4) + 1, er = ho_gp_quantile(mu - lambda, eta, gp, 1e-4) + 1;
  er = std::min(er, MAX_COUNT + 1);
  for (int b = 0; b < nrep; ++b)
    for (int j = 0; j < p; ++j) eh = std::max(eh, data(b, N - p + j) + 1);   // initial values (if given)
  while (eh > 1 && !box_ok(eh, er)) --eh;
  BoxPair B;
  bool filled = false;
  int fh = 0, fr = 0;
  struct Cond { std::vector<double> run; double den; };
  std::unordered_map<uint32_t, Cond> cache;
  double cache_bytes = 0.0;
  Cond tmp;
  HoWork ws;   // layouts and tables reused over the steps
  std::vector<int> h(p);
  ws.big = [&](double need) -> bool {   // a table beyond the budget: drop the cache and the box first
    if (need + cache_bytes + ho_box_bytes(B) <= HO_SIM_BUDGET) return false;
    ho_sim_note(p, h.data(), need);
    const bool had = filled;
    cache.clear(); cache_bytes = 0.0;
    B = BoxPair(); filled = false;
    ho_return_memory();
    return had;
  };
  int cur_b = 0, cur_t = N + 1;
  try {
  for (int b = 0; b < nrep; ++b)
  for (int t = N + 1; t <= T; ++t) {
    cur_b = b; cur_t = t;
    int hsum = 0, hmax = 0;
    uint32_t key = 0;
    for (int j = 0; j < p; ++j) {
      h[j] = data(b, t - p - 1 + j);
      if (h[j] < 0) stop("coconots: negative or missing counts in the simulation history");
      if (h[j] > MAX_COUNT) count_limit_error(h[j]);
      hsum += h[j];
      hmax = std::max(hmax, h[j]);
      key = (key << 8) | static_cast<uint32_t>(h[j]);
    }
    if (hmax + 1 > eh) {
      int ne = std::min(MAX_COUNT + 1, std::max(hmax + 1, eh + eh / 4 + 1));
      if (!box_ok(ne, er)) ne = hmax + 1;
      if (box_ok(ne, er)) eh = ne;
    }
    const double u = uniform(b, t - 1);
    int r = -1;
    int rhint = 0;   // extent suggested by the last failed table of this history (see below; outside the box only)
    int tried = -1;  // largest extent of a window table built for this step (ho_fit_rmax)
    for (;;) {
      const int rm = std::min(er - 1, hsum);
      int got = rm;
      if (hmax < eh) {
        if (!filled || eh != fh || er != fr) {
          std::vector<int> hh(p, eh - 1);
          ho_box_fill(B, p, th.data(), w.data(), Ke, hh.data(), er - 1);
          fh = eh; fr = er; filled = true;
        }
        long long po = 0, po0 = 0;
        for (int j = 0; j < p; ++j) po += static_cast<long long>(h[j]) * B.l1.pstr[j];
        for (int j = 0; j < p - 1; ++j) po0 += static_cast<long long>(h[j]) * B.l0.pstr[j];
        r = ho_draw_r(&B.p1[po * B.l1.rl], B.p0[po0 * B.l0.rl + h[p - 1]], rm, u);
      } else {
        std::unordered_map<uint32_t, Cond>::iterator it = cache.find(key);
        const Cond* e = &tmp;
        const int rmo = std::max(rm, std::min(rhint, hsum));
        if (it != cache.end() && static_cast<int>(it->second.run.size()) > rm) e = &it->second;
        else {
          if (it != cache.end()) { cache_bytes -= 8.0 * it->second.run.size() + 64.0; cache.erase(it); }
          try {
            tmp.den = ho_cond(p, th.data(), w.data(), Ke, h.data(), rmo, tmp.run, filled ? &B : 0, 0, &ws, 0, 0, 0, 0, cores);
          } catch (const HoMemError&) {   // a smaller extent than rmo may fit and hold the draw (ho_fit_rmax)
            const int f = ho_fit_rmax(p, h.data(), Ke, tried, rmo);
            if (f < 0) throw;
            tmp.den = ho_cond(p, th.data(), w.data(), Ke, h.data(), f, tmp.run, filled ? &B : 0, 0, &ws, 0, 0, 0, 0, cores);
          }
          if (cache_bytes < ho_sim_cache_cap()) {
            cache_bytes += 8.0 * tmp.run.size() + 64.0;
            e = &(cache[key] = tmp);
          }
        }
        got = static_cast<int>(e->run.size()) - 1;
        tried = std::max(tried, got);
        r = ho_draw_r(e->run.data(), e->den, got, u);
        if (r < 0 && got < hsum) {
          // The draw lies beyond this table. Rebuilding with the extent grown by half (er below) would fail again and
          // again for a history far above the mean, each time on a larger table; the mass still missing and the
          // last value of the pmf tell about where the draw is: if the pmf stayed at that value the sum would need
          // (u - cumulative) / pmf more columns. Take 1.5 times that, at least the growth by half, at most three times
          // the extent. Only the size of the next table depends on it, not the values.
          double nain = 0.0;
          for (int i = 0; i <= got; ++i) nain += e->run[i] / e->den;
          const double ge = e->run[got] / e->den, need = ge > 0.0 ? std::ceil(1.5 * (u - nain) / ge) + 2.0 : 1e9;
          rhint = got + static_cast<int>(std::max(got / 2.0 + 1.0, std::min(need, 2.0 * got + 3.0)));
        }
      }
      if (r >= 0) break;
      if (got >= hsum) { r = hsum; break; }
      if (er > MAX_COUNT) count_limit_error(er);   // R would exceed the largest supported count
      er = std::min(MAX_COUNT + 1, er + er / 2 + 1);
      while (eh > 1 && !box_ok(eh, er)) --eh;       // the box keeps within its cap
    }
    data(b, t - 1) = r + innovations(b, t - 1);
    checkUserInterrupt();
  }
  } catch (const std::runtime_error& e) { ho_sim_rethrow(e, p, h.data(), cur_b, cur_t); }
  return data;
}


// One path: simHOmulti with one row.
// [[Rcpp::export]]
std::vector<int> simHO(int p, bool gp, double lambda, NumericVector alpha, double eta, int T, int N,
                       std::vector<int> data, const std::vector<double>& uniform,
                       const std::vector<int>& innovations)
{
  const int n = data.size();
  IntegerMatrix D(1, n), I(1, n);
  NumericMatrix U(1, n);
  for (int i = 0; i < n; ++i) { D(0, i) = data[i]; U(0, i) = uniform[i]; I(0, i) = innovations[i]; }
  IntegerMatrix out = simHOmulti(p, gp, lambda, alpha, eta, T, N, D, U, I);
  return std::vector<int>(out.begin(), out.end());
}


// With covariates: lambda_t = link(x_t' beta); time t uses xreg row t - N - 1,
// uniform t - N - 1 and innovation t - N - 1, as simGP2cov. The rates change
// with t, so the tables of the window (history, 0..rmax) are filled per step on
// its closure (rmax grows until the draw is inside).
// [[Rcpp::export]]
IntegerMatrix simHOcovmulti(int p, bool gp, NumericVector alpha, double eta, NumericVector beta,
                            int T, int N, IntegerMatrix data, NumericMatrix xreg,
                            NumericMatrix uniform, IntegerMatrix innovations,
                            std::string link_function, int cores = 1)
{
  ho_notice = HoSimNotice();
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  if (static_cast<int>(alpha.size()) != (1 << p) - 1) stop("wrong number of alpha parameters");
  const LinkFunction link = parseLinkFunction(link_function);
  std::vector<double> a(alpha.begin(), alpha.end()), c;
  ho_rates_alpha<double>(p, a.data(), c); ho_clamp_rates(c);
  const int nth = 1 << (p + 1), top = 1 << p, Ke = gp ? MAX_COUNT : 1, nrep = data.nrow();
  std::vector<double> th(nth, 0.0), w;
  ho_borel<double>(eta, MAX_COUNT, gp, w);
  // all paths share lambda_t: the law of R given a history is computed once per (t, history)
  struct Cond { std::vector<double> run; double den; int rmax; };
  std::unordered_map<uint32_t, Cond> cache;
  std::vector<int> h(p);
  Cond one;
  struct LayPair { Layout l1, l0; bool seen = false, built = false; };
  std::unordered_map<uint64_t, LayPair> lays;
  double lay_bytes = 0.0;
  std::vector<double> sc1;   // order 1, one path: scratch of the closed form
  BoxPair B;
  HoWork ws;   // layouts and tables reused over the steps
  HoDirect2 d2;
  if (p == 2 && nrep == 1) d2.init(gp, eta);
  bool use_box = false;
  ws.big = [&](double need) -> bool {   // a table beyond the budget: drop the box first (the cache is small)
    if (need + ho_box_bytes(B) <= HO_SIM_BUDGET) return false;
    ho_sim_note(p, h.data(), need);
    const bool had = use_box;
    B = BoxPair(); use_box = false;
    ho_return_memory();
    return had;
  };
  int cur_b = 0, cur_t = N + 1;
  try {
  for (int t = N + 1; t <= T; ++t) {
    cur_t = t;
    const double lam = applyLink(rowInnerProduct(xreg, t - N - 1, beta), link);
    check_sim_lambda(lam);
    double mu = 0.0;
    for (int m = 1; m < nth; ++m) { th[m] = lam * c[m]; if (m >= top) mu += th[m]; }
    th[top] = 0.0;
    if (nrep == 1) {
      // one path: no box, no cache; the history is checked here
      if (!(t & 255)) checkUserInterrupt();
      int hsum = 0;
      for (int j = 0; j < p; ++j) {
        h[j] = data(0, t - p - 1 + j);
        if (h[j] < 0) stop("coconots: negative or missing counts in the simulation history");
        if (h[j] > MAX_COUNT) count_limit_error(h[j]);
        hsum += h[j];
      }
      const double u = uniform(0, t - N - 1);
      int r = -1;
      if (p == 1) {
        // closed form of the window (as ho_term1): P~(y, r) = A(y - r) B(r), normalizer M(y), all one-dimensional
        // Panjer tables, B computed while the cumulative sum runs. Taken only if u is clear of the
        // cumulative boundaries (rounding differs from the table of ho_cond); else ho_cond decides.
        const int y = h[0];
        if (static_cast<int>(sc1.size()) < 3 * y + 3) sc1.resize(3 * y + 3);
        double *A = &sc1[0], *M = A + y + 1, *Bv = M + y + 1;
        // the three Panjer tables of ho_pan1 (rates th[1], th[1] + th[3], th[3]) in one loop: independent
        // chains, same arithmetic per table
        const double tA = th[1], tM = th[1] + th[3], tB = th[3];
        A[0] = M[0] = Bv[0] = 1.0;
        for (int x = 1; x <= y; ++x) {
          // two partial sums per table (shorter dependency chains): the rounding differs from ho_pan1, which is
          // harmless here because a draw within eps of a cumulative boundary is left to ho_cond
          double sa = 0.0, sm = 0.0, sb = 0.0, ta = 0.0, tm = 0.0, tb = 0.0;
          const int m = std::min(x, Ke);
          int k = 1;
          for (; k + 1 <= m; k += 2) {
            sa = sa + w[k] * A[x - k]; sm = sm + w[k] * M[x - k]; sb = sb + w[k] * Bv[x - k];
            ta = ta + w[k + 1] * A[x - k - 1]; tm = tm + w[k + 1] * M[x - k - 1]; tb = tb + w[k + 1] * Bv[x - k - 1];
          }
          if (k <= m) { sa = sa + w[k] * A[x - k]; sm = sm + w[k] * M[x - k]; sb = sb + w[k] * Bv[x - k]; }
          sa = sa + ta; sm = sm + tm; sb = sb + tb;
          A[x] = tA * sa * (1.0 / x); M[x] = tM * sm * (1.0 / x); Bv[x] = tB * sb * (1.0 / x);
        }
        const double den = M[y], eps = 1e-10;
        double nain = 0.0;
        for (int rr = 0; rr <= y; ++rr) {
          const double prev = nain;
          nain += A[y - rr] * Bv[rr] / den;
          if (nain > u) {
            if (nain - u > eps && u - prev > eps) r = rr;
            break;
          }
        }
        if (r >= 0) { data(0, t - 1) = r + innovations(0, t - N - 1); continue; }
      }
      if (p == 2 && ho_direct_mode != 2 && th[1] >= 0 && th[2] >= 0 && th[3] >= 0 && th[5] >= 0 && th[6] >= 0 && th[7] >= 0 &&
          (ho_direct_mode == 1 || ho_direct2_cost(h[0], h[1]) < ho_table2_cost(h[0], h[1]))) {
        d2.set(th.data(), h[0], h[1]);
        const double den = d2.den();
        if (den > 1e-280) {
          double nain = 0.0;
          int rd = -1;
          for (int k = 0; k <= hsum; ++k) { nain += d2.col(k) / den; if (nain > u) { rd = k; break; } }
          if (rd >= 0 || std::isfinite(nain)) { data(0, t - 1) = (rd >= 0 ? rd : hsum) + innovations(0, t - N - 1); continue; }
        }
      }
      Cond& e = one;
      // extent of the first try: about the 1 - 1e-3 quantile of the shared part (normal bound), rounded up to
      // a multiple of HO_DRAW_BLOCK, so that the windows (and their layouts) repeat from step to step. Only
      // the columns up to the draw are computed, the extent does not change the draw (a miss is retried).
      const double sh = (mu - lam) / (gp ? 1.0 - eta : 1.0), sdv = std::sqrt(sh / (gp ? (1.0 - eta) * (1.0 - eta) : 1.0));
      const double qd = sh + 4.0 * sdv + 3.0;   // (not finite for eta = 1: the whole range)
      const int rq = qd < hsum ? HO_DRAW_BLOCK * (static_cast<int>(qd) / HO_DRAW_BLOCK + 1) : hsum;
      // the layouts of a window (history, rmax) do not depend on the rates: kept per window (bounded); a small
      // window is kept at the first visit, a large one at the second
      // draws r from the window (history, 0..rmax); -1 if the cumulative sum does not exceed u within rmax
      double npref = 1.0;
      for (int j = 0; j < p; ++j) npref *= h[j] + 1.0;
      const bool keep_first = npref <= 4096.0;
      auto cond = [&](int rmax) {
        int rd = -1;
        uint64_t key = static_cast<uint64_t>(rmax);
        for (int j = 0; j < p; ++j) key = (key << 8) | static_cast<uint64_t>(h[j]);
        if (lay_bytes >= ho_sim_cache_cap() / 4) { ho_cond(p, th.data(), w.data(), Ke, h.data(), rmax, e.run, 0, 0, &ws, 0, 0, &u, &rd, cores); return rd; }
        LayPair& lp = lays[key];
        if (!lp.built) {
          if (!lp.seen && !keep_first) { lp.seen = true; lay_bytes += sizeof(LayPair); ho_cond(p, th.data(), w.data(), Ke, h.data(), rmax, e.run, 0, 0, &ws, 0, 0, &u, &rd, cores); return rd; }
          ho_cond_layouts(p, h.data(), rmax, Ke, lp.l1, lp.l0);
          lp.l1.trim(); lp.l0.trim();
          lp.built = true;
          lay_bytes += lp.l1.cap_bytes() + lp.l0.cap_bytes();
        }
        ho_cond(p, th.data(), w.data(), Ke, h.data(), rmax, e.run, 0, 0, &ws, &lp.l1, &lp.l0, &u, &rd, cores);
        return rd;
      };
      e.rmax = std::min(hsum, rq);
      int tried = -1;   // largest extent built for this step (ho_fit_rmax)
      for (;;) {
        try {
          r = cond(e.rmax);
        } catch (const HoMemError&) {   // a smaller extent than e.rmax may fit and hold the draw
          const int f = ho_fit_rmax(p, h.data(), Ke, tried, e.rmax);
          if (f < 0) throw;
          e.rmax = f;
          r = cond(f);
        }
        if (r >= 0) break;
        if (e.rmax >= hsum) { r = hsum; break; }
        tried = e.rmax;
        e.rmax = std::min(hsum, 2 * e.rmax + 2);
      }
      data(0, t - 1) = r + innovations(0, t - N - 1);
      continue;
    }
    const int rq = ho_gp_quantile(mu - lam, eta, gp, 1e-3);
    cache.clear();    // at most nrep entries
    // one box table over 0..(a high quantile of the replicates' histories) at this t, with the
    // rates of this t, serves the histories inside it (a cell does not depend on the extent of
    // the box); the others use the tables of their window, copying the runs inside the box
    int hm[HO_MAX_D] = {0}, hsmax = 0;
    {
      std::vector<int> col(nrep);
      std::vector<int> hs(nrep, 0);
      for (int j = 0; j < p; ++j) {
        for (int b = 0; b < nrep; ++b) {
          const int v = data(b, t - p - 1 + j);
          if (v < 0) stop("coconots: negative or missing counts in the simulation history");
          if (v > MAX_COUNT) count_limit_error(v);
          col[b] = v; hs[b] += v;
        }
        const std::size_t q = static_cast<std::size_t>(HO_SIM_Q * (nrep - 1));
        std::nth_element(col.begin(), col.begin() + q, col.end());
        hm[j] = col[q];
      }
      hsmax = *std::max_element(hs.begin(), hs.end());
    }
    const int rbox = std::min(hsmax, rq);
    double bcells = rbox + 1.0;
    for (int j = 0; j < p; ++j) bcells *= hm[j] + 1.0;
    use_box = nrep > 1 && 8.0 * bcells <= ho_sim_box_cap() / 2;   // p1 and p0: at most the cap of the box
    if (use_box) ho_box_fill(B, p, th.data(), w.data(), Ke, hm, rbox);
    for (int b = 0; b < nrep; ++b) {
      cur_b = b;
      int hsum = 0;
      uint32_t key = 0;
      for (int j = 0; j < p; ++j) {
        h[j] = data(b, t - p - 1 + j);
        hsum += h[j];
        key = (key << 8) | static_cast<uint32_t>(h[j]);
      }
      bool in = use_box;
      for (int j = 0; j < p; ++j) in = in && h[j] <= hm[j];
      if (in) {
        long long po = 0, po0 = 0;
        for (int j = 0; j < p; ++j) po += static_cast<long long>(h[j]) * B.l1.pstr[j];
        for (int j = 0; j < p - 1; ++j) po0 += static_cast<long long>(h[j]) * B.l0.pstr[j];
        const int rm = std::min(rbox, hsum);
        const int r0 = ho_draw_r(&B.p1[po * B.l1.rl], B.p0[po0 * B.l0.rl + h[p - 1]], rm, uniform(b, t - N - 1));
        if (r0 >= 0 || rm >= hsum) {
          data(b, t - 1) = (r0 >= 0 ? r0 : hsum) + innovations(b, t - N - 1);
          continue;
        }
      }
      Cond& e = cache[key];
      // table of extent want, or the largest smaller one that fits above the extent tried before (ho_fit_rmax)
      auto build = [&](int want, int tried) {
        try {
          e.den = ho_cond(p, th.data(), w.data(), Ke, h.data(), want, e.run, use_box ? &B : 0, 0, &ws, 0, 0, 0, 0, cores);
          e.rmax = want;
        } catch (const HoMemError&) {
          const int f = ho_fit_rmax(p, h.data(), Ke, tried, want);
          if (f < 0) throw;
          e.den = ho_cond(p, th.data(), w.data(), Ke, h.data(), f, e.run, use_box ? &B : 0, 0, &ws, 0, 0, 0, 0, cores);
          e.rmax = f;
        }
      };
      if (e.run.empty()) build(std::min(hsum, rq), -1);
      int r;
      for (;;) {
        r = ho_draw_r(e.run.data(), e.den, e.rmax, uniform(b, t - N - 1));
        if (r >= 0) break;
        if (e.rmax >= hsum) { r = hsum; break; }
        build(std::min(hsum, 2 * e.rmax + 2), e.rmax);
      }
      data(b, t - 1) = r + innovations(b, t - N - 1);
    }
    checkUserInterrupt();
  }
  } catch (const std::runtime_error& e) { ho_sim_rethrow(e, p, h.data(), cur_b, cur_t); }
  return data;
}

// One path: simHOcovmulti with one row.
// [[Rcpp::export]]
std::vector<int> simHOcov(int p, bool gp, NumericVector alpha, double eta, NumericVector beta,
                          int T, int N, std::vector<int> data, NumericMatrix xreg,
                          const std::vector<double>& uniform, const std::vector<int>& innovations,
                          std::string link_function)
{
  IntegerMatrix D(1, data.size()), I(1, innovations.size());
  NumericMatrix U(1, uniform.size());
  for (std::size_t i = 0; i < data.size(); ++i) D(0, i) = data[i];
  for (std::size_t i = 0; i < uniform.size(); ++i) U(0, i) = uniform[i];
  for (std::size_t i = 0; i < innovations.size(); ++i) I(0, i) = innovations[i];
  IntegerMatrix out = simHOcovmulti(p, gp, alpha, eta, beta, T, N, D, xreg, U, I, link_function);
  return std::vector<int>(out.begin(), out.end());
}


// Evaluation route of the one-path draw of order 2 (0 by cost estimate, 1 direct, 2 tables); for tests.
// [[Rcpp::export]]
void ho_set_direct_mode(int mode) { ho_direct_mode = mode; }

// Law of the carried-over part R of order 2, g[r] = P(R = r | hist), r = 0..sum(hist), from the window rates
// theta (by mask, size 8; theta[4] is ignored) by the direct sum (direct) or the tables of ho_cond; for tests.
// [[Rcpp::export]]
std::vector<double> ho_g2(std::vector<double> theta, double eta, bool gp, std::vector<int> hist, bool direct)
{
  if (theta.size() != 8 || hist.size() != 2 || hist[0] < 0 || hist[1] < 0) stop("order 2: theta of size 8 and two counts");
  const int rm = hist[0] + hist[1];
  theta[4] = 0.0;
  std::vector<double> g(rm + 1);
  if (direct) {
    HoDirect2 d;
    d.init(gp, eta);
    d.set(theta.data(), hist[0], hist[1]);
    const double den = d.den();
    for (int r = 0; r <= rm; ++r) g[r] = d.col(r) / den;
  } else {
    std::vector<double> w, run;
    ho_borel<double>(eta, gp ? MAX_COUNT : 1, gp, w);
    const double den = ho_cond(2, theta.data(), w.data(), gp ? MAX_COUNT : 1, hist.data(), rm, run);
    for (int r = 0; r <= rm; ++r) g[r] = run[r] / den;
  }
  return g;
}


// Lag sets as masks over the lags (bit l-1 <-> lag l), in the order of the
// alpha coefficients: by size, then lexicographic.
// [[Rcpp::export]]
std::vector<int> ho_lagsets(int p) { return ho_lagsets_vec(p); }

// Size of the layout of the windows (rows of win, d columns) for the tests: c(prefix offset space, prefixes of the
// closure, cells, bytes the size check of Layout::build counts, lower bound of them that refuses early). K = 1: Poisson; single: the rule of the simulators. The limit is not applied.
// [[Rcpp::export]]
NumericVector ho_layout_stats(int d, IntegerMatrix win, int K, int ord, bool single)
{
  const int nw = win.nrow();
  std::vector<int> w(static_cast<std::size_t>(nw) * d);
  for (int i = 0; i < nw; ++i) for (int j = 0; j < d; ++j) w[static_cast<std::size_t>(i) * d + j] = win(i, j);
  Layout L;
  L.stats = true;
  L.build(d, w.data(), nw, K, ord, single);
  NumericVector out(5);
  out[0] = L.npref; out[1] = static_cast<double>(L.pref.size()); out[2] = L.ncells; out[3] = L.chk; out[4] = L.chk_lower;
  return out;
}

// Memory limit of one evaluation of the table recursion (bytes), returns the previous value. The default is
// HO_MEM_CAP; the simulators raise it (cocoSim_ho) because a rare history of large counts needs the table of
// its whole window (a few GB at order 4), which only has to exist for the draw of one step. bytes <= 0:
// the default; the limit never goes below the default and not above 40 percent of the physical memory
// (when known).
// [[Rcpp::export]]
double ho_mem_limit(double bytes)
{
  const double old = HO_MEM_LIMIT;
  if (bytes < 0) { HO_MEM_LIMIT = -bytes; return old; }   // tests: exactly -bytes, no lower bound
  double lim = bytes > 0 ? bytes : HO_MEM_CAP;
#if defined(_SC_PHYS_PAGES) && defined(_SC_PAGESIZE)
  const double phys = static_cast<double>(sysconf(_SC_PHYS_PAGES)) * static_cast<double>(sysconf(_SC_PAGESIZE));
  if (phys > 0) lim = std::min(lim, 0.4 * phys);
#endif
  HO_MEM_LIMIT = std::max(lim, HO_MEM_CAP);
  return old;
}


// Memory budget of the simulators for the box, the cache and the workspace of the tables together (bytes; <= 0:
// the default 2e9), returns the previous value. Larger single tables are allowed up to ho_mem_limit, see
// HO_SIM_BUDGET; settable for tests.
// [[Rcpp::export]]
double ho_sim_budget(double bytes)
{
  const double old = HO_SIM_BUDGET;
  HO_SIM_BUDGET = bytes > 0 ? bytes : HO_MEM_CAP;
  return old;
}

// Text of the notice about the window tables above the budget that the simulators built since the last call
// ("" if none), and reset; the R wrapper of the simulators turns it into a warning.
// [[Rcpp::export]]
std::string ho_sim_notice()
{
  if (ho_notice.n == 0) return std::string();
  char buf[600];
  std::snprintf(buf, sizeof(buf),
                "the simulation built %d window table(s) above the %.1f GB that the simulators keep for tables and "
                "caches together; the largest needed %.1f GB (order %d, history %s). Box and cache were released "
                "for them and each table was freed after its draw. A single table may use up to the limit of "
                "%.1f GB; larger ones stop with an error naming the history.",
                ho_notice.n, HO_SIM_BUDGET / 1e9, ho_notice.bytes / 1e9, ho_notice.p,
                ho_hist_string(ho_notice.p, ho_notice.hist).c_str(), HO_MEM_LIMIT / 1e9);
  ho_notice = HoSimNotice();
  return std::string(buf);
}

// Unit rates (lambda = 1) by mask (bit j-1 <-> element j of the window, bit p
// the newest observation) from the natural alphas (nat) or the unconstrained
// coordinates z_u of the fractions u_T = expit(z_T), T = 1..2^p-1 (or, with
// box, the fractions u_T themselves).
// [[Rcpp::export]]
std::vector<double> ho_rates(std::vector<double> q, int p, bool nat, bool box = false)
{
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  if (static_cast<int>(q.size()) != (1 << p) - 1) stop("wrong number of coordinates");
  std::vector<double> c;
  if (nat) ho_rates_alpha<double>(p, q.data(), c); else ho_rates_flow<double>(p, q.data(), c, !box);
  return c;
}


// q(x | hist) for x = 0..xmax by the recursion tables on the closure of the window
// (hist, xmax); theta by mask (size 2^{p+1}), hist = (x_{t-p}, ..., x_{t-1}).
std::vector<double> ho_pmf(int p, const double* theta, double eta, bool gp, const int* hist, int xmax)
{
  int K = xmax;
  for (int j = 0; j < p; ++j) K = std::max(K, hist[j]);
  const int Ke = gp ? K : 1;
  std::vector<double> w, run;
  ho_borel<double>(eta, Ke, gp, w);
  if (p == 1) {   // as ho_term1: one-dimensional tables and a convolution over r
    const int y = hist[0], m = std::min(xmax, y);
    std::vector<double> A(y + 1), B(m + 1), D(xmax + 1), M(y + 1), out(xmax + 1);
    ho_pan1<double>(theta[1], w.data(), Ke, y, A.data());
    ho_pan1<double>(theta[3], w.data(), Ke, m, B.data());
    ho_pan1<double>(theta[2], w.data(), Ke, xmax, D.data());
    ho_pan1<double>(theta[1] + theta[3], w.data(), Ke, y, M.data());
    const double pre = std::exp(-theta[2]) / M[y];
    double mx = 0.0;
    for (int x = 0; x <= xmax; ++x) {
      double s = 0.0;
      for (int r = 0; r <= std::min(x, y); ++r) s += A[y - r] * B[r] * D[x - r];
      out[x] = pre * s;
      mx = std::max(mx, s);
    }
    if (M[y] > HO_XD_LO && M[y] < HO_XD_HI && mx > HO_XD_LO && mx < HO_XD_HI) return out;
    // tables outside the range of double: the same sums in extended range
    std::vector<XD> xA(y + 1), xB(m + 1), xD(xmax + 1), xM(y + 1), xw(w.begin(), w.end());
    ho_pan1<XD>(XD(theta[1]), xw.data(), Ke, y, xA.data());
    ho_pan1<XD>(XD(theta[3]), xw.data(), Ke, m, xB.data());
    ho_pan1<XD>(XD(theta[2]), xw.data(), Ke, xmax, xD.data());
    ho_pan1<XD>(XD(theta[1] + theta[3]), xw.data(), Ke, y, xM.data());
    for (int x = 0; x <= xmax; ++x) {
      XD s;
      for (int r = 0; r <= std::min(x, y); ++r) s = s + xA[y - r] * xB[r] * xD[x - r];
      out[x] = std::exp(-theta[2]) * xd_ratio(s, xM[y]);
    }
    return out;
  }
  const double den = ho_cond(p, theta, w.data(), Ke, hist, xmax, run), pre = std::exp(-theta[1 << p]);
  std::vector<double> out(xmax + 1);
  for (int x = 0; x <= xmax; ++x) out[x] = pre * run[x] / den;
  return out;
}


// Law of the carried-over part R given hist: g[r] = P(R = r | hist) for r = 0..rmax, as in
// ho_rmoments (window rates without the singleton {p+1}). X_t = R + Z with Z ~ GP(theta[2^p], eta)
// independent of R, so q(x | hist) = sum_r g[r] z[x - r] and the table does not depend on x.
// rmax starts at least at rmin (the largest observed count, which makes p(x_t) exact), is capped by
// sum(hist) and grows until g carries 1 - HO_G_TAIL of its mass (then from its mean and sd).
const double HO_G_TAIL = 1e-14;
void ho_rlaw(int p, const double* theta, double eta, bool gp, const int* hist, int rmin,
             std::vector<double>& g, MemGate* gate, HoWork* ws) {
  std::vector<double> th(theta, theta + (2 << p)), w, run;
  th[1 << p] = 0.0;
  int hsum = 0, hmax = 0;
  for (int j = 0; j < p; ++j) { hsum += hist[j]; hmax = std::max(hmax, hist[j]); }
  hsum = std::min(hsum, MAX_COUNT);   // X >= R, counts above the cap are outside the model
  // first rmax: mean + 10 sd of R if the series is near stationarity (E R about E X - E Z, sd about sqrt(E R)
  // over (1 - eta)^1.5); a short start is extended below
  const double mR = std::max(hsum / static_cast<double>(p) - theta[1 << p] / (1.0 - eta), 1.0);
  int rmax = std::min(std::max(std::max(rmin, 1), static_cast<int>(std::ceil(mR + 10.0 * std::sqrt(mR) / std::pow(1.0 - eta, 1.5)))), hsum);
  for (;;) {
    const int Ke = gp ? std::max(hmax, rmax) : 1;
    ho_borel<double>(eta, Ke, gp, w);
    const double den = ho_cond(p, th.data(), w.data(), Ke, hist, rmax, run, 0, gate, ws);
    double mass = 0.0, mean = 0.0, m2 = 0.0;
    g.resize(rmax + 1);
    for (int r = 0; r <= rmax; ++r) {
      g[r] = run[r] / den; mass += g[r]; mean += r * g[r]; m2 += r * r * g[r];
    }
    if (rmax >= hsum || !(mass < 1.0 - HO_G_TAIL)) return;   // (not finite: the caller checks)
    const double sd = std::sqrt(std::max(m2 / mass - (mean / mass) * (mean / mass), 0.0));
    rmax = std::min(hsum, std::max(rmax + 1 + rmax / 8, static_cast<int>(std::ceil(mean / mass + 10.0 * sd))));
  }
}

// pmf of GP(theta, eta) (Poisson for eta = 0, !gp) on 0..K
void ho_innov(double theta, double eta, bool gp, int K, std::vector<double>& z) {
  z.resize(K + 1);
  z[0] = std::exp(-theta);
  for (int k = 1; k <= K; ++k)
    z[k] = gp ? std::exp(std::log(theta) + (k - 1) * std::log(theta + eta * k) - theta - eta * k - std::lgamma(k + 1.0))
              : std::exp(k * std::log(theta) - theta - std::lgamma(k + 1.0));
}

// Mean and variance of the carried-over part R given hist (X_t = R + innovation, the
// innovation GP(theta[2^p], eta) independent of R): g(r | hist) = P~^R(hist, r) / P~_p(hist)
// from the window rates without the singleton {p+1}. R is the sum of components bounded by
// the entries of hist, so R <= sum(hist) and g is summed over its whole support.
void ho_rmoments(int p, const double* theta, double eta, bool gp, const int* hist,
                 double& mean, double& var)
{
  std::vector<double> th(theta, theta + (2 << p));
  th[1 << p] = 0.0;
  int rmax = 0, K = 0;
  for (int j = 0; j < p; ++j) { rmax += hist[j]; K = std::max(K, hist[j]); }
  rmax = std::min(rmax, MAX_COUNT);   // X >= R, counts above the cap are outside the model
  K = std::max(K, rmax);
  std::vector<double> w, run;
  ho_borel<double>(eta, gp ? K : 1, gp, w);
  const double den = ho_cond(p, th.data(), w.data(), gp ? K : 1, hist, rmax, run);
  mean = 0.0; var = 0.0;
  for (int r = 0; r <= rmax; ++r) mean += r * run[r] / den;
  for (int r = 0; r <= rmax; ++r) var += (r - mean) * (r - mean) * run[r] / den;
}


// Mean and variance of R by size biasing (no sum over r). With a_T = theta[T | 2^p] the rate of
// the component shared by the lag set T and the current position, P the joint pmf of the lag
// window (rates theta[T] + theta[T | 2^p]) and w_k = k B_eta(k):
//   E[R | y] P(y)   = sum_T a_T sum_k w_k P(y - k 1_T)
//   E[R^2 | y] P(y) = sum_T a_T sum_k k w_k P(y - k 1_T)
//                     + sum_{T,U} a_T a_U sum_{k,l} w_k w_l P(y - k 1_T - l 1_U),
// with all arguments inside the box 0..y. One dense table of P on a box that contains the
// histories serves every history in it (the cells do not depend on the extent of the box).
const double HO_BOX_COMMON = 16777216.0;  // cells of a box shared by all histories at most
const double HO_BOX_OWN = 4194304.0;      // cells of the box of one history at most

struct LagBox {
  Layout l;
  std::vector<double> P;
};

void ho_lagbox(LagBox& B, int p, const double* th, const double* w, int Ke, const int* ext) {
  const int top = 1 << p;
  B.l.set_box(p, ext);
  B.l.rule = ho_rule_for(Ke, true);
  std::vector<double> m(top, 0.0);
  for (int T = 1; T < top; ++T) m[T] = th[T] + th[T | top];
  B.P.resize(B.l.ncells);
  ho_fill<double>(B.l, m.data(), w, Ke, B.P.data(), 1);
}

void ho_rmoments_box(const LagBox& B, int p, const double* th, const double* w, int K, const int* y,
                     double& mean, double& var) {
  const int top = 1 << p, BIG = 1 << 30;
  int str[HO_MAX_D], sT[16], mn[16];
  for (int j = 0; j + 1 < p; ++j) str[j] = B.l.pstr[j] * B.l.rl;
  str[p - 1] = 1;
  long c0 = 0;
  for (int j = 0; j < p; ++j) c0 += static_cast<long>(y[j]) * str[j];
  for (int T = 1; T < top; ++T) {
    sT[T] = 0; mn[T] = BIG;
    for (int j = 0; j < p; ++j)
      if ((T >> j) & 1) { sT[T] += str[j]; mn[T] = std::min(mn[T], y[j]); }
  }
  const double* P = B.P.data();
  double S1 = 0.0, S2 = 0.0;
  for (int T = 1; T < top; ++T) {
    const double aT = th[T | top];
    if (aT == 0.0) continue;
    const int kt = std::min(mn[T], K);
    for (int k = 1; k <= kt; ++k) {
      const double v = aT * w[k] * P[c0 - k * sT[T]];
      S1 += v; S2 += k * v;
    }
    for (int U = T; U < top; ++U) {   // pairs (T, U) and (U, T) together
      const double aU = th[U | top];
      if (aU == 0.0) continue;
      const int lim = (T & U) ? mn[T & U] : BIG, lt = std::min(mn[U], K);
      double s = 0.0;
      for (int k = 1; k <= kt; ++k)
        for (int l = 1; l <= lt && k + l <= lim; ++l) s += w[k] * w[l] * P[c0 - k * sT[T] - l * sT[U]];
      S2 += (T == U ? 1.0 : 2.0) * aT * aU * s;
    }
  }
  mean = S1 / P[c0];
  var = S2 / P[c0] - mean * mean;
}

// ho_rmoments_box on the shared box (if not null) or on a box of the history alone (at most
// HO_BOX_OWN cells, checked by ho_assess).
void ho_rmoments_fast(int p, const double* theta, double eta, bool gp, const int* hist, const LagBox* shared,
                      const double* ws, int Ks, double& mean, double& var) {
  if (shared) { ho_rmoments_box(*shared, p, theta, ws, Ks, hist, mean, var); return; }
  int ext[HO_MAX_D], K = 1;
  for (int j = 0; j < p; ++j) { ext[j] = hist[j] + 1; K = std::max(K, hist[j]); }   // cells <= HO_BOX_OWN (ho_assess)
  if (!gp) K = 1;
  std::vector<double> w;
  ho_borel<double>(eta, K, gp, w);
  LagBox B;
  ho_lagbox(B, p, theta, w.data(), K, ext);
  ho_rmoments_box(B, p, theta, w.data(), K, hist, mean, var);
}

// The finite sum of ho_rmoments for one history (reference for tests).
// [[Rcpp::export]]
std::vector<double> ho_rmoments_ref(int p, std::vector<double> theta, double eta, bool gp, std::vector<int> hist)
{
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  if (static_cast<int>(theta.size()) != (2 << p) || static_cast<int>(hist.size()) != p)
    stop("wrong dimensions");
  double m, v;
  ho_rmoments(p, theta.data(), eta, gp, hist.data(), m, v);
  return std::vector<double>{m, v};
}


// Transition probabilities q(x | hist), x = 0..xmax, for component rates
// theta (by mask, size 2^{p+1}) and eta; hist = (x_{t-p}, ..., x_{t-1}).
// [[Rcpp::export]]
std::vector<double> ho_density(int p, std::vector<double> theta, double eta, bool gp,
                               std::vector<int> hist, int xmax)
{
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  if (static_cast<int>(theta.size()) != (2 << p) || static_cast<int>(hist.size()) != p)
    stop("wrong dimensions");
  return ho_pmf(p, theta.data(), eta, gp, hist.data(), xmax);
}


// One-step predictive summaries of the observations t = p+1, ..., T (rows
// i = t-p-1), computed in one pass without returning the pmfs. Columns:
//   p(x_t), sum_x p(x)^2, ranked probability score, F(x_t - 1), F(x_t),
//   conditional mean, conditional variance
// (columns 1-5: sums of the pmf over 0..K, K the upper limit below; the moments are
// exact, E R + lambda/(1-eta) and Var R + lambda/(1-eta)^3 with R the carried-over
// part, see ho_rmoments_box (size biasing; ho_rmoments, the finite sum over r, is the reference
// for tests); NA if moments = false). lambda: one value
// (constant rate: one pmf per distinct history) or one per row (covariates,
// lambda_t = link(x_t' beta): one pmf per row). The upper limit K of a pmf
// starts at max(lower, x_t over the rows sharing the history) and doubles
// until the mass is at least 1 - tol, at most MAX_COUNT; if the cap is hit
// with less mass, one warning. Threads work on distinct pmfs and write
// disjoint rows, so the result does not depend on the number of threads.
// [[Rcpp::export]]
NumericMatrix ho_assess(int p, bool gp, NumericVector lambda, NumericVector alpha, double eta,
                        IntegerVector data, int lower, double tol, bool moments, int cores)
{
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  if (static_cast<int>(alpha.size()) != (1 << p) - 1) stop("wrong number of alpha parameters");
  const int T = data.size(), n = T - p;
  if (n < 1) stop("the series is too short for the order");
  const bool cov = lambda.size() != 1;
  if (cov && lambda.size() != n) stop("lambda must have length 1 or length(data) - order");
  if (lower < 0 || lower > MAX_COUNT) stop("lower must be between 0 and %d", MAX_COUNT);
  for (int t = 0; t < T; ++t)
    if (data[t] == NA_INTEGER || data[t] < 0 || data[t] > MAX_COUNT)
      stop("counts must be integers between 0 and %d", MAX_COUNT);
  std::vector<double> unit;
  ho_rates_alpha<double>(p, &alpha[0], unit); ho_clamp_rates(unit);
  const std::vector<int> x(data.begin(), data.end());

  // rows with the same pmf: the same history (constant rate) or one row each
  std::vector<std::vector<int> > rows;
  {
    std::unordered_map<unsigned, int> seen;
    for (int i = 0; i < n; ++i) {
      unsigned key = i;
      if (!cov) {
        key = 0;
        for (int j = 0; j < p; ++j) key = key * 256u + static_cast<unsigned>(x[i + j]);
      }
      auto it = seen.find(key);
      if (it == seen.end()) {
        it = seen.insert(std::make_pair(key, static_cast<int>(rows.size()))).first;
        rows.push_back(std::vector<int>());
      }
      rows[it->second].push_back(i);
    }
  }
  const int ng = static_cast<int>(rows.size());
  NumericMatrix res(n, 7);
  double* o = &res[0];
  std::vector<char> capped(ng, 0);
  // moments without covariates: one box table for all histories if it is not too large
  LagBox shared;
  std::vector<double> ws;
  int Ks = 1;
  bool use_shared = false;
  if (moments && !cov) {
    int ext[HO_MAX_D] = {1, 1, 1, 1, 1};
    double cells = 1.0;
    for (int g = 0; g < ng; ++g)
      for (int j = 0; j < p; ++j) {
        ext[j] = std::max(ext[j], x[rows[g][0] + j] + 1);
        Ks = std::max(Ks, x[rows[g][0] + j]);
      }
    for (int j = 0; j < p; ++j) cells *= ext[j];
    if (cells <= HO_BOX_COMMON) {
      std::vector<double> th(unit.size());
      for (std::size_t m = 0; m < th.size(); ++m) th[m] = lambda[0] * unit[m];
      if (!gp) Ks = 1;
      ho_borel<double>(eta, Ks, gp, ws);
      ho_lagbox(shared, p, th.data(), ws.data(), Ks, ext);
      use_shared = true;
    }
  }
  // moments of a history whose own box is above HO_BOX_OWN cells: the counts are too large (checked here, on
  // the main thread; the finite sum over r needs R up to sum(hist), which exceeds MAX_COUNT for such boxes).
  double maxbox = 1.0;   // largest own box (cells) of a history, reserved once per thread
  for (int g = 0; g < ng; ++g) {
    double npref = 1.0;
    for (int j = 0; j < p; ++j) npref *= x[rows[g][0] + j] + 1.0;
    maxbox = std::max(maxbox, npref);
    if (moments && !use_shared && npref > HO_BOX_OWN)
      ho_error("the counts are too large for conditional moments at order " + std::to_string(p) +
               ": the box of the history has " + std::to_string(static_cast<long long>(npref)) +
               " cells (product of count + 1), above " + std::to_string(static_cast<long long>(HO_BOX_OWN)));
  }
  // memory: the tables of one history (ho_cond, p > 1) are charged to a shared budget, a worker waits
  // until its tables fit, so the threads together stay under the cap whatever the counts are. Outside
  // the budget: the result, the shared box and (own box) one box of at most HO_BOX_OWN cells per thread.
  // The own boxes are sized by the largest history; the threads are bounded so that their boxes take at
  // most half of the cap (at least one thread), the budget of the gate never falls below a quarter of it.
  const double fixed = 8.0 * shared.P.size() + 16.0 * n + 1e6;
  const double box = moments && !use_shared ? 8.0 * std::min(maxbox, HO_BOX_OWN) : 0.0;
  int nthreads = resolve_threads(ng, cores);
  if (box > 0.0) nthreads = std::max(1, std::min(nthreads, static_cast<int>(0.5 * HO_MEM_CAP / box)));
  MemGate gate(std::max(0.25 * HO_MEM_CAP, HO_MEM_CAP - (fixed + nthreads * box)), HO_WORK_SHARE);
  // largest tables first (product of count + 1 of the history): a worker's workspace reaches its final
  // size at the first histories and the budget is spent on few large ones; the results do not depend on the order
  std::vector<int> order(ng);
  std::vector<double> npr(ng, 1.0);
  for (int g = 0; g < ng; ++g) { order[g] = g; for (int j = 0; j < p; ++j) npr[g] *= x[rows[g][0] + j] + 1.0; }
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return npr[a] > npr[b]; });
  std::atomic<int> next(0);
  // one item per worker: the worker loop; its workspace and charge are given back when it ends
  parallel_for(nthreads, nthreads, [&](int, int) {
   HoWork hw;
   struct Back { MemGate& g; HoWork& w; ~Back() { w.free_all(); g.release(w.charged); } } back{gate, hw};
   int pos;
   while ((pos = next.fetch_add(1)) < ng) {
    const int g = order[pos];
    const std::vector<int>& R = rows[g];
    const int i0 = R[0];
    const double lam = lambda[cov ? i0 : 0];
    std::vector<double> theta(unit.size());
    for (std::size_t m = 0; m < theta.size(); ++m) theta[m] = lam * unit[m];
    int K = std::max(lower, 1);
    for (std::size_t r = 0; r < R.size(); ++r) K = std::max(K, x[R[r] + p]);
    std::vector<double> d, gr, z;
    if (p > 1) {
      int rmin = 0;
      for (std::size_t r = 0; r < R.size(); ++r) rmin = std::max(rmin, x[R[r] + p]);
      ho_rlaw(p, theta.data(), eta, gp, &x[i0], rmin, gr, &gate, &hw);
    }
    for (;;) {
      if (p > 1) {
        ho_innov(theta[1 << p], eta, gp, K, z);
        d.assign(K + 1, 0.0);
        const int rm = static_cast<int>(gr.size()) - 1;
        for (int k = 0; k <= K; ++k) {
          double v = 0.0;
          for (int r = 0; r <= std::min(k, rm); ++r) v += gr[r] * z[k - r];
          d[k] = v;
        }
      } else {
        d = ho_pmf(p, theta.data(), eta, gp, &x[i0], K);
      }
      double mass = 0.0;
      for (int k = 0; k <= K; ++k) mass += d[k];
      if (!(mass < 1.0 - tol)) break;     // enough mass (or not finite: the caller checks)
      if (K >= MAX_COUNT) { capped[g] = 1; break; }
      K = std::min(std::max(2 * K, 8), MAX_COUNT);
    }
    std::vector<double> F(K + 1), suf(K + 2, 0.0);
    double s = 0.0, s2 = 0.0, s2F = 0.0, mean = NA_REAL, var = NA_REAL;
    for (int k = 0; k <= K; ++k) {
      s += d[k]; F[k] = s; s2 += d[k] * d[k]; s2F += s * s;
    }
    for (int k = K; k >= 0; --k) suf[k] = suf[k + 1] + F[k];
    if (moments) {
      ho_rmoments_fast(p, theta.data(), eta, gp, &x[i0], use_shared ? &shared : 0, ws.data(), Ks, mean, var);
      if (!(std::isfinite(mean) && std::isfinite(var) && var >= 0.0)) {
        // The size-biased formula divides by the joint pmf of the lag window, which underflows to 0 when the
        // window rates are huge (alpha sum at 1, small innovation rate) and can cancel in the variance. The law
        // of R given the history is normalised and stays finite: take the moments from it.
        if (p > 1) {
          double mass = 0.0, m1 = 0.0, m2 = 0.0;
          for (std::size_t r = 0; r < gr.size(); ++r) mass += gr[r];
          for (std::size_t r = 0; r < gr.size(); ++r) m1 += r * gr[r] / mass;
          for (std::size_t r = 0; r < gr.size(); ++r) m2 += (r - m1) * (r - m1) * gr[r] / mass;
          mean = m1; var = m2;
        } else {
          ho_rmoments(p, theta.data(), eta, gp, &x[i0], mean, var);
        }
      }
      mean += lam / (1.0 - eta);
      var += lam / std::pow(1.0 - eta, 3);
    }
    for (std::size_t r = 0; r < R.size(); ++r) {
      const int i = R[r], xt = x[i + p];
      o[i] = d[xt];
      o[i + n] = s2;
      o[i + 2 * n] = s2F - 2.0 * suf[xt] + (K + 1 - xt);
      o[i + 3 * n] = xt > 0 ? F[xt - 1] : 0.0;
      o[i + 4 * n] = F[xt];
      o[i + 5 * n] = mean;
      o[i + 6 * n] = var;
    }
   }
  });
  for (int g = 0; g < ng; ++g)
    if (capped[g]) {
      warning("The predictive pmf carries less than 1 - %g of its mass on 0..%d for some "
              "observations; scores, PIT values and moments use the truncated pmf.", tol, MAX_COUNT);
      break;
    }
  return res;
}


// Columns of the Hessian (row b of Hc holds column b): the tangents e_b, NT at a time, through the adjoint
// (one pass carries NT tangents, so the index work of the recursion is shared and the NT chains of every
// sum are independent; each component is computed with the operations of a pass with a single tangent).
// Without covariates the passes run in parallel while their tables fit in HO_HESS_MEM (each on its own
// tables; the threads left over work inside a pass), so small problems, whose levels are too small to
// share, use the threads too.
template <int NT>
void ho_hessian_cols(HOProblem& pr, const HOSpec& sp, const std::vector<double>& qv, bool cov, std::vector<double>& Hc) {
  typedef coco_ad::Dual<double, NT> D;
  const int n = static_cast<int>(qv.size()), nblk = (n + NT - 1) / NT, cores = sp.cores;
  const double colb = sizeof(D) * (static_cast<double>(pr.L1.ncells) + pr.L0.ncells);
  const int tc = cov ? 1 : resolve_threads(nblk, static_cast<int>(std::min<double>(cores, HO_HESS_MEM / colb)));
  parallel_for(nblk, tc, [&](int tid, int blk) {
    HOSpec spc = sp;   // the cores split over the pass threads
    spc.cores = std::max(1, cores / tc + (tid < cores % tc ? 1 : 0));
    std::vector<D> qd(n), gd;
    for (int k = 0; k < n; ++k) {
      qd[k] = D(qv[k]);
      for (int j = 0; j < NT; ++j) qd[k].d[j] = (k == blk * NT + j) ? 1.0 : 0.0;
    }
    ho_negloglik<D>(pr, spc, qd, &gd);
    for (int j = 0; j < NT && blk * NT + j < n; ++j)
      for (int k = 0; k < n; ++k) Hc[static_cast<std::size_t>(blk * NT + j) * n + k] = gd[k].d[j];
  });
}

// Problem handle: the windows of the series (and, once needed, the closure
// structures of the recursion) for repeated evaluations.
// [[Rcpp::export]]
SEXP ho_new(std::vector<int> data, int p)
{
  if (p < 1 || p > 4) stop("order must be between 1 and 4");
  Rcpp::XPtr<HOProblem> ptr(new HOProblem(data, p), true);
  return ptr;
}


// Negative log-likelihood (and gradient with respect to q) of the order-p
// model. q is laid out as: [lambda | zeta] [alpha | z_u] [eta | xi] [beta]
// (see ho_negloglik; nat = TRUE: natural parameters, FALSE: unconstrained
// coordinates z, or the box coordinates (u, lambda, eta) if box = TRUE; nat = TRUE and mean = TRUE: the natural
// coefficients with mu = lambda / (1 - sum(alpha)) in the place of lambda, see ho_rates_alpha_mu). grad: "adjoint" (value, gradient), "hessian" (value, gradient,
// exact Hessian by forward-over-adjoint), "none" (value only) or "hessian_check" (only the memory check of
// a Hessian pass, which stops with an error if the tables of a pass are above the cap).
// [[Rcpp::export]]
List ho_eval(SEXP prob, NumericVector q, bool nat, bool gp, SEXP xreg = R_NilValue,
             std::string link_function = "log", std::string grad = "adjoint", int cores = 1,
             bool box = false, bool mean = false)
{
  Rcpp::XPtr<HOProblem> pr(prob);
  const bool cov = !Rf_isNull(xreg);
  const NumericMatrix X = cov ? NumericMatrix(xreg) : NumericMatrix(0, 0);
  HOSpec sp;
  sp.p = pr->p; sp.gp = gp; sp.mode = nat ? (mean ? 3 : 0) : (box ? 2 : 1); sp.cov = cov;
  sp.link = cov ? parseLinkFunction(link_function) : LINK_LOG;
  sp.X = &X;
  sp.cores = cores;
  const int nU = (1 << sp.p) - 1;
  const int n_fixed = (cov ? 0 : 1) + nU + (gp ? 1 : 0);
  if (static_cast<int>(q.size()) != (cov ? n_fixed + X.ncol() : n_fixed))
    stop("ho_eval: wrong number of parameters");
  if (cov && X.nrow() < static_cast<int>(pr->nterms + pr->p))
    stop("ho_eval: xreg has fewer rows than data");
  const std::vector<double> qv(q.begin(), q.end());
  if (grad == "hessian_check") {
    // the memory check of a Hessian pass with one tangent (tables of dual numbers, twice the size of those of
    // the gradient), without the evaluation: an error with the message of the pass if the tables are above the cap
    typedef coco_ad::Dual<double, 1> D;
    sp.check_only = true;
    std::vector<D> qd(qv.size()), gd;
    for (std::size_t k = 0; k < qv.size(); ++k) qd[k] = D(qv[k]);
    ho_negloglik<D>(*pr, sp, qd, &gd);
    return List::create(_["checked"] = true);
  }
  if (grad == "none")
    return List::create(_["value"] = ho_negloglik<double>(*pr, sp, qv, 0));
  std::vector<double> g;
  const double val = ho_negloglik<double>(*pr, sp, qv, &g);
  if (grad == "adjoint")
    return List::create(_["value"] = val, _["gradient"] = NumericVector(g.begin(), g.end()));
  if (grad != "hessian") stop("grad must be \"adjoint\", \"hessian\" or \"none\"");
  // columns of the Hessian: the tangents e_b through the adjoint, NT = 1, 4 or 8 per pass
  // (ho_hessian_cols<NT>; values of the double evaluation are released first, the tangent
  // tables are larger). Without covariates the passes run in parallel while their tables fit
  // in HO_HESS_MEM (each on its own tables; the threads left over work inside a pass),
  // so small problems, whose levels are too small to share, use the threads too.
  pr->dbuf.clear();
  pr->dbuf.shrink_to_fit();
  const int n = static_cast<int>(qv.size());
  std::vector<double> Hc(static_cast<std::size_t>(n) * n);
  // tangents per pass: the least estimated time among those that fit in memory (time per tangent relative to
  // 4 tangents per pass, measured at orders 3 and 4: 2.4 with one, 1 with 4, 0.84 with 8; ties go to fewer)
  // (tables of the pass: the shared ones, or with covariates one per thread)
  const double cells = cov ? (static_cast<double>(pr->W1.maxcells) + pr->W0.maxcells) * resolve_threads(pr->nterms, cores)
                           : static_cast<double>(pr->L1.ncells) + pr->L0.ncells;
  int nt = 1;
  if (n >= HO_HESS_VEC_MIN) {
    double best = 2.4 * n;
    const int cand[2] = {4, 8};
    const double rel[2] = {1.0, 0.84};
    for (int i = 0; i < 2; ++i) {
      const double t = rel[i] * cand[i] * ((n + cand[i] - 1) / cand[i]);
      if (8.0 * (cand[i] + 1) * cells <= HO_HESS_VEC_MEM && t < best) { nt = cand[i]; best = t; }
    }
  }
  if (nt == 8) ho_hessian_cols<8>(*pr, sp, qv, cov, Hc);
  else if (nt == 4) ho_hessian_cols<4>(*pr, sp, qv, cov, Hc);
  else ho_hessian_cols<1>(*pr, sp, qv, cov, Hc);
  NumericMatrix H(n, n);
  for (int b = 0; b < n; ++b)
    for (int k = 0; k < n; ++k) H(k, b) = Hc[static_cast<std::size_t>(b) * n + k];
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < i; ++j) { const double s = 0.5 * (H(i, j) + H(j, i)); H(i, j) = H(j, i) = s; }
  return List::create(_["value"] = val, _["gradient"] = NumericVector(g.begin(), g.end()),
                      _["hessian"] = H);
}

// Sample autocorrelations (lags 1..nlags, as stats::acf) of every row of y, as a nlags x nrow(y) matrix.
// Same arithmetic as the R version (rowMeans, products rounded to double, sums in long double), without the
// copies of the shifted submatrices; the rows are processed in blocks that stay in the cache.
// [[Rcpp::export]]
NumericMatrix ho_acf_rows(NumericMatrix y, int nlags) {
  const int nB = y.nrow(), T = y.ncol();
  if (nlags < 1 || nlags >= T) Rcpp::stop("nlags must be between 1 and ncol(y) - 1");
  NumericMatrix out(nlags, nB);
  const int bs = std::max(1, std::min(nB, 32768 / std::max(1, nlags + 1)));
  std::vector<double> yc(static_cast<std::size_t>(bs) * T);
  std::vector<long double> acc(static_cast<std::size_t>(bs) * (nlags + 1));
  for (int r0 = 0; r0 < nB; r0 += bs) {
    const int nb = std::min(bs, nB - r0);
    std::fill(acc.begin(), acc.begin() + static_cast<std::size_t>(nb) * (nlags + 1), 0.0L);
    std::vector<long double> mean(nb, 0.0L);
    for (int t = 0; t < T; ++t) for (int r = 0; r < nb; ++r) mean[r] += y(r0 + r, t);
    std::vector<double> mu(nb);
    for (int r = 0; r < nb; ++r) mu[r] = static_cast<double>(mean[r] / T);
    for (int t = 0; t < T; ++t)
      for (int r = 0; r < nb; ++r) yc[static_cast<std::size_t>(t) * nb + r] = y(r0 + r, t) - mu[r];
    for (int t = 0; t < T; ++t) {
      const double* a = &yc[static_cast<std::size_t>(t) * nb];
      for (int r = 0; r < nb; ++r) { const double s = a[r] * a[r]; acc[r] += s; }
      for (int k = 1; k <= nlags && t + k < T; ++k) {
        const double* b = &yc[static_cast<std::size_t>(t + k) * nb];
        long double* ak = &acc[static_cast<std::size_t>(k) * nb];
        for (int r = 0; r < nb; ++r) { const double s = a[r] * b[r]; ak[r] += s; }
      }
    }
    for (int r = 0; r < nb; ++r) {
      const double den = static_cast<double>(acc[r]);
      for (int k = 1; k <= nlags; ++k) out(k - 1, r0 + r) = static_cast<double>(acc[static_cast<std::size_t>(k) * nb + r]) / den;
    }
  }
  return out;
}
