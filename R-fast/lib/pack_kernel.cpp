// Compiled helpers for lib/coefficients.R (loaded by pack_load_kernel(); every function has an R
// fallback there). Each returns exactly what its R counterpart computes: same IEEE operations,
// R's recycling (index i % length) and, for sums of doubles, R's long double accumulation.
#ifdef __clang__
#pragma clang fp contract(off)
#endif
#include <Rcpp.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <Rmath.h>
using namespace Rcpp;

// pack_fit()'s score(): err = |R - X|, rel = err / |X|, rel set to 0 where !big or err <= tol
// (tol = atol, plus zthr where R == 0 and X != 0 when has_z); returns hits (rel <= rel_tol), n
// and max(0, rel[meaningful]). NaN in rel makes hits and max_rel NA / NaN as in R.
// [[Rcpp::export]]
NumericVector pack_score_cpp(NumericVector R, NumericVector X, NumericVector atol, LogicalVector big,
                             LogicalVector meaningful, NumericVector zthr, bool has_z, double rel_tol) {
  R_xlen_t n = X.size();
  if (R.size() != n || big.size() != n || meaningful.size() != n) stop("pack_score_cpp: sizes differ");
  R_xlen_t na = atol.size(), nz = zthr.size();
  double hits = 0, mx = 0;
  bool na_hits = false, nan_max = false;
  for (R_xlen_t i = 0; i < n; i++) {
    double x = X[i], r = R[i];
    double err = std::fabs(r - x);
    double rel = err / std::fabs(x);
    double tol = atol[i % na];
    if (has_z) tol = tol + (double)(r == 0 && x != 0) * zthr[i % nz];
    if (!big[i] || err <= tol) rel = 0;
    if (std::isnan(rel)) na_hits = true; else if (rel <= rel_tol) hits++;
    if (meaningful[i]) {
      if (std::isnan(rel)) nan_max = true; else if (rel > mx) mx = rel;
    }
  }
  return NumericVector::create(_["hits"] = na_hits ? NA_REAL : hits, _["n"] = (double)n,
                               _["max_rel"] = nan_max ? R_NaN : mx);
}

// sum(log2(1 + abs(d))) for d = a - b (pack_encode_table()'s cost of a residual stream), without
// allocating d. a and b are the integer-valued differences, as doubles.
// [[Rcpp::export]]
double pack_cost_diff_cpp(NumericVector a, NumericVector b) {
  R_xlen_t n = a.size();
  if (b.size() != n) stop("pack_cost_diff_cpp: sizes differ");
  long double s = 0;
  for (R_xlen_t i = 0; i < n; i++) s += std::log2(1 + std::fabs(a[i] - b[i]));
  return (double)s;
}

// sum(log2(1 + abs(d))).
// [[Rcpp::export]]
double pack_cost_cpp(NumericVector d) {
  long double s = 0;
  for (R_xlen_t i = 0; i < d.size(); i++) s += std::log2(1 + std::fabs(d[i]));
  return (double)s;
}

// signif(cbind(v, <b - p for each (b, p) column pair>), digits) with R's own fprec() (what
// signif() calls), so the values are identical; dimnames are set by the caller.
// As R's math2 loop for signif(): NA stays NA, other NaN become R_NaN, the rest go to fprec().
static inline double signif1(double x, double digits) {
  if (ISNA(x)) return NA_REAL;
  if (ISNAN(x)) return R_NaN;
  return Rf_fprec(x, digits);
}
// [[Rcpp::export]]
NumericMatrix pack_signif_diff_cpp(NumericMatrix v, IntegerVector b, IntegerVector p, double digits) {
  const int n = v.nrow(), m = v.ncol(), k = b.size();
  if (p.size() != k) stop("pack_signif_diff_cpp: b and p differ in length");
  for (int c = 0; c < k; c++) {
    if (b[c] == NA_INTEGER || p[c] == NA_INTEGER || b[c] < 1 || b[c] > m || p[c] < 1 || p[c] > m) stop("pack_signif_diff_cpp: column out of range");
  }
  NumericMatrix out(n, m + k);
  const bool keep = !std::isfinite(digits);  // Inf: the values as they are, with the diff columns
  for (int j = 0; j < m; j++) for (int i = 0; i < n; i++) out(i, j) = keep ? v(i, j) : signif1(v(i, j), digits);
  for (int c = 0; c < k; c++) {
    for (int i = 0; i < n; i++) {
      const double d = v(i, b[c] - 1) - v(i, p[c] - 1);
      out(i, m + c) = keep ? d : signif1(d, digits);
    }
  }
  return out;
}

// ---- pack_fit() for the compact targets (no family floor, zero snapping, patches or corrections) ----
// The same search as pack_fit() in coefficients.R: row scales, then per coefficient step q the
// job-scaled and plain bases (right singular vectors) at the smallest rank that meets the target.
// Singular vectors come from a one-sided Jacobi SVD and least squares from a QR decomposition, so
// coefficients can differ from the R version's in the last rounding; the result is scored the same way.
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <limits>

namespace packfit {

// For each value of A (n x J, column-major), the largest value of its column with the same seg.
static std::vector<double> seg_max(const std::vector<double>& A, int n, int J, const int* seg) {
  std::unordered_map<int, int> id;
  id.reserve(n * 2 + 1);
  std::vector<int> g(n);
  for (int i = 0; i < n; i++) {
    auto it = id.find(seg[i]);
    if (it == id.end()) { int k = (int)id.size(); id.emplace(seg[i], k); g[i] = k; } else g[i] = it->second;
  }
  const int G = (int)id.size();
  std::vector<double> mx((size_t)G * J, -std::numeric_limits<double>::infinity());
  for (int j = 0; j < J; j++) for (int i = 0; i < n; i++) {
    double v = A[(size_t)j * n + i];
    double& m = mx[(size_t)j * G + g[i]];
    if (v > m) m = v;
  }
  std::vector<double> out((size_t)n * J);
  for (int j = 0; j < J; j++) for (int i = 0; i < n; i++) out[(size_t)j * n + i] = mx[(size_t)j * G + g[i]];
  return out;
}

// Right singular vectors of M (m x J), largest first: one-sided Jacobi (Hestenes). Returns J x k, k = min(m, J).
static std::vector<double> right_sv(std::vector<double> U, int m, int J, int& k) {
  std::vector<double> V((size_t)J * J, 0.0);
  for (int j = 0; j < J; j++) V[(size_t)j * J + j] = 1;
  for (int sweep = 0; sweep < 80; sweep++) {
    bool done = true;
    for (int p = 0; p < J - 1; p++) for (int q = p + 1; q < J; q++) {
      double a = 0, b = 0, c = 0;
      const double* up = &U[(size_t)p * m];
      const double* uq = &U[(size_t)q * m];
      for (int i = 0; i < m; i++) { a += up[i] * up[i]; b += uq[i] * uq[i]; c += up[i] * uq[i]; }
      if (c == 0 || std::fabs(c) <= 1e-15 * std::sqrt(a * b)) continue;
      done = false;
      double zeta = (b - a) / (2 * c);
      double t = (zeta >= 0 ? 1.0 : -1.0) / (std::fabs(zeta) + std::sqrt(1 + zeta * zeta));
      double cs = 1 / std::sqrt(1 + t * t), sn = cs * t;
      for (int i = 0; i < m; i++) {
        double x = U[(size_t)p * m + i], y = U[(size_t)q * m + i];
        U[(size_t)p * m + i] = cs * x - sn * y;
        U[(size_t)q * m + i] = sn * x + cs * y;
      }
      for (int i = 0; i < J; i++) {
        double x = V[(size_t)p * J + i], y = V[(size_t)q * J + i];
        V[(size_t)p * J + i] = cs * x - sn * y;
        V[(size_t)q * J + i] = sn * x + cs * y;
      }
    }
    if (done) break;
  }
  std::vector<double> sv(J);
  for (int j = 0; j < J; j++) { double s = 0; for (int i = 0; i < m; i++) s += U[(size_t)j * m + i] * U[(size_t)j * m + i]; sv[j] = s; }
  std::vector<int> o(J);
  for (int j = 0; j < J; j++) o[j] = j;
  std::stable_sort(o.begin(), o.end(), [&](int x, int y) { return sv[x] > sv[y]; });
  k = std::min(m, J);
  std::vector<double> out((size_t)J * k);
  for (int c = 0; c < k; c++) for (int i = 0; i < J; i++) out[(size_t)c * J + i] = V[(size_t)o[c] * J + i];
  return out;
}

static inline double f32(double x) { return (double)(float)x; }

struct Fit {
  std::vector<double> V, C;  // V: J x r; C: nl x r (integers)
  int r = 0;
  double hits = 0, n = 0, max_rel = 0, q = 0;
  bool ok = false, valid = false;
};

struct Problem {
  int n, J, nl;
  const double* X;
  std::vector<double> tol, s, Dn;      // tol: n x J; s, Dn: live rows
  std::vector<int> live_rows;
  std::vector<char> big, meaningful;   // n x J
  double rel_tol, hit_rate, max_rel;
  std::vector<double> row_weight;      // per live row (1 when not used)

  void score(const std::vector<double>& R, Fit& f) const {
    double hits = 0, mx = 0;
    bool na_hits = false, nan_max = false;
    const size_t N = (size_t)n * J;
    for (size_t i = 0; i < N; i++) {
      double x = X[i], err = std::fabs(R[i] - x), rel = err / std::fabs(x);
      if (!big[i] || err <= tol[i]) rel = 0;
      if (std::isnan(rel)) na_hits = true; else if (rel <= rel_tol) hits++;
      if (meaningful[i]) { if (std::isnan(rel)) nan_max = true; else if (rel > mx) mx = rel; }
    }
    f.hits = na_hits ? NA_REAL : hits;
    f.n = (double)N;
    f.max_rel = nan_max ? R_NaN : mx;
    f.ok = !na_hits && !nan_max && f.hits >= hit_rate * f.n && f.max_rel <= max_rel;
  }
  std::vector<double> decode(const Fit& f) const {
    std::vector<double> R((size_t)n * J, 0.0);
    for (int a = 0; a < nl; a++) {
      const int i = live_rows[a];
      for (int j = 0; j < J; j++) {
        double v = 0;
        for (int c = 0; c < f.r; c++) v += (f.C[(size_t)c * nl + a] * f.q) * f.V[(size_t)c * J + j];
        R[(size_t)j * n + i] = v * s[a];
      }
    }
    return R;
  }
};

// try_fit() of pack_fit(): the smallest rank (<= max_rank) meeting the target with this basis and q.
static Fit try_fit(const Problem& P, bool job_scale, int max_rank, double q) {
  const int J = P.J, nl = P.nl;
  Fit empty;
  empty.q = q;
  empty.valid = true;
  P.score(std::vector<double>((size_t)P.n * J, 0.0), empty);
  if (nl == 0 || empty.ok) { empty.ok = true; return empty; }
  std::vector<double> js(J, 1.0);
  if (job_scale) {
    for (int j = 0; j < J; j++) {
      double m = 0;
      for (int a = 0; a < nl; a++) m = std::max(m, std::fabs(P.Dn[(size_t)j * nl + a]));
      js[j] = (m > 0) ? m : 1.0;
    }
  }
  std::vector<double> M((size_t)nl * J);
  for (int j = 0; j < J; j++) for (int a = 0; a < nl; a++) M[(size_t)j * nl + a] = P.Dn[(size_t)j * nl + a] / js[j] * P.row_weight[a];
  int k = 0;
  std::vector<double> basis = right_sv(M, nl, J, k);
  for (int c = 0; c < k; c++) {
    double cs = 0;
    for (int i = 0; i < J; i++) cs += basis[(size_t)c * J + i];
    double sg = cs > 0 ? 1 : (cs < 0 ? -1 : 1);
    for (int i = 0; i < J; i++) basis[(size_t)c * J + i] *= sg * js[i];
  }
  auto at = [&](int r) {
    Fit f;
    f.r = r; f.q = q; f.valid = true;
    f.V.assign((size_t)J * r, 0.0);
    for (size_t i = 0; i < (size_t)J * r; i++) f.V[i] = f32(basis[i]);
    f.C.assign((size_t)nl * r, 0.0);
    if (job_scale) {
      // Least squares V c = d per live row: QR (modified Gram-Schmidt) of V.
      std::vector<double> Q(f.V), Rm((size_t)r * r, 0.0);
      for (int c = 0; c < r; c++) {
        for (int p = 0; p < c; p++) {
          double d = 0;
          for (int i = 0; i < J; i++) d += Q[(size_t)p * J + i] * Q[(size_t)c * J + i];
          Rm[(size_t)c * r + p] = d;
          for (int i = 0; i < J; i++) Q[(size_t)c * J + i] -= d * Q[(size_t)p * J + i];
        }
        double nn = 0;
        for (int i = 0; i < J; i++) nn += Q[(size_t)c * J + i] * Q[(size_t)c * J + i];
        nn = std::sqrt(nn);
        if (!(nn > 0)) stop("pack_fit_cpp: singular basis");
        Rm[(size_t)c * r + c] = nn;
        for (int i = 0; i < J; i++) Q[(size_t)c * J + i] /= nn;
      }
      std::vector<double> y(r);
      for (int a = 0; a < nl; a++) {
        for (int c = 0; c < r; c++) {
          double d = 0;
          for (int i = 0; i < J; i++) d += Q[(size_t)c * J + i] * P.Dn[(size_t)i * nl + a];
          y[c] = d;
        }
        for (int c = r - 1; c >= 0; c--) {
          double v = y[c];
          for (int p = c + 1; p < r; p++) v -= Rm[(size_t)p * r + c] * y[p];
          y[c] = v / Rm[(size_t)c * r + c];
        }
        for (int c = 0; c < r; c++) f.C[(size_t)c * nl + a] = std::nearbyint(y[c] / q);
      }
    } else {
      for (int a = 0; a < nl; a++) for (int c = 0; c < r; c++) {
        double d = 0;
        for (int i = 0; i < J; i++) d += P.Dn[(size_t)i * nl + a] * f.V[(size_t)c * J + i];
        f.C[(size_t)c * nl + a] = std::nearbyint(d / q);
      }
    }
    P.score(P.decode(f), f);
    return f;
  };
  const int top = std::min(k, max_rank);
  if (top < 1) { Fit f = at(1); f.ok = false; return f; }
  std::vector<int> probes;
  for (int r = 1; r <= 4; r++) probes.push_back(r);
  for (int e = 3; e <= 12; e++) probes.push_back(1 << e);
  for (int e = 1; e <= 11; e++) probes.push_back(3 * (1 << e));
  for (int& r : probes) r = std::min(r, top);
  std::sort(probes.begin(), probes.end());
  probes.erase(std::unique(probes.begin(), probes.end()), probes.end());
  int lo = 0;
  Fit last;
  for (int r : probes) {
    Fit f = at(r);
    if (f.ok) {
      while (r - lo > 1) {
        int mid = (lo + r) / 2;
        Fit g = at(mid);
        if (g.ok) { r = mid; f = g; } else lo = mid;
      }
      return f;
    }
    lo = r;
    last = f;
  }
  return last;
}

}  // namespace packfit

// X: n x J; atol: length 1 or n x J; seg, scale_seg: per row (scale_seg used when by_series).
// [[Rcpp::export]]
List pack_fit_cpp(NumericMatrix X, NumericVector atol, IntegerVector seg, IntegerVector scale_seg, bool by_series,
                  double rel_tol, double hit_rate, double max_rel, double series_floor, double q_scale,
                  double q_coef, bool job_first) {
  using namespace packfit;
  const int n = X.nrow(), J = X.ncol();
  const size_t N = (size_t)n * J;
  Problem P;
  P.n = n; P.J = J; P.X = X.begin();
  P.rel_tol = rel_tol; P.hit_rate = hit_rate; P.max_rel = max_rel;
  const bool atol_mat = atol.size() == (R_xlen_t)N && N > 1;
  double xmax = 0;
  for (size_t i = 0; i < N; i++) xmax = std::max(xmax, std::fabs(X[i]));
  const double noise = 1e-12 * xmax;
  std::vector<double> aX(N);
  for (size_t i = 0; i < N; i++) aX[i] = std::fabs(X[i]);
  std::vector<double> smax = N ? seg_max(aX, n, J, seg.begin()) : std::vector<double>();
  P.big.resize(N); P.meaningful.resize(N); P.tol.resize(N);
  for (size_t i = 0; i < N; i++) {
    const double a0 = atol[atol_mat ? i : 0];
    P.big[i] = aX[i] > noise;
    P.meaningful[i] = (aX[i] > a0 / max_rel) && (aX[i] > 0.01 * smax[i]);
    P.tol[i] = series_floor > 0 ? std::max(a0, series_floor * smax[i]) : a0;
  }
  // Row scales: each row's largest |value|; live rows are those above the noise.
  std::vector<double> scale(n, 0.0);
  for (int i = 0; i < n; i++) for (int j = 0; j < J; j++) scale[i] = std::max(scale[i], aX[(size_t)j * n + i]);
  std::vector<char> live(n);
  for (int i = 0; i < n; i++) live[i] = scale[i] > noise;
  if (by_series && n) scale = seg_max(scale, n, 1, scale_seg.begin());
  LogicalVector live_out(n);
  std::vector<double> e;
  for (int i = 0; i < n; i++) {
    live_out[i] = live[i];
    if (!live[i]) continue;
    P.live_rows.push_back(i);
    double ee = std::nearbyint(std::log2(scale[i]) / q_scale);
    e.push_back(ee);
    P.s.push_back(std::pow(2.0, ee * q_scale));
  }
  const int nl = P.nl = (int)P.live_rows.size();
  P.Dn.resize((size_t)nl * J);
  for (int j = 0; j < J; j++) for (int a = 0; a < nl; a++) P.Dn[(size_t)j * nl + a] = X[(size_t)j * n + P.live_rows[a]] / P.s[a];
  P.row_weight.assign(nl, 1.0);
  if (atol_mat) {
    for (int a = 0; a < nl; a++) {
      double u = 0;
      for (int j = 0; j < J; j++) u = std::max(u, P.tol[(size_t)j * n + P.live_rows[a]]);
      P.row_weight[a] = u > 0 ? std::min(1.0, P.s[a] / (1e3 * u)) : 1.0;
    }
  }
  auto better = [](const Fit& a, const Fit& b) {
    if (!a.valid || (b.ok && !a.ok) || (b.ok == a.ok && b.hits > a.hits)) return b;
    return a;
  };
  Fit f;
  for (int qi = 0; qi <= 3; qi++) {
    const double q = q_coef * std::pow(10.0, -qi);
    if (job_first) {
      Fit j = try_fit(P, true, 3, q);
      if (j.ok) { f = j; break; }
    }
    Fit u = try_fit(P, false, 3, q);
    if (u.ok) { f = u; break; }
    Fit j = try_fit(P, true, std::numeric_limits<int>::max(), q);
    if (!(j.ok && j.r <= 3)) {
      u = try_fit(P, false, std::numeric_limits<int>::max(), q);
      if (u.ok) j = try_fit(P, true, u.r - 1, q);
    }
    Fit pick = j.ok ? j : u;
    f = better(f, pick);
    if (pick.ok) break;
  }
  NumericMatrix V(J, f.r), C(nl, f.r);
  std::copy(f.V.begin(), f.V.end(), V.begin());
  std::copy(f.C.begin(), f.C.end(), C.begin());
  std::vector<double> R = f.r ? P.decode(f) : std::vector<double>(N, 0.0);
  NumericMatrix Rm(n, J);
  std::copy(R.begin(), R.end(), Rm.begin());
  return List::create(_["live"] = live_out, _["e"] = NumericVector(e.begin(), e.end()), _["C"] = C, _["V"] = V,
                      _["rank"] = f.r,
                      _["accuracy"] = NumericVector::create(_["hits"] = f.hits, _["n"] = f.n, _["max_rel"] = f.max_rel),
                      _["q_coef"] = f.q, _["R"] = Rm);
}

// pack_varints(): integers (as doubles) as zigzag LEB128 varints.
// [[Rcpp::export]]
RawVector pack_varints_cpp(NumericVector x) {
  const R_xlen_t n = x.size();
  std::vector<unsigned char> out;
  out.reserve(n * 2);
  for (R_xlen_t i = 0; i < n; i++) {
    const double v = x[i];
    if (std::isnan(v)) stop("pack_varints_cpp: NA");
    unsigned long long u = v >= 0 ? (unsigned long long)(2 * v) : (unsigned long long)(-2 * v - 1);
    while (u >= 128) { out.push_back((unsigned char)(u % 128 + 128)); u /= 128; }
    out.push_back((unsigned char)u);
  }
  RawVector r(out.size());
  std::copy(out.begin(), out.end(), r.begin());
  return r;
}

// pack_diff(): `order`-th differences within each run of equal seg (zeros before each run's start).
// [[Rcpp::export]]
NumericVector pack_diff_cpp(NumericVector x, IntegerVector seg, int order) {
  const R_xlen_t n = x.size();
  NumericVector y = clone(x);
  if (!n) return y;
  if (seg.size() != n) stop("pack_diff_cpp: sizes differ");
  for (int o = 0; o < order; o++) {
    double prev = 0;
    for (R_xlen_t i = 0; i < n; i++) {
      const double cur = y[i];
      const bool first = i == 0 || seg[i] != seg[i - 1];
      y[i] = cur - (first ? 0 : prev);
      prev = cur;
    }
  }
  return y;
}

// pack_encode_table()'s reference search over areas in the same class (identical fitted columns,
// live rows and series): for each area i and component k, the earliest earlier area m of its class
// whose difference costs strictly less than i's own stream (and less than every earlier m).
// own: per area, a list of its differenced components; cls: class per area (0-based, the first
// area of the class); returns per area list(ref (0-based or -1), cost) per component.
// log2(1 + |d|) for the integer-valued differences: small ones from a table of the same values.
static inline double cost1(double d) {
  static std::vector<double> tab = [] {
    std::vector<double> t(65536);
    for (int i = 0; i < 65536; i++) t[i] = std::log2(1 + (double)i);
    return t;
  }();
  const double a = std::fabs(d);
  return (a < 65536 && a == (double)(int)a) ? tab[(int)a] : std::log2(1 + a);
}

// [[Rcpp::export]]
List pack_refs_cpp(List own, IntegerVector cls) {
  const int n = own.size();
  List out(n);
  std::vector<List> o(n);
  for (int i = 0; i < n; i++) o[i] = own[i];
  for (int i = 0; i < n; i++) {
    const int K = o[i].size();
    IntegerVector ref(K, -1);
    NumericVector cost(K);
    for (int k = 0; k < K; k++) {
      NumericVector x = o[i][k];
      long double c0 = 0;
      for (R_xlen_t t = 0; t < x.size(); t++) c0 += cost1(x[t]);
      double best = (double)c0;
      for (int m = 0; m < i; m++) {
        if (cls[m] != cls[i] || k >= o[m].size()) continue;
        NumericVector y = o[m][k];
        if (y.size() != x.size()) continue;
        long double c = 0;
        for (R_xlen_t t = 0; t < x.size(); t++) c += cost1(x[t] - y[t]);
        if ((double)c < best) { best = (double)c; ref[k] = m; }
      }
      cost[k] = best;
    }
    out[i] = List::create(_["ref"] = ref, _["cost"] = cost);
  }
  return out;
}

// ---- Display fixes: which values would show different text on the website than the CSVs' did ----
// The website formats numbers with d3-format "f" (Number.prototype.toFixed: the double's exact
// value rounded to f decimals, ties to the larger) after the CSV parse (Number(): the correctly
// rounded double of the CSV's %.6g text). These reproduce both exactly: a fast path, and the
// double's exact decimal expansion (printf) where it is within 1e-6 of a rounding tie.
namespace dispfix {

// toFixed(y, f) as the integer of its digits (y >= 0, f <= 3).
static double fixed_n(double y, int f, bool *near = nullptr) {
  static const double p10[] = {1, 10, 100, 1000};
  const double z = y * p10[f], fl = std::floor(z), fr = z - fl;
  if (std::fabs(fr - 0.5) > 1e-6) return fl + (fr > 0.5 ? 1 : 0);
  if (near) *near = true;
  char buf[512];
  snprintf(buf, sizeof buf, "%.*f", f + 120, y);
  const char *s = buf;
  long long n = 0;
  for (; *s && *s != '.'; s++) n = n * 10 + (*s - '0');
  if (*s == '.') s++;
  for (int k = 0; k < f; k++, s++) n = n * 10 + (*s - '0');
  return (double)n + (*s >= '5' ? 1 : 0);
}

// abbreviateHero(x) (tcp-tool src/config/formats.js) as a number: equal keys, equal text. x >= 0.
static double hero_key(double x, bool *near = nullptr) {
  if (!(x > 0)) return 0;
  if (near) {
    static const double thr[] = {1000, 0.9995e6, 0.9995e9, 1e4, 1e5, 1e7};
    for (double t : thr) if (std::fabs(x - t) <= 1e-9 * t) *near = true;
  }
  if (x < 1000) { const double n = fixed_n(x, 0, near); return n == 0 ? 0 : 1e12 + n; }
  if (x >= 0.9995e9) return 7e12 + fixed_n(x / 1e9, 2, near);
  if (x >= 0.9995e6) {
    const double v = x / 1e6;
    return std::fabs(v) >= 10 ? 6e12 + fixed_n(v, 1, near) : 5e12 + fixed_n(v, 2, near);
  }
  const double v = x / 1e3;
  if (std::fabs(v) >= 100) return 4e12 + fixed_n(v, 0, near);
  if (std::fabs(v) >= 10) return 3e12 + fixed_n(v, 1, near);
  return 2e12 + fixed_n(v, 2, near);
}

// The double the website parsed from the CSV's text of r (r: within an ulp of it, as R's signif()).
static double csv_double(double r) {
  if (!std::isfinite(r)) return r;
  char buf[64];
  snprintf(buf, sizeof buf, "%.6g", r);
  return std::strtod(buf, nullptr);
}

static inline double pos(double x) { return x > 0 ? x : 0; }  // Math.max(0, +x || 0)

}  // namespace dispfix

// Counts (deaths avoided, life-years gained): decoded (dm, df) and CSV (rm, rf) values, rows x jobs;
// shown: rows the website displays. The website shows males, females and their sum with
// abbreviateHero(). Returns the values to fix as (job, column 0 = males / 1 = females, row),
// 0-based: those whose text differs, and both of a row whose sum's text still differs.
// [[Rcpp::export]]
IntegerMatrix pack_fix_counts_cpp(NumericMatrix dm, NumericMatrix df, NumericMatrix rm, NumericMatrix rf, LogicalVector shown) {
  using namespace dispfix;
  const int n = dm.nrow(), J = dm.ncol();
  std::vector<int> out;
  for (int j = 0; j < J; j++) {
    for (int i = 0; i < n; i++) {
      if (!shown[i]) continue;
      const double m = pos(dm(i, j)), f = pos(df(i, j));
      double M = pos(rm(i, j)), F = pos(rf(i, j));
      bool nm = false, nf = false, ns = false;
      double kM = hero_key(M, &nm), kF = hero_key(F, &nf);
      if (nm) { M = pos(csv_double(rm(i, j))); kM = hero_key(M); }
      if (nf) { F = pos(csv_double(rf(i, j))); kF = hero_key(F); }
      // A decoded value within 1e-6 of a rounding tie is fixed whatever its text here: the reader's
      // value can differ in the last bits (e.g. the US summed over the states in another order).
      bool dm_near = false, df_near = false, ds_near = false;
      bool fm = hero_key(m, &dm_near) != kM || dm_near, ff = hero_key(f, &df_near) != kF || df_near;
      double kS = hero_key(M + F, &ns);
      if (ns) { M = pos(csv_double(rm(i, j))); F = pos(csv_double(rf(i, j))); kS = hero_key(M + F); }
      if (hero_key((fm ? M : m) + (ff ? F : f), &ds_near) != kS || (ds_near && !(fm && ff))) fm = ff = true;
      if (fm) { out.push_back(j); out.push_back(0); out.push_back(i); }
      if (ff) { out.push_back(j); out.push_back(1); out.push_back(i); }
    }
  }
  IntegerMatrix res(out.size() / 3, 3);
  for (size_t k = 0; k < out.size() / 3; k++) for (int c = 0; c < 3; c++) res(k, c) = out[3 * k + c];
  return res;
}

// One prevalence column (shown as format(".{f}f")(v * 100): f = 1 prevalence, 2 reduction):
// decoded d and CSV r values, rows x jobs. Returns the (job, row) whose text differs, 0-based.
// [[Rcpp::export]]
IntegerMatrix pack_fix_percent_cpp(NumericMatrix d, NumericMatrix r, LogicalVector shown, int f) {
  using namespace dispfix;
  const int n = d.nrow(), J = d.ncol();
  std::vector<int> out;
  for (int j = 0; j < J; j++) {
    for (int i = 0; i < n; i++) {
      if (!shown[i]) continue;
      bool near = false;
      double kr = fixed_n(pos(r(i, j)) * 100, f, &near);
      if (near) kr = fixed_n(pos(csv_double(r(i, j))) * 100, f);
      bool dnear = false;  // near a tie: fixed (see pack_fix_counts_cpp())
      if (fixed_n(pos(d(i, j)) * 100, f, &dnear) != kr || dnear) { out.push_back(j); out.push_back(i); }
    }
  }
  IntegerMatrix res(out.size() / 2, 2);
  for (size_t k = 0; k < out.size() / 2; k++) { res(k, 0) = out[2 * k]; res(k, 1) = out[2 * k + 1]; }
  return res;
}

// For tests: the keys above (kind 0 = abbreviateHero, 1 = percent .1f, 2 = percent .2f).
// [[Rcpp::export]]
NumericVector pack_display_key_cpp(NumericVector x, int kind) {
  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); i++) {
    const double v = dispfix::pos(x[i]);
    out[i] = kind == 0 ? dispfix::hero_key(v) : dispfix::fixed_n(v * 100, kind);
  }
  return out;
}
