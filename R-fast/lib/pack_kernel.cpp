// Compiled helpers for lib/coefficients.R (loaded by pack_load_kernel(); every function has an R
// fallback there). Each returns exactly what its R counterpart computes: same IEEE operations,
// R's recycling (index i % length) and, for sums of doubles, R's long double accumulation.
#ifdef __clang__
#pragma clang fp contract(off)
#endif
#include <Rcpp.h>
#include <cmath>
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
  for (int j = 0; j < m; j++) for (int i = 0; i < n; i++) out(i, j) = signif1(v(i, j), digits);
  for (int c = 0; c < k; c++) {
    for (int i = 0; i < n; i++) out(i, m + c) = signif1(v(i, b[c] - 1) - v(i, p[c] - 1), digits);
  }
  return out;
}
