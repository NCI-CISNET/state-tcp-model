// Compiled kernels for cohort_prevs() and the SAD sum in mort_outcomes() (tcp_fast.R):
// cohort_kernel() for full runs, tcp_kernel() for the TCP tool outputs.
// Each value is computed with the same IEEE double operations, in the same order, as the R
// expressions in R/02_model_functions.R, so results are bit-identical. Fused multiply-add must stay disabled for that to hold (load_kernel() also
// compiles with -ffp-contract=off), and the per-cohort former-smoker sum uses long double like
// R's rowSums().
//
// Former smokers are held one cohort at a time in an age x years-since-quit buffer (years since
// quit fastest, 32 KB, stays in L1 cache), and sY / dY arrive with years since quit as their
// first dimension, so the inner loops read contiguous memory.
#ifdef __clang__
#pragma clang fp contract(off)
#endif
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace Rcpp;

// ip, cp: initiation / cessation probabilities, age x cohort (100 x nc)
// sNS, sCS: 1 - death probability for never / current smokers, age x cohort
// sYt: 1 - death probability for former smokers, years since quit x age x cohort (40 x 100 x nc)
// popdist, dCS: age x calendar year (100 x nc); dYt: years since quit x age x calendar year
// [[Rcpp::export]]
List cohort_kernel(NumericMatrix ip, NumericMatrix cp, NumericMatrix sNS, NumericMatrix sCS,
                   NumericVector sYt, NumericVector births, NumericMatrix popdist,
                   NumericMatrix dCS, NumericVector dYt, bool keep_fs) {
  const int na = 100, nc = ip.ncol(), nj = 40;
  const R_xlen_t plane = (R_xlen_t)na * nc;
  NumericMatrix pop(na, nc), NSprev(na, nc), CSprev(na, nc), SAD(na, nc);
  NumericVector FSprev(keep_fs ? plane * nj : 0);
  std::vector<double> F((size_t)na * nj);
  double NS[100], CS[100];

  // SAD cells before any cohort's birth (calendar year t < age r): prevalence is 0.
  for (int t = 0; t < nc; t++) for (int r = t + 1; r < na; r++) {
    const R_xlen_t ap = (R_xlen_t)t * na + r;
    const double pd = popdist[ap];
    const double *dy = &dYt[ap * nj];
    double sad = pd * (0.0 * dCS[ap]);
    for (int j = 0; j < nj; j++) sad = sad + pd * 0.0 * dy[j];
    SAD[ap] = sad;
  }

  for (int b = 0; b < nc; b++) {
    const R_xlen_t c0 = (R_xlen_t)b * na;
    std::fill(F.begin(), F.end(), 0.0);
    NS[0] = births[b]; CS[0] = 0.0;
    for (int i = 1; i < na; i++) {
      const R_xlen_t k1 = c0 + i - 1;
      const double ns = NS[i - 1], cs = CS[i - 1], p_i = ip[k1], p_c = cp[k1];
      NS[i] = ns * (1 - p_i) * sNS[k1];
      CS[i] = ns * p_i * sNS[k1] + cs * (1 - p_c) * sCS[k1];
      double *f = &F[(size_t)i * nj];
      const double *f1 = &F[(size_t)(i - 1) * nj];
      const double *sy = &sYt[k1 * nj];
      f[0] = cs * (p_c) * sCS[k1];
      for (int j = 1; j < nj - 1; j++) f[j] = f1[j - 1] * sy[j - 1];
      f[nj - 1] = f1[nj - 2] * sy[nj - 2] + f1[nj - 1] * sy[nj - 1];
    }
    for (int r = 0; r < na; r++) {
      const R_xlen_t k = c0 + r;
      const double *f = &F[(size_t)r * nj];
      long double fs_sum = 0.0;
      for (int j = 0; j < nj; j++) fs_sum += f[j];
      const double p = NS[r] + CS[r] + (double)fs_sum;
      pop[k] = p;
      NSprev[k] = NS[r] / p;
      CSprev[k] = CS[r] / p;
      if (keep_fs) for (int j = 0; j < nj; j++) FSprev[k + j * plane] = f[j] / p;
      // SAD in age x calendar-year layout: this cell is calendar year t = b + r.
      const int t = b + r;
      if (t < nc) {
        const R_xlen_t ap = (R_xlen_t)t * na + r;
        const double pd = popdist[ap];
        const double *dy = &dYt[ap * nj];
        double sad = pd * (CSprev[k] * dCS[ap]);
        for (int j = 0; j < nj; j++) sad = sad + pd * (f[j] / p) * dy[j];
        SAD[ap] = sad;
      }
    }
  }
  if (keep_fs) FSprev.attr("dim") = IntegerVector::create(na, nc, nj);

  return List::create(_["NSprev"] = NSprev, _["CSprev"] = CSprev, _["pop"] = pop,
                      _["FSprev"] = keep_fs ? (SEXP)FSprev : R_NilValue, _["SAD"] = SAD);
}

// The cohort model and SAD sum for the TCP tool outputs (runstates(full = FALSE) and
// tcp_tables_scenario()): the same arithmetic as cohort_kernel(), giving population and smokers in
// the age x calendar-year layout assemble_prevs() builds (100 x nc + 100, zero outside the
// cohorts' cells; smokers are (CS / pop) * pop, as CSprevAP * popAP), SAD (100 x nc) and
// mort_outcomes(full = FALSE).
//
// iAC, cAC: the state's initiation / cessation probabilities, age x cohort. effI, effC: the policy
// effects, age x calendar year (100 x nc + 100), or NULL for none; each probability is
// iAC * effI at its cell, as runstates() computes it in R. LE: never-smoker life expectancy for YLL.
// base: NULL to run every cohort from birth, returning also the compartments at every age (NS, CS
// age x cohort; F years since quit x age x cohort). Or the list returned by such a run without
// effects (the no-policy baseline): every calendar year before the first one in which an effect
// differs from 1 then has exactly the baseline's inputs, so its compartments and outputs are the
// baseline's, and they are copied rather than recomputed.
// keep: NULL, or the cells tcp_tables() reads (see tcp_kernel_keep() in tcp_fast.R); then only
// those values are returned, as tcp_extract() takes them from the full objects.

namespace {

// Work buffers reused across calls when only the kept values are returned.
std::vector<double> buf_pop, buf_smk, buf_sad, buf_yll;

struct Inputs {
  int nc;
  const double *iAC, *cAC, *eI, *eC, *sNS, *sCS, *sYt, *births, *popdist, *dCS, *dYt;
  const double *bPop, *bSmk, *bSAD, *bNS, *bCS, *bF;  // baseline, or null
};

// Fills popAP, smkAP (100 x nc + 100) and SAD (100 x nc); NSo, CSo, Fo (if not null) get the
// compartments at every age.
void run_tcp(const Inputs &in, double *popAP, double *smkAP, double *SAD, double *NSo, double *CSo, double *Fo) {
  const int na = 100, nc = in.nc, nj = 40, ny = nc + na, B = 8;
  const bool has_eff = in.eI != nullptr, has_base = in.bPop != nullptr;
  const double *iAC = in.iAC, *cAC = in.cAC, *eI = in.eI, *eC = in.eC, *sNS = in.sNS, *sCS = in.sCS,
               *sYt = in.sYt, *popdist = in.popdist, *dCS = in.dCS, *dYt = in.dYt;
  const size_t nap = (size_t)na * ny, nsad = (size_t)na * nc;

  // First calendar year (column) in which an effect differs from 1; ny if none.
  int t0 = 0;
  if (has_base) {
    t0 = ny;
    if (has_eff) {
      for (int t = 0; t < ny && t0 == ny; t++) {
        for (int r = 0; r < na; r++) {
          const R_xlen_t e = (R_xlen_t)t * na + r;
          if (eI[e] != 1.0 || eC[e] != 1.0) { t0 = t; break; }
        }
      }
    }
    // Start from the baseline's outputs; the cells from t0 on are overwritten below.
    std::copy(in.bPop, in.bPop + nap, popAP);
    std::copy(in.bSmk, in.bSmk + nap, smkAP);
    std::copy(in.bSAD, in.bSAD + nsad, SAD);
  } else {
    std::fill(popAP, popAP + nap, 0.0);
    std::fill(smkAP, smkAP + nap, 0.0);
    // SAD cells before any cohort's birth (calendar year t < age r): prevalence is 0.
    for (int t = 0; t < nc; t++) for (int r = t + 1; r < na; r++) {
      const R_xlen_t ap = (R_xlen_t)t * na + r;
      const double pd = popdist[ap];
      const double *dy = &dYt[ap * nj];
      double sad = pd * (0.0 * dCS[ap]);
      for (int j = 0; j < nj; j++) sad = sad + pd * 0.0 * dy[j];
      SAD[ap] = sad;
    }
  }

  std::vector<double> F((size_t)na * nj);
  double NS[100], CS[100];
  for (int b = 0; b < nc; b++) {
    const R_xlen_t c0 = (R_xlen_t)b * na;
    // rc: first age whose compartments can differ from the baseline's. The compartments at age r
    // depend on the inputs at ages below r, calendar years b .. b + r - 1.
    int rc = 1;
    if (has_base) {
      rc = t0 - b + 1;
      if (rc < 1) rc = 1;
      if (rc >= na) continue;
      NS[rc - 1] = in.bNS[c0 + rc - 1]; CS[rc - 1] = in.bCS[c0 + rc - 1];
      std::copy(in.bF + (c0 + rc - 1) * nj, in.bF + (c0 + rc) * nj, F.begin() + (size_t)(rc - 1) * nj);
    } else {
      std::fill(F.begin(), F.end(), 0.0);
      NS[0] = in.births[b]; CS[0] = 0.0;
    }
    for (int i = rc; i < na; i++) {
      const R_xlen_t k1 = c0 + i - 1;
      const R_xlen_t e1 = (R_xlen_t)(b + i - 1) * na + i - 1;
      const double ns = NS[i - 1], cs = CS[i - 1];
      const double p_i = has_eff ? iAC[k1] * eI[e1] : iAC[k1];
      const double p_c = has_eff ? cAC[k1] * eC[e1] : cAC[k1];
      NS[i] = ns * (1 - p_i) * sNS[k1];
      CS[i] = ns * p_i * sNS[k1] + cs * (1 - p_c) * sCS[k1];
      double *f = &F[(size_t)i * nj];
      const double *f1 = &F[(size_t)(i - 1) * nj];
      const double *sy = &sYt[k1 * nj];
      f[0] = cs * (p_c) * sCS[k1];
      for (int j = 1; j < nj - 1; j++) f[j] = f1[j - 1] * sy[j - 1];
      f[nj - 1] = f1[nj - 2] * sy[nj - 2] + f1[nj - 1] * sy[nj - 1];
    }
    int r = has_base ? rc : 0;
    // Blocks of B ages whose cells all have a SAD (calendar year < nc): each age's sums keep their
    // own order, but the B independent sums are interleaved, so they run in parallel.
    for (; r + B <= na && b + r + B - 1 < nc; r += B) {
      long double fs[B];
      double p[B], csp[B], pd[B], sad[B];
      const double *dy[B];
      const double *f = &F[(size_t)r * nj];
      for (int q = 0; q < B; q++) fs[q] = 0.0;
      for (int j = 0; j < nj; j++) for (int q = 0; q < B; q++) fs[q] += f[q * nj + j];
      for (int q = 0; q < B; q++) {
        const R_xlen_t apy = (R_xlen_t)(b + r + q) * na + r + q;
        p[q] = NS[r + q] + CS[r + q] + (double)fs[q];
        csp[q] = CS[r + q] / p[q];
        popAP[apy] = p[q];
        smkAP[apy] = csp[q] * p[q];
        pd[q] = popdist[apy];
        dy[q] = &dYt[apy * nj];
        sad[q] = pd[q] * (csp[q] * dCS[apy]);
      }
      for (int j = 0; j < nj; j++) for (int q = 0; q < B; q++) sad[q] = sad[q] + pd[q] * (f[q * nj + j] / p[q]) * dy[q][j];
      for (int q = 0; q < B; q++) SAD[(R_xlen_t)(b + r + q) * na + r + q] = sad[q];
      if (Fo) {
        for (int q = 0; q < B; q++) {
          const R_xlen_t k = c0 + r + q;
          NSo[k] = NS[r + q]; CSo[k] = CS[r + q];
          std::copy(f + q * nj, f + (q + 1) * nj, &Fo[k * nj]);
        }
      }
    }
    for (; r < na; r++) {
      const R_xlen_t k = c0 + r;
      const double *f = &F[(size_t)r * nj];
      long double fs_sum = 0.0;
      for (int j = 0; j < nj; j++) fs_sum += f[j];
      const double p = NS[r] + CS[r] + (double)fs_sum;
      const double csp = CS[r] / p;
      const int t = b + r;
      const R_xlen_t apy = (R_xlen_t)t * na + r;
      popAP[apy] = p;
      smkAP[apy] = csp * p;
      if (Fo) {
        NSo[k] = NS[r]; CSo[k] = CS[r];
        std::copy(f, f + nj, &Fo[k * nj]);
      }
      if (t < nc) {
        const double pd = popdist[apy];
        const double *dy = &dYt[apy * nj];
        double sad = pd * (csp * dCS[apy]);
        for (int j = 0; j < nj; j++) sad = sad + pd * (f[j] / p) * dy[j];
        SAD[apy] = sad;
      }
    }
  }
}

// mort_outcomes(full = FALSE) arithmetic: YLL = SAD * LE, and the yearly sums of both, as colSums()
// computes them.
void year_sums(const double *SAD, const double *LE, int nc, double *YLL, double *vSAD, double *vYLL) {
  const int na = 100;
  for (int t = 0; t < nc; t++) {
    long double s1 = 0.0, s2 = 0.0;
    for (int r = 0; r < na; r++) {
      const R_xlen_t ap = (R_xlen_t)t * na + r;
      const double y = SAD[ap] * LE[ap];
      YLL[ap] = y;
      s1 += SAD[ap];
      s2 += y;
    }
    vSAD[t] = (double)s1;
    vYLL[t] = (double)s2;
  }
}

// ap_to_ac() for cohort column c (0-based): row r is calendar year c + r, or past the last year,
// year r - 2, or NA.
void ap_to_ac_col(const double *AP, int nc, int c, double *out) {
  for (int r = 0; r < 100; r++) {
    if (c + r < nc) out[r] = AP[(R_xlen_t)(c + r) * 100 + r];
    else if (r >= 2) out[r] = AP[(R_xlen_t)(r - 2) * 100 + r];
    else out[r] = NA_REAL;
  }
}

}  // namespace

// [[Rcpp::export]]
List tcp_kernel(NumericMatrix iAC, NumericMatrix cAC, SEXP effI, SEXP effC,
                NumericMatrix sNS, NumericMatrix sCS, NumericVector sYt, NumericVector births,
                NumericMatrix popdist, NumericMatrix dCS, NumericVector dYt, NumericMatrix LE,
                SEXP base, SEXP keep) {
  const int na = 100, nc = iAC.ncol(), nj = 40, ny = nc + na;
  if (iAC.nrow() != na || cAC.nrow() != na || cAC.ncol() != nc || LE.nrow() != na || LE.ncol() < nc)
    stop("unexpected input dimensions");
  Inputs in = {nc, REAL(iAC), REAL(cAC), nullptr, nullptr, REAL(sNS), REAL(sCS), REAL(sYt), REAL(births),
               REAL(popdist), REAL(dCS), REAL(dYt), nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
  if (!Rf_isNull(effI)) {
    if (TYPEOF(effI) != REALSXP || TYPEOF(effC) != REALSXP ||
        Rf_xlength(effI) < (R_xlen_t)na * ny || Rf_xlength(effC) < (R_xlen_t)na * ny)
      stop("effect matrices must be double, 100 x (cohorts + 100)");
    in.eI = REAL(effI); in.eC = REAL(effC);
  }
  const bool has_base = !Rf_isNull(base);
  if (has_base) {
    List bl(base);
    in.bPop = REAL(bl["popAP"]); in.bSmk = REAL(bl["smkAP"]); in.bSAD = REAL(bl["SAD"]);
    in.bNS = REAL(bl["NS"]); in.bCS = REAL(bl["CS"]); in.bF = REAL(bl["F"]);
  }

  if (Rf_isNull(keep)) {
    NumericMatrix popAP(na, ny), smkAP(na, ny), SAD(na, nc), SAD_AC(na, nc), YLL_AC(na, nc);
    NumericVector vSAD(nc), vYLL(nc);
    NumericMatrix NSo(has_base ? 0 : na, has_base ? 0 : nc), CSo(has_base ? 0 : na, has_base ? 0 : nc);
    NumericVector Fo(has_base ? 0 : (R_xlen_t)nj * na * nc);
    run_tcp(in, REAL(popAP), REAL(smkAP), REAL(SAD), has_base ? nullptr : REAL(NSo),
            has_base ? nullptr : REAL(CSo), has_base ? nullptr : REAL(Fo));
    std::vector<double> YLL((size_t)na * nc);
    year_sums(REAL(SAD), REAL(LE), nc, YLL.data(), REAL(vSAD), REAL(vYLL));
    for (int c = 0; c < nc; c++) {
      ap_to_ac_col(REAL(SAD), nc, c, &SAD_AC[(R_xlen_t)c * na]);
      ap_to_ac_col(YLL.data(), nc, c, &YLL_AC[(R_xlen_t)c * na]);
    }
    List out = List::create(_["popAP"] = popAP, _["smkAP"] = smkAP, _["vSAD"] = vSAD, _["vYLL"] = vYLL,
                            _["SAD_AC"] = SAD_AC, _["YLL_AC"] = YLL_AC, _["SAD"] = SAD);
    if (!has_base) {
      out["NS"] = NSo; out["CS"] = CSo; out["F"] = Fo;
    }
    return out;
  }

  // Only the values tcp_tables() reads. keep: cell (1-based cells of the AP matrices), col
  // (1-based calendar-year columns), grp_lo, grp_hi (1-based first and last row of each age group),
  // coh (1-based cohort columns).
  if (!has_base) stop("keep needs the baseline");
  List kl(keep);
  IntegerVector cell = kl["cell"], col = kl["col"], lo = kl["grp_lo"], hi = kl["grp_hi"], coh = kl["coh"];
  buf_pop.resize((size_t)na * ny); buf_smk.resize((size_t)na * ny);
  buf_sad.resize((size_t)na * nc); buf_yll.resize((size_t)na * nc);
  run_tcp(in, buf_pop.data(), buf_smk.data(), buf_sad.data(), nullptr, nullptr, nullptr);
  NumericVector vSAD(nc), vYLL(nc), smk(cell.size()), pop(cell.size());
  year_sums(buf_sad.data(), REAL(LE), nc, buf_yll.data(), REAL(vSAD), REAL(vYLL));
  NumericMatrix SAD_AC(na, coh.size()), YLL_AC(na, coh.size());
  for (int i = 0; i < coh.size(); i++) {
    if (coh[i] < 1 || coh[i] > nc) stop("cohort column out of range");
    ap_to_ac_col(buf_sad.data(), nc, coh[i] - 1, &SAD_AC[(R_xlen_t)i * na]);
    ap_to_ac_col(buf_yll.data(), nc, coh[i] - 1, &YLL_AC[(R_xlen_t)i * na]);
  }
  for (int i = 0; i < cell.size(); i++) {
    if (cell[i] < 1 || cell[i] > na * ny) stop("cell out of range");
    smk[i] = buf_smk[cell[i] - 1]; pop[i] = buf_pop[cell[i] - 1];
  }
  // colSums(x[lo:hi, col]) for each age group: one column per group.
  NumericMatrix smk_grp(col.size(), lo.size()), pop_grp(col.size(), lo.size());
  for (int g = 0; g < lo.size(); g++) {
    if (lo[g] < 1 || hi[g] > na || lo[g] > hi[g]) stop("age group rows out of range");
    for (int i = 0; i < col.size(); i++) {
      if (col[i] < 1 || col[i] > ny) stop("year column out of range");
      const size_t c0 = (size_t)(col[i] - 1) * na;
      long double s1 = 0.0, s2 = 0.0;
      for (int r = lo[g] - 1; r < hi[g]; r++) { s1 += buf_smk[c0 + r]; s2 += buf_pop[c0 + r]; }
      smk_grp(i, g) = (double)s1; pop_grp(i, g) = (double)s2;
    }
  }
  // Smoking-attributable deaths and years of life lost by age group (age at death), every calendar
  // year: colSums(SAD[lo:hi, ]) and colSums(YLL[lo:hi, ]), one column per group.
  NumericMatrix sad_grp(nc, lo.size()), yll_grp(nc, lo.size());
  for (int g = 0; g < lo.size(); g++) {
    for (int t = 0; t < nc; t++) {
      const size_t c0 = (size_t)t * na;
      long double s1 = 0.0, s2 = 0.0;
      for (int r = lo[g] - 1; r < hi[g]; r++) { s1 += buf_sad[c0 + r]; s2 += buf_yll[c0 + r]; }
      sad_grp(t, g) = (double)s1; yll_grp(t, g) = (double)s2;
    }
  }
  return List::create(_["smk"] = smk, _["pop"] = pop, _["smk_grp"] = smk_grp, _["pop_grp"] = pop_grp,
                      _["vSAD"] = vSAD, _["vYLL"] = vYLL, _["SAD_AC"] = SAD_AC, _["YLL_AC"] = YLL_AC,
                      _["sad_grp"] = sad_grp, _["yll_grp"] = yll_grp);
}

// mi_decode() of one state (lib/model_inputs.R), with the same double operations: the payload's
// integers (both sexes, arrays in mi_parts order: NS, CS (age x all cohorts), init, cess, LE,
// census (age x cohorts from 1908)), delta-coded along cohort then age; undone with exact integer
// sums, then exp(q * step) (q == zero: 0). NS and CS are NA outside `defined`. YSQ = NS + sh *
// (CS - NS) per years since quit, sh the share integers (undelta-ed down each age column unless
// ysq_raw) times step.
static NumericVector undelta(const int *v, int na, int ncol, bool cohort) {
  NumericVector d(na * ncol);
  for (int k = 0; k < na * ncol; k++) d[k] = v[k];
  if (cohort) for (int a = 0; a < na; a++) for (int c = 1; c < ncol; c++) d[a + c * na] += d[a + (c - 1) * na];
  for (int c = 0; c < ncol; c++) for (int a = 1; a < na; a++) d[a + c * na] += d[a - 1 + c * na];
  return d;
}
static NumericMatrix dlog(const NumericVector &q, int na, int ncol, double step, double zero) {
  NumericMatrix x(na, ncol);
  for (R_xlen_t k = 0; k < q.size(); k++) x[k] = q[k] == zero ? 0.0 : std::exp(q[k] * step);
  return x;
}
// [[Rcpp::export]]
List mi_decode_cpp(IntegerVector ints, List ysq, double step, bool ysq_raw, LogicalVector defined,
                   int na, int ng, int nc, int nysq, double zero) {
  const R_xlen_t plane = (R_xlen_t)na * ng, part = (R_xlen_t)na * nc;
  if (ints.size() != 2 * (2 * plane + 4 * part) || defined.size() != plane) stop("mi_decode_cpp: unexpected sizes");
  List out(2);
  const char *sexes[2] = {"M", "F"};
  const int *p = INTEGER(ints);
  for (int g = 0; g < 2; g++) {
    NumericMatrix NS = dlog(undelta(p, na, ng, true), na, ng, step, zero); p += plane;
    NumericMatrix CS = dlog(undelta(p, na, ng, true), na, ng, step, zero); p += plane;
    for (R_xlen_t k = 0; k < plane; k++) if (!defined[k]) { NS[k] = NA_REAL; CS[k] = NA_REAL; }
    NumericMatrix m[4];
    for (int i = 0; i < 4; i++) { m[i] = dlog(undelta(p, na, nc, true), na, nc, step, zero); p += part; }
    IntegerVector y = ysq[sexes[g]];
    if (y.size() != plane * nysq) stop("mi_decode_cpp: YSQ has the wrong length");
    NumericVector sh = ysq_raw ? NumericVector(y.begin(), y.end()) : undelta(INTEGER(y), na, ng * nysq, false);
    NumericVector Y(plane * nysq);
    std::vector<double> diff(plane);
    for (R_xlen_t c = 0; c < plane; c++) diff[c] = CS[c] - NS[c];
    for (R_xlen_t j = 0, k = 0; j < nysq; j++) {
      for (R_xlen_t c = 0; c < plane; c++, k++) {
        double s = sh[k] * step;
        Y[k] = NS[c] + s * diff[c];
      }
    }
    Y.attr("dim") = IntegerVector::create(na, ng, nysq);
    out[g] = List::create(_["NS"] = NS, _["CS"] = CS, _["YSQ"] = Y, _["init"] = m[0], _["cess"] = m[1],
                          _["LE"] = m[2], _["census"] = m[3]);
  }
  out.names() = CharacterVector::create("M", "F");
  return out;
}

// Little-endian int16 bytes -> integers (readBin(size = 2) is ~10x slower), split into the n
// first and the rest.
// [[Rcpp::export]]
List mi_int16_cpp(RawVector r, int n) {
  R_xlen_t m = r.size() / 2;
  if (m < n) stop("mi_int16_cpp: too few bytes");
  IntegerVector a(n), b(m - n);
  for (R_xlen_t i = 0; i < m; i++) {
    int v = (int16_t)((uint16_t)r[2 * i] | ((uint16_t)r[2 * i + 1] << 8));
    if (i < n) a[i] = v; else b[i - n] = v;
  }
  return List::create(_["M"] = a, _["F"] = b);
}

// The former-smoker arrays get_state() builds from a decoded grid YSQ (age x all cohorts x years
// since quit) and NS (age x all cohorts), as state_from_packed() and prepare_mort_ap() compute
// them in R: survYSQ_jt[j, a, c] = 1 - YSQ[a, ac_cols[c], j] and dYSQ_jt[j, a, y] =
// YSQ[ap_lin[a, y], j] - NS[ap_lin[a, y]] (ac_cols, ap_lin 1-based, as in model_inputs.R).
// [[Rcpp::export]]
List mi_ysq_shapes_cpp(NumericVector YSQ, NumericVector NS, IntegerVector ac_cols, IntegerVector ap_lin,
                       int na, int ng, int nysq) {
  const R_xlen_t plane = (R_xlen_t)na * ng;
  const int nc = ac_cols.size();
  if (YSQ.size() != plane * nysq || NS.size() != plane || ap_lin.size() != (R_xlen_t)na * nc) stop("mi_ysq_shapes_cpp: unexpected sizes");
  NumericVector surv((R_xlen_t)nysq * na * nc), dY((R_xlen_t)nysq * na * nc);
  for (int c = 0; c < nc; c++) {
    for (int a = 0; a < na; a++) {
      R_xlen_t src_ac = a + (R_xlen_t)(ac_cols[c] - 1) * na;
      R_xlen_t src_ap = ap_lin[a + (R_xlen_t)c * na] - 1;
      R_xlen_t dst = (R_xlen_t)nysq * (a + (R_xlen_t)na * c);
      double ns = NS[src_ap];
      for (int j = 0; j < nysq; j++) {
        surv[dst + j] = 1 - YSQ[src_ac + plane * j];
        dY[dst + j] = YSQ[src_ap + plane * j] - ns;
      }
    }
  }
  IntegerVector dim = IntegerVector::create(nysq, na, nc);
  surv.attr("dim") = dim;
  dY.attr("dim") = clone(dim);
  return List::create(_["survYSQ_jt"] = surv, _["dYSQ_jt"] = dY);
}
