// SizeBART_core.h -- collapsed birth--death backfitting sampler for SizeBART.
//
// Implements Algorithm 1 and Appendix C of Bhandari, Chiu & Ji (2026),
// "SizeBART for adaptive ensemble size in Bayesian additive regression trees": the range-based tree prior
// truncated to A_X (Eqs. TreePriorR, TreePrior) with the auxiliary counts G_m
// of Eq. ExtendedTarget, backfitting (i) with H_T grow / prune / change /
// cut-point-redraw steps per visit (Lemma TreeKernel, Eq. CutGibbs) and the
// fused leaf-sum and structure pass of App. C, in-scan
// partner-stump moves (i'), birth--death (ii) with bound-first single-split
// deaths (App. C), plain and graft--ungraft partner steps (ii'),
// absorb--extract moves (ii''), sigma^2 (iii), bin classes (Lemma BinClass)
// and the per-batch Rao--Blackwell accumulators of App. C (the estimate,
// its truncation and its batch-jackknife errors are formed in R).
// Every random draw uses R's RNG (unif_rand / norm_rand / R::rgamma /
// R::rbeta) so that set.seed() reproduces a run.
//
// Conventions
//   * rows c = 0..n-1 are bin classes (weights w_c) or, without compression,
//     observations (w_c = 1).  "count" always means a sum of weights.
//   * bins b_cj in {0,...,C_j}; rule (j,l), l in {1,...,C_j}, sends x left iff
//     b_cj < l (ties go right)  [App. C].
//   * node 0 of every tree is the root; a node is a leaf iff left < 0.  Each
//     node owns a contiguous segment [begin,end) of the tree's row
//     permutation `perm` (and [tbegin,tend) of `tperm` for the test design).
//     There is no row-to-leaf map: a prune is O(1), a grow/change/redraw
//     partitions one segment in place [App. C].
//   * Residual representation.  Stored r satisfies
//        R_c = r_c - Doff - sum_{dirty trees t} (mu_t(c) - muR_t(c)),
//     where R is the true class residual ybar - f, muR is the leaf value
//     currently reflected in r, and Doff is a global scalar pending change.
//     Changing the leaves of a tree by delta_k is applied as Doff += delta_big
//     and r -= delta_k - delta_big on every other leaf, so the largest leaf
//     segment is never touched; leaf sums skip the largest leaf by
//     subtracting the others from the running total SigmaR = sum_c w_c R_c.
//     These are exact identities (floating point differs only by rounding),
//     and every quantity the kernels read is the one of App C.

#ifndef SIZEBART_CORE_H
#define SIZEBART_CORE_H

#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <numeric>
#include <limits>
#include <chrono>
#include <R_ext/Lapack.h>

namespace SizeBART {

static const double NEG_INF = -std::numeric_limits<double>::infinity();

inline double unif() { return unif_rand(); }
inline int unifInt(int k) {             // uniform on {0,...,k-1}
  int r = (int)(unif_rand() * (double)k);
  return (r >= k) ? k - 1 : r;
}
inline double lse(double a, double b) {
  if (a == NEG_INF) return b;
  if (b == NEG_INF) return a;
  double m = (a > b) ? a : b;
  return m + std::log(std::exp(a - m) + std::exp(b - m));
}

// ---------------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------------
struct Params {
  int Mmax = 200;
  double aTheta = 1, bTheta = 5, alpha = 0.95, beta = 2;
  double sigmaMu2 = 1, nu = 3, lambda = 1;
  bool intercept = false;   // intercept mu_0 ~ N(0, sigmaInt2) on the centred scale, Gibbs step after (iii)
  double sigmaInt2 = 1;     //   (false: the model without the intercept)
  bool fixedTau = false; double tau2fixed = 1;       // fixed-variance variant
  // move-type probabilities (grow, prune, change, cut-point redraw) [Sec 3.3 defaults]
  double rhoG = 0.25, rhoP = 0.25, rhoC = 0.1, rhoQ = 0.4;
  int HT = 1;               // structure steps per visit (Lemma TreeKernel)
  bool fused = true;        // fused leaf-sum and structure pass [App. C]
  double omega = 0.5; int H = 10;
  double omegaP = 0.5; int Hp = 10; double epsP = 0.05;
  int HS = 1;               // in-scan partner-stump proposals per visited tree [App. C]
  double omegaG = 0.5;      // graft--ungraft share of the partner steps [App. C]
  int HA = 0;               // absorb--extract proposals per sweep [App. C]
  double HIsweep = 0;       // internal cut-point redraws per sweep, in expectation, spread over the tree visits (0 = off)
  int warmSweeps = 0;       // count warm-up: the first warmSweeps sweeps (part of the burn-in) keep the count fixed
  bool likOff = false;      // test mode: likelihood switched off (prior recovery)
  bool geweke = false;      // test mode: redraw Y | f, sigma^2 after each sweep
  bool sigmaFixed = false;  // omit step (iii)
  double sigma2init = 1;
  int Minit = -1;           // -1: ceil(Mmax a/(a+b)) as in Algorithm 1
  bool debugCheck = false;  // verify all running quantities after every sweep
  bool rb = false;          // Rao--Blackwellised pmf of M_eff accumulators [App. C]
  int rbMask = 0;           // bit g set: group g in G_RB (RB_SCAN, RB_BD, RB_PART, RB_AE)
  int rbB = 500;            // batch length b_RB (sweeps)
  int rbNB = 1;             // number of batches N_RB
  bool profile = false;     // per-kernel wall-clock timers
  bool lazyDeath = true;    // bound-first evaluation of single-split deaths (same kernel)
  // Optional kernels (not described in the paper; all off by default, which is the sampler of the paper).  Target unchanged; these only change the transition kernel.
  int gRefresh = 0;         // A: exact auxiliary refresh G = H1 + H2 - 1 every gRefresh sweeps (0: off)
  int gRefreshK = 0;        //    number of active trees refreshed, chosen uniformly given M (0: all)
  bool initPrior = false;   // dispersed starts: initial trees drawn from pi^R restricted to A_X and
                            //   leaves from N(0, tau^2_Minit), instead of Minit stumps (initial state only)
};

// ---------------------------------------------------------------------------
// Data: binned design on the rows (bin classes), root rule tables, bivariate
// bin-count table [App. C]
// ---------------------------------------------------------------------------
struct Data {
  int n = 0;                 // rows seen by the sampler (bin classes or observations)
  double W = 0;              // number of observations = sum of weights
  int p = 0, nmin = 5;
  double alpha = 0.95, beta = 2;
  bool weighted = false; std::vector<double> w;   // class weights (empty if unit)
  bool wide = false;                              // 16-bit bins (some C_j > 255)
  std::vector<uint8_t> X8; std::vector<uint16_t> X16;   // column-major n x p
  std::vector<int> C;                             // cut-points per covariate
  std::vector<int> binOff; int nbins = 0;         // offset of (j, b = 0)
  std::vector<double> Njb;                        // per-bin root counts
  std::vector<int> V0;                            // covariates with C_j >= 1
  std::vector<int> ruleOff; int nrules = 0;       // rule (j,l) -> ruleOff[j] + l - 1
  std::vector<int> ruleJ, ruleL;
  std::vector<double> ruleNL;                     // left count n^L_jl
  std::vector<uint8_t> valid; int nvalid = 0;     // v_jl
  std::vector<double> logGamma, logPiSingle;      // log gamma_jl, log pi^R(T_(j,l))
  bool haveTable = false; std::vector<int> table; // nrules x nbins, N^<_{jl,j'b}
  bool Z1 = false;                                // Z_X = 1 certified
  double Qw = 0;                                  // within-class sum of squares
  int nt = 0; std::vector<uint8_t> Xt8; std::vector<uint16_t> Xt16;  // test design

  double wt(int c) const { return weighted ? w[c] : 1.0; }
  int bin(int c, int j) const { return wide ? X16[(size_t)j * n + c] : X8[(size_t)j * n + c]; }
  int tbin(int i, int j) const { return wide ? Xt16[(size_t)j * nt + i] : Xt8[(size_t)j * nt + i]; }
  int ruleIndex(int j, int l) const { return ruleOff[j] + l - 1; }
  bool haveV0() const { return !V0.empty(); }
  bool haveR0() const { return nvalid > 0; }
};

template <class B> inline const B* colT(const Data& D, int j);
template <> inline const uint8_t* colT<uint8_t>(const Data& D, int j) { return D.X8.data() + (size_t)j * D.n; }
template <> inline const uint16_t* colT<uint16_t>(const Data& D, int j) { return D.X16.data() + (size_t)j * D.n; }
template <class B> inline const B* tcolT(const Data& D, int j);
template <> inline const uint8_t* tcolT<uint8_t>(const Data& D, int j) { return D.Xt8.data() + (size_t)j * D.nt; }
template <> inline const uint16_t* tcolT<uint16_t>(const Data& D, int j) { return D.Xt16.data() + (size_t)j * D.nt; }

// Root sets, validity flags v_jl, prior factors gamma_jl [App. C] and the optional bivariate table [App. C].
inline void prepareData(Data& D, int tableMax) {
  const int n = D.n, p = D.p;
  D.binOff.assign(p + 1, 0);
  for (int j = 0; j < p; ++j) D.binOff[j + 1] = D.binOff[j] + D.C[j] + 1;
  D.nbins = D.binOff[p];
  D.Njb.assign(D.nbins, 0.0);
  for (int j = 0; j < p; ++j) for (int c = 0; c < n; ++c) D.Njb[D.binOff[j] + D.bin(c, j)] += D.wt(c);
  D.V0.clear();
  for (int j = 0; j < p; ++j) if (D.C[j] >= 1) D.V0.push_back(j);
  D.ruleOff.assign(p + 1, 0);
  for (int j = 0; j < p; ++j) D.ruleOff[j + 1] = D.ruleOff[j] + D.C[j];
  D.nrules = D.ruleOff[p];
  D.ruleJ.assign(D.nrules, 0); D.ruleL.assign(D.nrules, 0); D.ruleNL.assign(D.nrules, 0.0);
  D.valid.assign(D.nrules, 0); D.logGamma.assign(D.nrules, 0.0); D.logPiSingle.assign(D.nrules, 0.0);
  D.nvalid = 0;
  const double P1 = D.alpha * std::pow(2.0, -D.beta);
  const int nV0 = (int)D.V0.size();
  for (int j : D.V0) {
    double nL = 0;
    for (int l = 1; l <= D.C[j]; ++l) {
      nL += D.Njb[D.binOff[j] + l - 1];
      int r = D.ruleIndex(j, l);
      D.ruleJ[r] = j; D.ruleL[r] = l; D.ruleNL[r] = nL;
      bool v = (nL >= D.nmin) && (D.W - nL >= D.nmin);
      D.valid[r] = v; D.nvalid += v;
      // P_L = alpha 2^-beta 1{l >= 2 or |V0| >= 2}, P_R = alpha 2^-beta 1{l <= C_j - 1 or |V0| >= 2}
      bool gl = (l >= 2) || (nV0 >= 2), gr = (l <= D.C[j] - 1) || (nV0 >= 2);
      D.logGamma[r] = std::log(D.alpha) + std::log1p(-P1 * gl) + std::log1p(-P1 * gr);
      D.logPiSingle[r] = D.logGamma[r] - std::log((double)nV0) - std::log((double)D.C[j]);
    }
  }
  D.haveTable = (D.nrules > 0) && ((double)D.nbins * (double)D.nbins <= (double)tableMax);
  if (D.haveTable) {
    D.table.assign((size_t)D.nrules * D.nbins, 0);
    std::vector<int> H(D.nbins);
    for (int j : D.V0) {
      std::vector<int> start(D.C[j] + 2, 0);
      for (int c = 0; c < n; ++c) start[D.bin(c, j) + 1]++;
      for (int b = 0; b <= D.C[j]; ++b) start[b + 1] += start[b];
      std::vector<int> ord(n), pos(start.begin(), start.end() - 1);
      for (int c = 0; c < n; ++c) ord[pos[D.bin(c, j)]++] = c;
      std::fill(H.begin(), H.end(), 0);
      for (int l = 1; l <= D.C[j]; ++l) {
        for (int t = start[l - 1]; t < start[l]; ++t) {
          int c = ord[t]; int wc = (int)std::lround(D.wt(c));
          for (int jj = 0; jj < p; ++jj) H[D.binOff[jj] + D.bin(c, jj)] += wc;
        }
        std::copy(H.begin(), H.end(), D.table.begin() + (size_t)D.ruleIndex(j, l) * D.nbins);
      }
    }
  } else D.table.clear();
}

// ---------------------------------------------------------------------------
// Trees [App. C]
// ---------------------------------------------------------------------------
struct Node {
  int parent = -1, left = -1, right = -1, depth = 0, var = -1, cut = -1;
  int nV = 0;                      // |V(eta)|: covariates with a nonempty range
  int begin = 0, end = 0;          // training segment in perm
  int tbegin = 0, tend = 0;        // test segment in tperm
  double cnt = 0;                  // count (sum of weights) of the node
  double mu = 0, muR = 0;          // leaf value, and the value reflected in r
  double s = 0;                    // leaf sum of the partial residual (scratch)
  bool used = true;
  bool isLeaf() const { return left < 0; }
  int len() const { return end - begin; }
};
typedef std::vector<Node> Nodes;

struct Tree {
  Nodes nd;
  std::vector<int> freeL;
  std::vector<int> perm, tperm;
  int K = 1;           // number of leaves
  long G = 1;          // auxiliary count G_m [Eq. ExtendedTarget]
  bool dirty = false;  // some leaf has mu != muR
  bool isStump() const { return nd[0].left < 0; }
  bool isSingle() const {
    return nd[0].left >= 0 && nd[nd[0].left].left < 0 && nd[nd[0].right].left < 0;
  }
  // reset to a stump; perm/tperm stay permutations (any order is a valid
  // segment for the root), so they are re-initialised only when resized
  void resetStump(int n, int nt, double W, int nV0) {
    nd.assign(1, Node()); freeL.clear();
    if ((int)perm.size() != n) { perm.resize(n); std::iota(perm.begin(), perm.end(), 0); }
    if ((int)tperm.size() != nt) { tperm.resize(nt); std::iota(tperm.begin(), tperm.end(), 0); }
    Node& r = nd[0];
    r.begin = 0; r.end = n; r.tbegin = 0; r.tend = nt; r.cnt = W; r.nV = nV0; r.mu = r.muR = 0;
    K = 1; G = 1; dirty = false;
  }
  int alloc() {
    if (!freeL.empty()) { int k = freeL.back(); freeL.pop_back(); nd[k] = Node(); return k; }
    nd.push_back(Node()); return (int)nd.size() - 1;
  }
  void release(int k) { nd[k].used = false; nd[k].left = nd[k].right = -1; freeL.push_back(k); }
  double sumMu2() const {
    double s = 0; for (const Node& e : nd) if (e.used && e.left < 0) s += e.mu * e.mu;
    return s;
  }
  int depthMax() const {
    int d = 0; for (const Node& e : nd) if (e.used && e.left < 0) d = std::max(d, e.depth);
    return d;
  }
};

// ---- structural helpers on node arrays (work on trees and on copies) -------
// range (lo, hi) of covariate j at node k: nearest ancestor bounds [App. C]
inline void rangeOf(const Nodes& nd, int k, int j, int Cj, int& lo, int& hi) {
  lo = 0; hi = Cj + 1; bool hl = false, hh = false;
  int a = k;
  while (nd[a].parent >= 0) {
    int pa = nd[a].parent; const Node& P = nd[pa];
    if (P.var == j) {
      if (P.left == a) { if (!hh) { hi = P.cut; hh = true; } }
      else { if (!hl) { lo = P.cut; hl = true; } }
      if (hl && hh) break;
    }
    a = pa;
  }
}
// rule (j,l) divides node k iff lo < l < hi
inline bool dividesNode(const Nodes& nd, const Data& D, int k, int j, int l) {
  int lo, hi; rangeOf(nd, k, j, D.C[j], lo, hi);
  return lo < l && l < hi;
}
// side of a node not divided by (j,l): 0 = left (hi <= l), 1 = right (lo >= l)
inline int sideOf(const Nodes& nd, const Data& D, int k, int j, int l) {
  int lo, hi; rangeOf(nd, k, j, D.C[j], lo, hi);
  return (hi <= l) ? 0 : 1;
}
// |V| of the children of node k split by (j,l)  [App. C]
inline void childNV(const Nodes& nd, const Data& D, int k, int j, int l, int& nVL, int& nVR) {
  int lo, hi; rangeOf(nd, k, j, D.C[j], lo, hi);
  int v = nd[k].nV;
  nVL = v - 1 + ((l - lo - 1) >= 1 ? 1 : 0);
  nVR = v - 1 + ((hi - l - 1) >= 1 ? 1 : 0);
}
// structural split of leaf k (no segments): appends two nodes
inline void structSplit(Nodes& nd, const Data& D, int k, int j, int l) {
  int nVL, nVR; childNV(nd, D, k, j, l, nVL, nVR);
  int a = (int)nd.size(); nd.push_back(Node()); nd.push_back(Node());
  int b = a + 1, d = nd[k].depth;
  nd[k].var = j; nd[k].cut = l; nd[k].left = a; nd[k].right = b;
  nd[a].parent = k; nd[a].depth = d + 1; nd[a].nV = nVL;
  nd[b].parent = k; nd[b].depth = d + 1; nd[b].nV = nVR;
}
inline void collectLeaves(const Nodes& nd, std::vector<int>& L) {
  L.clear(); for (int k = 0; k < (int)nd.size(); ++k) if (nd[k].used && nd[k].left < 0) L.push_back(k);
}
// N(T): internal nodes whose two children are leaves
inline void collectN(const Nodes& nd, std::vector<int>& N) {
  N.clear();
  for (int k = 0; k < (int)nd.size(); ++k) {
    const Node& e = nd[k];
    if (e.used && e.left >= 0 && nd[e.left].left < 0 && nd[e.right].left < 0) N.push_back(k);
  }
}

// ---- row kernels (hot loops) ---------------------------------------------------
// sum of w_c r_c over a segment (4 accumulators)
template <bool WT>
inline double segRaw(const int* perm, int b, int e, const double* r, const double* w) {
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0; int t = b;
  for (; t + 3 < e; t += 4) {
    int i0 = perm[t], i1 = perm[t + 1], i2 = perm[t + 2], i3 = perm[t + 3];
    if (WT) { s0 += w[i0] * r[i0]; s1 += w[i1] * r[i1]; s2 += w[i2] * r[i2]; s3 += w[i3] * r[i3]; }
    else { s0 += r[i0]; s1 += r[i1]; s2 += r[i2]; s3 += r[i3]; }
  }
  for (; t < e; ++t) { int i = perm[t]; s0 += WT ? w[i] * r[i] : r[i]; }
  return (s0 + s1) + (s2 + s3);
}
// left count and left sum of w r over a segment for rule (col < l); no writes
template <class B, bool WT>
inline void splitStats(const int* perm, int b, int e, const B* col, int l, const double* r,
                       const double* w, double& cL, double& sL) {
  double s0 = 0, s1 = 0, s2 = 0, s3 = 0, c0 = 0, c1 = 0, c2 = 0, c3 = 0;
  int ic = 0, t = b;
  for (; t + 3 < e; t += 4) {
    int i0 = perm[t], i1 = perm[t + 1], i2 = perm[t + 2], i3 = perm[t + 3];
    bool g0 = col[i0] < l, g1 = col[i1] < l, g2 = col[i2] < l, g3 = col[i3] < l;
    if (WT) {
      double v0 = w[i0], v1 = w[i1], v2 = w[i2], v3 = w[i3];
      s0 += g0 ? v0 * r[i0] : 0.0; s1 += g1 ? v1 * r[i1] : 0.0; s2 += g2 ? v2 * r[i2] : 0.0; s3 += g3 ? v3 * r[i3] : 0.0;
      c0 += g0 ? v0 : 0.0; c1 += g1 ? v1 : 0.0; c2 += g2 ? v2 : 0.0; c3 += g3 ? v3 : 0.0;
    } else {
      s0 += g0 ? r[i0] : 0.0; s1 += g1 ? r[i1] : 0.0; s2 += g2 ? r[i2] : 0.0; s3 += g3 ? r[i3] : 0.0;
      ic += (int)g0 + (int)g1 + (int)g2 + (int)g3;
    }
  }
  for (; t < e; ++t) {
    int i = perm[t]; bool g = col[i] < l;
    if (WT) { s0 += g ? w[i] * r[i] : 0.0; c0 += g ? w[i] : 0.0; } else { s0 += g ? r[i] : 0.0; ic += (int)g; }
  }
  cL = WT ? (c0 + c1) + (c2 + c3) : (double)ic;
  sL = (s0 + s1) + (s2 + s3);
}
// the same over all rows (root segment) in row order: no gather through perm.
// Written so that clang vectorizes it (the reduction may be reassociated,
// which changes the result only by rounding).
#if defined(__clang__)
#define TS_REASSOC _Pragma("clang fp reassociate(on)")
#else
#define TS_REASSOC
#endif
template <class B, bool WT>
inline void rootStats(int n, const B* col, int l, const double* r, const double* w, double& cL, double& sL) {
  TS_REASSOC
  double s = 0, c = 0; int ic = 0;
  if (WT) { for (int i = 0; i < n; ++i) { double g = (col[i] < l) ? 1.0 : 0.0; s += g * w[i] * r[i]; c += g * w[i]; } cL = c; }
  else { for (int i = 0; i < n; ++i) { double g = (col[i] < l) ? 1.0 : 0.0; s += g * r[i]; ic += (col[i] < l); } cL = (double)ic; }
  sL = s;
}
// root change of a single-split tree with old rule (colO < l0): new-left count,
// new-left raw sum, and the count of new-left rows in the old left child
template <class B, bool WT>
inline void rootChangeStats(int n, const B* col, int l, const B* colO, int l0, const double* r, const double* w,
                            double& cL, double& sL, double& cLa) {
  TS_REASSOC
  double s = 0, c = 0, ca = 0; int ic = 0, ia = 0;
  if (WT) {
    for (int i = 0; i < n; ++i) {
      double g = (col[i] < l) ? 1.0 : 0.0, h = (colO[i] < l0) ? g : 0.0;
      s += g * w[i] * r[i]; c += g * w[i]; ca += h * w[i];
    }
    cL = c; cLa = ca;
  } else {
    for (int i = 0; i < n; ++i) {
      int g = col[i] < l, h = g & (colO[i] < l0);
      s += (g ? 1.0 : 0.0) * r[i]; ic += g; ia += h;
    }
    cL = (double)ic; cLa = (double)ia;
  }
  sL = s;
}
// branchless stable-enough partition of perm[b,e) by (col < l) through scr;
// returns the number of rows sent left and their count in cL
template <class B, bool WT>
inline int partitionSeg(int* perm, int b, int e, const B* col, int l, int* scr, const double* w, double& cL) {
  int N = e - b, a = 0, z = N; double c = 0;
  for (int t = b; t < e; ++t) {
    int i = perm[t]; int g = col[i] < l;
    scr[a] = i; scr[z - 1] = i; a += g; z -= 1 - g;
    if (WT) c += g ? w[i] : 0.0;
  }
  std::memcpy(perm + b, scr, (size_t)N * sizeof(int));
  cL = WT ? c : (double)a;
  return a;
}
inline void segAdd(const int* perm, int b, int e, double* r, double d) {
  for (int t = b; t < e; ++t) r[perm[t]] += d;
}
// fused variant of splitStats [App. C]: also returns the
// total raw sum sT of w r over the segment (the current sum of the leaf)
template <class B, bool WT>
inline void splitStatsT(const int* perm, int b, int e, const B* col, int l, const double* r,
                        const double* w, double& cL, double& sL, double& sT) {
  double s0 = 0, s1 = 0, t0 = 0, t1 = 0, c0 = 0, c1 = 0;
  int ic = 0, t = b;
  for (; t + 1 < e; t += 2) {
    int i0 = perm[t], i1 = perm[t + 1];
    bool g0 = col[i0] < l, g1 = col[i1] < l;
    double v0 = WT ? w[i0] * r[i0] : r[i0], v1 = WT ? w[i1] * r[i1] : r[i1];
    s0 += g0 ? v0 : 0.0; s1 += g1 ? v1 : 0.0; t0 += v0; t1 += v1;
    if (WT) { c0 += g0 ? w[i0] : 0.0; c1 += g1 ? w[i1] : 0.0; } else ic += (int)g0 + (int)g1;
  }
  for (; t < e; ++t) {
    int i = perm[t]; bool g = col[i] < l; double v = WT ? w[i] * r[i] : r[i];
    s0 += g ? v : 0.0; t0 += v;
    if (WT) c0 += g ? w[i] : 0.0; else ic += (int)g;
  }
  cL = WT ? c0 + c1 : (double)ic;
  sL = s0 + s1; sT = t0 + t1;
}
template <class B, bool WT>
inline void rootStatsT(int n, const B* col, int l, const double* r, const double* w, double& cL, double& sL, double& sT) {
  TS_REASSOC
  double s = 0, c = 0, tt = 0; int ic = 0;
  if (WT) { for (int i = 0; i < n; ++i) { double g = (col[i] < l) ? 1.0 : 0.0, v = w[i] * r[i]; s += g * v; c += g * w[i]; tt += v; } cL = c; }
  else { for (int i = 0; i < n; ++i) { double g = (col[i] < l) ? 1.0 : 0.0; s += g * r[i]; ic += (col[i] < l); tt += r[i]; } cL = (double)ic; }
  sL = s; sT = tt;
}
// fused root change of a single-split tree: as rootChangeStats, plus the raw
// sums over the current left child (colO < l0) and over all rows
template <class B, bool WT>
inline void rootChangeStatsT(int n, const B* col, int l, const B* colO, int l0, const double* r, const double* w,
                             double& cL, double& sL, double& cLa, double& sOL, double& sT) {
  TS_REASSOC
  double s = 0, c = 0, ca = 0, so = 0, tt = 0; int ic = 0, ia = 0;
  if (WT) {
    for (int i = 0; i < n; ++i) {
      double g = (col[i] < l) ? 1.0 : 0.0, go = (colO[i] < l0) ? 1.0 : 0.0, v = w[i] * r[i];
      s += g * v; c += g * w[i]; ca += g * go * w[i]; so += go * v; tt += v;
    }
    cL = c; cLa = ca;
  } else {
    for (int i = 0; i < n; ++i) {
      int g = col[i] < l, go = colO[i] < l0;
      double v = r[i];
      s += (g ? 1.0 : 0.0) * v; ic += g; ia += g & go; so += (go ? 1.0 : 0.0) * v; tt += v;
    }
    cL = (double)ic; cLa = (double)ia;
  }
  sL = s; sOL = so; sT = tt;
}
// per-bin counts qc[b - lo] and raw sums qs[b - lo] of w r over a segment
// (cut-point redraw, App. C)
template <class B, bool WT>
inline void binAcc(const int* perm, int b, int e, const B* col, int lo, const double* r, const double* w,
                   double* qc, double* qs) {
  for (int t = b; t < e; ++t) {
    int i = perm[t]; int bb = (int)col[i] - lo;
    if (WT) { qc[bb] += w[i]; qs[bb] += w[i] * r[i]; } else { qc[bb] += 1.0; qs[bb] += r[i]; }
  }
}
// per-bin raw sums over all rows in storage order (root of a single-split tree;
// the counts are the precomputed root counts N_jb)
template <class B, bool WT>
inline void rootBinAcc(int n, const B* col, const double* r, const double* w, double* qs) {
  for (int i = 0; i < n; ++i) qs[col[i]] += WT ? w[i] * r[i] : r[i];
}

// ---------------------------------------------------------------------------
// Counters
// ---------------------------------------------------------------------------
enum { C_GROW_P, C_GROW_A, C_PRUNE_P, C_PRUNE_A, C_CHANGE_P, C_CHANGE_A,
       C_B_STUMP_P, C_B_STUMP_A, C_B_SINGLE_P, C_B_SINGLE_A, C_B_DEEP_P, C_B_DEEP_A,
       C_D_STUMP_P, C_D_STUMP_A, C_D_SINGLE_P, C_D_SINGLE_A, C_D_DEEP_P, C_D_DEEP_A,
       C_PB_P, C_PB_A, C_PD_P, C_PD_A, C_PNULL, C_SREBUILD,
       C_SB_P, C_SB_A, C_SD_P, C_SD_A, C_SD_NOTSTUMP, C_S_NULL, C_S_UMPASS,
       C_GROW_INVALID, C_CHANGE_INVALID,
       C_UG_P, C_UG_A, C_UG_NULL, C_GR_P, C_GR_A, C_GR_REJ0,
       C_EX_P, C_EX_A, C_EX_NULL, C_AB_P, C_AB_A, C_AB_REJ0, C_AE_NULL,
       C_BIRTH_INVALID, C_GEOM_CALLS, C_GEOM_DRAWS, C_GDEATH_REJ,
       C_ROWS_STATS, C_ROWS_ROOT, C_ROWS_SUMS, C_ROWS_APPLY, C_ROWS_PART, C_LAZY_DEATH_REJ,
       C_REDRAW_P, C_REDRAW_MOVED, C_ROWS_REDRAW,
       // optional kernel (not in the paper): A auxiliary refresh
       C_AR_CALLS, C_AR_TREES,
       // internal cut-point redraw
       C_IR_P, C_IR_MOVED, C_ROWS_IR,
       // level shifts of the intercept
       C_LEVEL,
       C_NCOUNT };
static const char* COUNT_NAMES[C_NCOUNT] = {
  "grow_prop", "grow_acc", "prune_prop", "prune_acc", "change_prop", "change_acc",
  "birth_stump_prop", "birth_stump_acc", "birth_single_prop", "birth_single_acc",
  "birth_deep_prop", "birth_deep_acc", "death_stump_prop", "death_stump_acc",
  "death_single_prop", "death_single_acc", "death_deep_prop", "death_deep_acc",
  "pbirth_prop", "pbirth_acc", "pdeath_prop", "pdeath_acc", "partner_null", "S_rebuilds",
  "sbirth_prop", "sbirth_acc", "sdeath_prop", "sdeath_acc", "sdeath_notstump", "scan_null",
  "scan_um_pass", "grow_invalid", "change_invalid",
  "ungraft_prop", "ungraft_acc", "ungraft_null", "graft_prop", "graft_acc", "graft_rej0",
  "extract_prop", "extract_acc", "extract_null", "absorb_prop", "absorb_acc", "absorb_rej0", "ae_null",
  "birth_invalid", "geom_calls", "geom_draws", "death_G_rej",
  "rows_split_stats", "rows_root_stats", "rows_leaf_sums", "rows_apply", "rows_partition", "death_single_lazy_rej",
  "redraw_prop", "redraw_moved", "rows_redraw",
  "aux_refresh_calls", "aux_refresh_trees", "ir_prop", "ir_moved", "rows_ir", "level_shifts" };

enum Kind { STUMP = 0, SINGLE = 1, DEEP = 2 };
// kernel groups for timers and the Rao--Blackwell accumulators
enum { K_BACKFIT, K_BD, K_PARTNER, K_AE, K_SIGMA, K_STORE, K_NKER };
// RB groups of App. C: (i') in-scan, (ii) birth--death, (ii') partner steps
// (plain and graft--ungraft: the H_p identical partner-step kernels, pooled),
// (ii'') absorb--extract
enum { RB_SCAN, RB_BD, RB_PART, RB_AE, RB_NG };
static const int RB_PLAIN = RB_PART, RB_GU = RB_PART;

// ---------------------------------------------------------------------------
// Sampler
// ---------------------------------------------------------------------------
struct Sampler {
  Data& D; Params P;
  int n, p, nt; double W;
  std::vector<double> R;        // stored class residual r (see header)
  double Doff = 0;              // global scalar pending change
  double SigmaR = 0;            // sum_c w_c R_c (true residual)
  double sigma2 = 1;
  double mu0 = 0;               // intercept (centred scale); 0 when P.intercept is false
  std::vector<double> Ycls;     // class means ybar_c (the data) minus the intercept mu0
  std::vector<Tree*> ens, pool, dirtyList;
  Tree* scratch = nullptr; Tree* scratchG = nullptr;
  double Smu = 0; long Nleaf = 0;
  // informed-proposal cache [App. C]
  std::vector<double> S, Stil; bool Sfresh = false;
  std::vector<double> qsLogPsi, qsSL, qsLogXi, qsCum, tilLogPsi, tilSL, tilLogXi;
  double qsLogZ = 0; bool qsValid = false; int qsM = -1; bool qsCumValid = false;
  // prior tables
  std::vector<double> lP, l1mP;
  // scratch buffers (grow to their maximum size and are then reused)
  std::vector<int> scr, mapA, leafBuf, LgBuf, NBuf, leafA, leafB, leafT;
  std::vector<double> sTa, sTb;
  // in-scan partner statistics (leaves of the tree currently in slot m)
  Tree* pT = nullptr;
  std::vector<int> pNode, qNode;
  std::vector<double> pn, ps, pmu, qn, qs, qmu, stV, stMh, newMu;
  double stG = 0, stSum = 0;
  // two-tree Gram quantities [Eq. Psi2]
  std::vector<double> nA, nB, Cab, sA, sB, muA, muB, Lch, wch, beta, zbuf;
  // graft--ungraft / absorb--extract scratch
  Nodes tmpNd; std::vector<int> candJ, candL, fJ, fL, fS, fStart, sepNodes, mapT, sideT;
  std::vector<char> flagBuf; std::vector<double> cvec;
  double cnt[C_NCOUNT];
  double tsec[K_NKER];
  // Rao--Blackwell accumulators [App. C], index ((batch * RB_NG + g) * L + k),
  // L = Mmax + 2: sums S^b, S^d of a-hat, application counts n^b, n^d, and
  // numbers v^b, v^d of sweeps with at least one application; recorded only
  // after burn-in (rbBatch >= 0)
  std::vector<double> rbSB, rbNB, rbSD, rbND, rbVB, rbVD;
  std::vector<long> rbStampB, rbStampD;           // RB_NG x L: last sweep counted in v
  int rbBatch = -1; long rbSweep = 0;
  long iterCount = 0;
  // max |R err|, segment errs, count errs, Smu err, Nleaf err, S err,
  // in-scan residual err, in-scan partner err
  double dbg[8] = {0, 0, 0, 0, 0, 0, 0, 0};

  Sampler(Data& D_, const Params& P_) : D(D_), P(P_), n(D_.n), p(D_.p), nt(D_.nt), W(D_.W) {
    R.assign(n, 0); Ycls.assign(n, 0);
    S.assign(D.nbins, 0); Stil.assign(D.nbins, 0);
    qsLogPsi.assign(D.nrules, 0); qsSL.assign(D.nrules, 0); qsLogXi.assign(D.nrules, NEG_INF);
    qsCum.assign(D.nrules, 0);
    tilLogPsi.assign(D.nrules, 0); tilSL.assign(D.nrules, 0); tilLogXi.assign(D.nrules, NEG_INF);
    scr.assign(std::max(n, nt) + 1, 0); mapA.assign(n, 0);
    lP.resize(256); l1mP.resize(256);
    for (int d = 0; d < 256; ++d) { double Pd = Psplit(d); lP[d] = std::log(Pd); l1mP[d] = std::log1p(-Pd); }
    pmCap = (int)std::min(W + 1.0, 65536.0);
    scratch = new Tree(); scratch->resetStump(n, nt, W, (int)D.V0.size());
    scratchG = new Tree(); scratchG->resetStump(n, nt, W, (int)D.V0.size());
    for (int c = 0; c < C_NCOUNT; ++c) cnt[c] = 0;
    for (int c = 0; c < K_NKER; ++c) tsec[c] = 0;
    if (P.rb) {
      size_t G = (size_t)RB_NG * (P.Mmax + 2), L = G * (size_t)std::max(1, P.rbNB);
      rbSB.assign(L, 0); rbNB.assign(L, 0); rbSD.assign(L, 0); rbND.assign(L, 0); rbVB.assign(L, 0); rbVD.assign(L, 0);
      rbStampB.assign(G, -1); rbStampD.assign(G, -1);
    }
  }
  ~Sampler() {
    for (Tree* t : ens) delete t;
    for (Tree* t : pool) delete t;
    delete scratch; delete scratchG;
  }
  Tree* getTree() {
    Tree* t;
    if (!pool.empty()) { t = pool.back(); pool.pop_back(); } else t = new Tree();
    t->resetStump(n, nt, W, (int)D.V0.size());
    return t;
  }
  void putTree(Tree* t) { pool.push_back(t); }

  // ---- prior / likelihood primitives -------------------------------------
  double tau2(int M) const { return P.fixedTau ? P.tau2fixed : P.sigmaMu2 / (double)M; }
  double Psplit(int d) const { return P.alpha * std::pow(1.0 + d, -P.beta); }
  double logP(int d) const { return d < 256 ? lP[d] : std::log(Psplit(d)); }
  double log1mP(int d) const { return d < 256 ? l1mP[d] : std::log1p(-Psplit(d)); }
  // log Psi(n, s; tau2, sigma2) [Eq. Psi]; likelihood-off mode gives 0.
  // log Psi = A(n) + B(n) s^2 with A(n) = -log(1 + n tau2/sigma2)/2 and
  // B(n) = tau2 / (2 sigma2 (sigma2 + n tau2)).  Counts are sums of integer
  // weights, so A and B are memoised per integer count for the current
  // (tau2, sigma2) (a few slots, LRU; entries are filled on first use and
  // invalidated by a key, so a new (tau2, sigma2) costs O(1)).  This changes
  // nothing but the order of floating-point operations.
  struct PsiMemo { double t2 = -1, s2 = -1; long used = 0; int key = 0; std::vector<double> A, B; std::vector<int> stamp; };
  mutable PsiMemo pmemo[4]; mutable int pmKey = 0; mutable long pmClock = 0; int pmCap = 0;
  PsiMemo& memoFor(double t2) const {
    for (PsiMemo& q : pmemo) if (q.t2 == t2 && q.s2 == sigma2) { q.used = ++pmClock; return q; }
    PsiMemo* q = &pmemo[0];
    for (PsiMemo& c : pmemo) if (c.used < q->used) q = &c;
    if ((int)q->stamp.size() != pmCap) { q->A.assign(pmCap, 0.0); q->B.assign(pmCap, 0.0); q->stamp.assign(pmCap, 0); }
    q->t2 = t2; q->s2 = sigma2; q->key = ++pmKey; q->used = ++pmClock;
    return *q;
  }
  double lpsiDirect(double nn, double s, double t2) const {
    return -0.5 * std::log1p(nn * t2 / sigma2) + t2 * s * s / (2.0 * sigma2 * (sigma2 + nn * t2));
  }
  double lpsi(double nn, double s, double t2) const {
    if (P.likOff) return 0.0;
    int c = (int)nn;
    if (c < 0 || c >= pmCap || (double)c != nn) return lpsiDirect(nn, s, t2);
    PsiMemo& q = memoFor(t2);
    if (q.stamp[c] != q.key) {
      q.A[c] = -0.5 * std::log1p(nn * t2 / sigma2); q.B[c] = t2 / (2.0 * sigma2 * (sigma2 + nn * t2)); q.stamp[c] = q.key;
    }
    return q.A[c] + q.B[c] * s * s;
  }
  // the same with the memo slot already located (hot loop of the redraw)
  double lpsiQ(PsiMemo& q, double nn, double s) const {
    int c = (int)nn;
    if (c < 0 || c >= pmCap || (double)c != nn) return lpsiDirect(nn, s, q.t2);
    if (q.stamp[c] != q.key) {
      q.A[c] = -0.5 * std::log1p(nn * q.t2 / sigma2); q.B[c] = q.t2 / (2.0 * sigma2 * (sigma2 + nn * q.t2)); q.stamp[c] = q.key;
    }
    return q.A[c] + q.B[c] * s * s;
  }
  // draw from the conjugate leaf conditional N(muhat, V) [App. C]
  double drawLeaf(double nn, double s, double t2) const {
    double prec = (P.likOff ? 0.0 : nn / sigma2) + 1.0 / t2;
    double V = 1.0 / prec;
    double mean = P.likOff ? 0.0 : V * s / sigma2;
    return mean + std::sqrt(V) * norm_rand();
  }
  double rhoB(int M) const { return M == 0 ? 1.0 : (M >= P.Mmax ? 0.0 : 0.5); }
  double logBBratio(int M) const {        // log BB(M+1)/BB(M)
    return std::log((double)(P.Mmax - M)) + std::log(P.aTheta + M) - std::log(M + 1.0) -
           std::log(P.bTheta + P.Mmax - M - 1.0);
  }
  // log Lambda_M over trees with NL leaves and sum of squares Sm
  double logLambda(int M, double NL, double Sm) const {
    if (P.fixedTau || M == 0) return 0.0;
    return 0.5 * NL * std::log((M + 1.0) / (double)M) - Sm / (2.0 * P.sigmaMu2);
  }
  double logBDfac(int M, double NL, double Sm) const {
    return logBBratio(M) + std::log(1.0 - rhoB(M + 1)) - std::log(rhoB(M)) + logLambda(M, NL, Sm);
  }
  double omegaEff() const { return D.haveR0() ? P.omega : 1.0; }
  double logOmega() const { return std::log(omegaEff()); }
  double logPiCirc() const { return D.haveV0() ? std::log1p(-P.alpha) : 0.0; }
  // log gamma_eta: grow factor at node k of nd with rule (j,l) [Lemma Graft(c)]
  double logGrowFac(const Nodes& nd, int k, int j, int l) const {
    int lo, hi; rangeOf(nd, k, j, D.C[j], lo, hi);
    int v = nd[k].nV, d = nd[k].depth;
    int nVL = v - 1 + ((l - lo - 1) >= 1 ? 1 : 0), nVR = v - 1 + ((hi - l - 1) >= 1 ? 1 : 0);
    double Pc = Psplit(d + 1);
    return logP(d) - log1mP(d) + std::log1p(-(nVL > 0 ? Pc : 0.0)) + std::log1p(-(nVR > 0 ? Pc : 0.0))
         - std::log((double)v) - std::log((double)(hi - lo - 1));
  }
  // DrawRule [App. C]: j uniform on {1..p} until j in V(eta), then l uniform on C_j(eta)
  void drawRule(const Nodes& nd, int k, int& j, int& l) {
    if (nd[k].nV <= 0) Rcpp::stop("drawRule called at a non-growable node");
    for (;;) {
      int jj = unifInt(p);
      if (D.C[jj] == 0) continue;
      int lo, hi; rangeOf(nd, k, jj, D.C[jj], lo, hi);
      int nc = hi - lo - 1;
      if (nc >= 1) { j = jj; l = lo + 1 + unifInt(nc); return; }
    }
  }
  // record one application of a factor of group g at level M: a = its
  // acceptance probability, or the unbiased estimate of App. C
  void rbRec(int g, int M, bool birth, double a) {
    if (!P.rb || rbBatch < 0 || !((P.rbMask >> g) & 1) || M < 0 || M > P.Mmax) return;
    size_t gk = (size_t)g * (P.Mmax + 2) + M;
    size_t k = (size_t)rbBatch * RB_NG * (P.Mmax + 2) + gk;
    if (birth) {
      rbSB[k] += a; rbNB[k] += 1;
      if (rbStampB[gk] != rbSweep) { rbStampB[gk] = rbSweep; rbVB[k] += 1; }
    } else {
      rbSD[k] += a; rbND[k] += 1;
      if (rbStampD[gk] != rbSweep) { rbStampD[gk] = rbSweep; rbVD[k] += 1; }
    }
  }

  // ---- row-kernel dispatch --------------------------------------------------
  double segRawD(const Tree& T, int k) {
    const Node& e = T.nd[k];
    cnt[C_ROWS_SUMS] += e.end - e.begin;
    return D.weighted ? segRaw<true>(T.perm.data(), e.begin, e.end, R.data(), D.w.data())
                      : segRaw<false>(T.perm.data(), e.begin, e.end, R.data(), nullptr);
  }
  void splitStatsD(const int* perm, int b, int e, int j, int l, double& cL, double& sL) {
    cnt[C_ROWS_STATS] += e - b;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      if (D.weighted) splitStats<uint16_t, true>(perm, b, e, c, l, R.data(), w, cL, sL);
      else splitStats<uint16_t, false>(perm, b, e, c, l, R.data(), w, cL, sL);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      if (D.weighted) splitStats<uint8_t, true>(perm, b, e, c, l, R.data(), w, cL, sL);
      else splitStats<uint8_t, false>(perm, b, e, c, l, R.data(), w, cL, sL);
    }
  }
  void rootStatsD(int j, int l, double& cL, double& sL) {
    cnt[C_ROWS_ROOT] += n;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      if (D.weighted) rootStats<uint16_t, true>(n, c, l, R.data(), w, cL, sL); else rootStats<uint16_t, false>(n, c, l, R.data(), w, cL, sL);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      if (D.weighted) rootStats<uint8_t, true>(n, c, l, R.data(), w, cL, sL); else rootStats<uint8_t, false>(n, c, l, R.data(), w, cL, sL);
    }
  }
  void rootChangeStatsD(int j, int l, int j0, int l0, double& cL, double& sL, double& cLa) {
    cnt[C_ROWS_ROOT] += n;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j); const uint16_t* c0 = colT<uint16_t>(D, j0);
      if (D.weighted) rootChangeStats<uint16_t, true>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa);
      else rootChangeStats<uint16_t, false>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa);
    } else { const uint8_t* c = colT<uint8_t>(D, j); const uint8_t* c0 = colT<uint8_t>(D, j0);
      if (D.weighted) rootChangeStats<uint8_t, true>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa);
      else rootChangeStats<uint8_t, false>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa);
    }
  }
  void splitStatsTD(const int* perm, int b, int e, int j, int l, double& cL, double& sL, double& sT) {
    cnt[C_ROWS_STATS] += e - b;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      if (D.weighted) splitStatsT<uint16_t, true>(perm, b, e, c, l, R.data(), w, cL, sL, sT);
      else splitStatsT<uint16_t, false>(perm, b, e, c, l, R.data(), w, cL, sL, sT);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      if (D.weighted) splitStatsT<uint8_t, true>(perm, b, e, c, l, R.data(), w, cL, sL, sT);
      else splitStatsT<uint8_t, false>(perm, b, e, c, l, R.data(), w, cL, sL, sT);
    }
  }
  void rootStatsTD(int j, int l, double& cL, double& sL, double& sT) {
    cnt[C_ROWS_ROOT] += n;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      if (D.weighted) rootStatsT<uint16_t, true>(n, c, l, R.data(), w, cL, sL, sT); else rootStatsT<uint16_t, false>(n, c, l, R.data(), w, cL, sL, sT);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      if (D.weighted) rootStatsT<uint8_t, true>(n, c, l, R.data(), w, cL, sL, sT); else rootStatsT<uint8_t, false>(n, c, l, R.data(), w, cL, sL, sT);
    }
  }
  void rootChangeStatsTD(int j, int l, int j0, int l0, double& cL, double& sL, double& cLa, double& sOL, double& sT) {
    cnt[C_ROWS_ROOT] += n;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j); const uint16_t* c0 = colT<uint16_t>(D, j0);
      if (D.weighted) rootChangeStatsT<uint16_t, true>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa, sOL, sT);
      else rootChangeStatsT<uint16_t, false>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa, sOL, sT);
    } else { const uint8_t* c = colT<uint8_t>(D, j); const uint8_t* c0 = colT<uint8_t>(D, j0);
      if (D.weighted) rootChangeStatsT<uint8_t, true>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa, sOL, sT);
      else rootChangeStatsT<uint8_t, false>(n, c, l, c0, l0, R.data(), w, cL, sL, cLa, sOL, sT);
    }
  }
  void binAccD(const int* perm, int b, int e, int j, int lo, double* qc, double* qs) {
    cnt[C_ROWS_REDRAW] += e - b;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      if (D.weighted) binAcc<uint16_t, true>(perm, b, e, c, lo, R.data(), w, qc, qs); else binAcc<uint16_t, false>(perm, b, e, c, lo, R.data(), w, qc, qs);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      if (D.weighted) binAcc<uint8_t, true>(perm, b, e, c, lo, R.data(), w, qc, qs); else binAcc<uint8_t, false>(perm, b, e, c, lo, R.data(), w, qc, qs);
    }
  }
  void rootBinAccD(int j, double* qs) {
    cnt[C_ROWS_REDRAW] += n;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      if (D.weighted) rootBinAcc<uint16_t, true>(n, c, R.data(), w, qs); else rootBinAcc<uint16_t, false>(n, c, R.data(), w, qs);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      if (D.weighted) rootBinAcc<uint8_t, true>(n, c, R.data(), w, qs); else rootBinAcc<uint8_t, false>(n, c, R.data(), w, qs);
    }
  }
  int partTrain(int* perm, int b, int e, int j, int l, double& cL) {
    cnt[C_ROWS_PART] += e - b;
    const double* w = D.weighted ? D.w.data() : nullptr;
    if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
      return D.weighted ? partitionSeg<uint16_t, true>(perm, b, e, c, l, scr.data(), w, cL)
                        : partitionSeg<uint16_t, false>(perm, b, e, c, l, scr.data(), w, cL);
    } else { const uint8_t* c = colT<uint8_t>(D, j);
      return D.weighted ? partitionSeg<uint8_t, true>(perm, b, e, c, l, scr.data(), w, cL)
                        : partitionSeg<uint8_t, false>(perm, b, e, c, l, scr.data(), w, cL);
    }
  }
  int partTest(int* perm, int b, int e, int j, int l) {
    double cL;
    if (D.wide) return partitionSeg<uint16_t, false>(perm, b, e, tcolT<uint16_t>(D, j), l, scr.data(), nullptr, cL);
    return partitionSeg<uint8_t, false>(perm, b, e, tcolT<uint8_t>(D, j), l, scr.data(), nullptr, cL);
  }

  // ---- tree operations with segments ------------------------------------------
  // split leaf k by (j,l): partitions the training and test segments; the
  // children inherit mu and muR (the value reflected in r) of k
  void splitLeaf(Tree& T, int k, int j, int l) {
    int nVL, nVR; childNV(T.nd, D, k, j, l, nVL, nVR);
    int bg = T.nd[k].begin, en = T.nd[k].end, tb = T.nd[k].tbegin, te = T.nd[k].tend;
    double cL; int a = partTrain(T.perm.data(), bg, en, j, l, cL);
    int ta = (nt > 0 && te > tb) ? partTest(T.tperm.data(), tb, te, j, l) : 0;
    int A = T.alloc(), B = T.alloc();
    Node& e = T.nd[k];
    e.var = j; e.cut = l; e.left = A; e.right = B;
    Node& x = T.nd[A]; Node& y = T.nd[B];
    x.parent = y.parent = k; x.depth = y.depth = e.depth + 1; x.nV = nVL; y.nV = nVR;
    x.begin = bg; x.end = bg + a; y.begin = bg + a; y.end = en;
    x.tbegin = tb; x.tend = tb + ta; y.tbegin = tb + ta; y.tend = te;
    x.cnt = cL; y.cnt = e.cnt - cL;
    x.mu = y.mu = e.mu; x.muR = y.muR = e.muR;
    T.K += 1;
  }
  // make the two leaf children of k reflect a common value in r (the larger
  // child's), so that k can be collapsed; returns that value
  double equalizeChildren(Tree& T, int k) {
    Node& e = T.nd[k];
    Node& a = T.nd[e.left]; Node& b = T.nd[e.right];
    if (a.muR == b.muR) return a.muR;
    Node& big = (a.len() >= b.len()) ? a : b; Node& sm = (a.len() >= b.len()) ? b : a;
    segAdd(T.perm.data(), sm.begin, sm.end, R.data(), -(big.muR - sm.muR));
    sm.muR = big.muR;
    return big.muR;
  }
  // collapse internal node k with two leaf children (segments are already nested)
  void collapseNode(Tree& T, int k) {
    Node& e = T.nd[k];
    int a = e.left, b = e.right;
    T.release(a); T.release(b);
    Node& f = T.nd[k];
    f.left = f.right = -1; f.var = f.cut = -1;
    T.K -= 1;
  }
  // route the rows through a structure built by structSplit (parents before
  // children); returns false at the first node with count < n_min (then the
  // tree is not in A_X)
  bool routeTrain(Tree& T) {
    Nodes& nd = T.nd;
    nd[0].begin = 0; nd[0].end = n; nd[0].cnt = W;
    for (int k = 0; k < (int)nd.size(); ++k) {
      if (!nd[k].used || nd[k].left < 0) continue;
      int bg = nd[k].begin, en = nd[k].end;
      double cL; int a = partTrain(T.perm.data(), bg, en, nd[k].var, nd[k].cut, cL);
      Node& x = nd[nd[k].left]; Node& y = nd[nd[k].right];
      x.begin = bg; x.end = bg + a; y.begin = bg + a; y.end = en;
      x.cnt = cL; y.cnt = nd[k].cnt - cL;
      if (x.cnt < D.nmin || y.cnt < D.nmin) return false;
    }
    return true;
  }
  void routeTest(Tree& T) {
    if (nt == 0) return;
    Nodes& nd = T.nd;
    nd[0].tbegin = 0; nd[0].tend = nt;
    for (int k = 0; k < (int)nd.size(); ++k) {
      if (!nd[k].used || nd[k].left < 0) continue;
      int tb = nd[k].tbegin, te = nd[k].tend;
      int a = (te > tb) ? partTest(T.tperm.data(), tb, te, nd[k].var, nd[k].cut) : 0;
      Node& x = nd[nd[k].left]; Node& y = nd[nd[k].right];
      x.tbegin = tb; x.tend = tb + a; y.tbegin = tb + a; y.tend = te;
    }
  }
  // apply mu - muR of every leaf of T to r (largest changed leaf through Doff)
  void flushTree(Tree& T) {
    Nodes& nd = T.nd;
    if (T.isStump()) { Doff += nd[0].mu - nd[0].muR; nd[0].muR = nd[0].mu; T.dirty = false; return; }
    long lenAll = 0, lenNZ = 0; int kb = -1, lb = -1;
    for (int k = 0; k < (int)nd.size(); ++k) {
      const Node& e = nd[k];
      if (!e.used || e.left >= 0) continue;
      lenAll += e.len();
      if (e.mu != e.muR) { lenNZ += e.len(); if (e.len() > lb) { lb = e.len(); kb = k; } }
    }
    if (kb >= 0) {
      double c = 0;
      if (lenAll - lb < lenNZ) { c = nd[kb].mu - nd[kb].muR; Doff += c; }
      double* r = R.data(); const int* pm = T.perm.data();
      for (int k = 0; k < (int)nd.size(); ++k) {
        Node& e = nd[k];
        if (!e.used || e.left >= 0) continue;
        double d = (e.mu - e.muR) - c;
        if (d != 0.0) { segAdd(pm, e.begin, e.end, r, -d); cnt[C_ROWS_APPLY] += e.end - e.begin; }
        e.muR = e.mu;
      }
    }
    T.dirty = false;
  }
  void markDirty(Tree& T) {
    if (T.isStump()) { flushTree(T); return; }
    if (!T.dirty) { T.dirty = true; dirtyList.push_back(&T); }
  }
  void flushDirty() {
    for (Tree* t : dirtyList) if (t->dirty) flushTree(*t);
    dirtyList.clear();
  }
  // node .s = sum of w R over each leaf in L (true residual); every tree must be
  // clean.  The largest leaf is obtained from SigmaR.
  void trueSums(Tree& T, const std::vector<int>& L) {
    Nodes& nd = T.nd;
    if (L.size() == 1) { nd[L[0]].s = SigmaR; return; }
    int kb = L[0];
    for (int k : L) if (nd[k].len() > nd[kb].len()) kb = k;
    double tot = 0;
    for (int k : L) {
      if (k == kb) continue;
      double s = segRawD(T, k) - nd[k].cnt * Doff;
      nd[k].s = s; tot += s;
    }
    nd[kb].s = SigmaR - tot;
  }

  // ---- initialisation ------------------------------------------------------
  void init(const double* Yc, int Minit, double s2) {
    for (int i = 0; i < n; ++i) { R[i] = Yc[i]; Ycls[i] = Yc[i]; }
    Doff = 0; sigma2 = s2; sTrue = s2; betaT = 1.0; likOffBase = P.likOff; mu0 = 0;
    for (Tree* t : ens) putTree(t);
    ens.clear(); dirtyList.clear();
    for (int m = 0; m < Minit; ++m) ens.push_back(getTree());
    Sfresh = false; qsValid = false;
    recomputeSigmaR(); recomputeTotals();
  }
  // add a tree whose leaves carry mu (muR = 0) to the state (test hooks)
  void addTreeInit(Tree* t) {
    for (Node& e : t->nd) if (e.used) e.muR = 0.0;
    flushTree(*t); ens.push_back(t);
    foldD(); recomputeTotals(); Sfresh = false; qsValid = false;
  }
  void recomputeTotals() {
    Smu = 0; Nleaf = 0;
    for (Tree* t : ens) { Smu += t->sumMu2(); Nleaf += t->K; }
  }
  void recomputeSigmaR() {
    double s = 0;
    if (D.weighted) for (int i = 0; i < n; ++i) s += D.w[i] * (R[i] - Doff);
    else for (int i = 0; i < n; ++i) s += R[i] - Doff;
    SigmaR = s;
  }
  void foldD() {
    double c = Doff, s = 0; double* r = R.data();
    if (D.weighted) for (int i = 0; i < n; ++i) { r[i] -= c; s += D.w[i] * r[i]; }
    else for (int i = 0; i < n; ++i) { r[i] -= c; s += r[i]; }
    Doff = 0; SigmaR = s;
  }

  // ---- per-bin residual sums and the q_S cache [App. C] -----------
  void rebuildS() {
    foldD();
    std::fill(S.begin(), S.end(), 0.0);
    const double* r = R.data();
    for (int j = 0; j < p; ++j) {
      double* Sj = S.data() + D.binOff[j];
      if (D.wide) { const uint16_t* c = colT<uint16_t>(D, j);
        if (D.weighted) for (int i = 0; i < n; ++i) Sj[c[i]] += D.w[i] * r[i]; else for (int i = 0; i < n; ++i) Sj[c[i]] += r[i];
      } else { const uint8_t* c = colT<uint8_t>(D, j);
        if (D.weighted) for (int i = 0; i < n; ++i) Sj[c[i]] += D.w[i] * r[i]; else for (int i = 0; i < n; ++i) Sj[c[i]] += r[i];
      }
    }
    Sfresh = true; qsValid = false;
    cnt[C_SREBUILD] += 1;
  }
  // log xi_jl, log Psi_jl, s^L_jl for every rule; returns log Z_S over R_0
  // [Eq. BirthProposal].  Terms more than 50 below the largest are skipped:
  // exp(-50) is far below the rounding unit of a sum >= 1, so the double
  // result is unchanged.  If ex != nullptr it receives exp(log xi - max).
  double computeQS(const double* Sarr, double SigR, double t2, double* lPsi, double* sLo, double* lXi,
                   double* ex = nullptr) {
    if (!D.haveR0()) return NEG_INF;
    const double logV0 = std::log((double)D.V0.size());
    // log Psi_jl = A(n^L) + A(n^R) + B(n^L)(s^L)^2 + B(n^R)(s^R)^2 with the
    // count-memoised A, B of lpsi at (tau2, sigma2)
    PsiMemo* q = P.likOff ? nullptr : &memoFor(t2);
    double mx = NEG_INF;
    for (int j : D.V0) {
      const int off = D.binOff[j]; const double lC = std::log((double)D.C[j]), base = -logV0 - lC;
      double sL = 0;
      for (int l = 1; l <= D.C[j]; ++l) {
        sL += Sarr[off + l - 1];
        int r = D.ruleIndex(j, l);
        sLo[r] = sL;
        if (!D.valid[r]) { lXi[r] = NEG_INF; lPsi[r] = 0; continue; }
        const double nL = D.ruleNL[r];
        const double lp = q ? lpsiQ(*q, nL, sL) + lpsiQ(*q, W - nL, SigR - sL) : 0.0;
        const double lx = lp + base;                                // = log Psi_jl - log|V0| - log C_j
        lXi[r] = lx; lPsi[r] = lp;
        if (lx > mx) mx = lx;
      }
    }
    double z = 0, thr = mx - 50.0;
    for (int r = 0; r < D.nrules; ++r) {
      double e = (D.valid[r] && lXi[r] > thr) ? std::exp(lXi[r] - mx) : 0.0;
      z += e; if (ex) ex[r] = e;
    }
    return mx + std::log(z);
  }
  void ensureQS(int M) {
    if (!Sfresh) rebuildS();
    if (!qsValid || qsM != M) {
      qsLogZ = computeQS(S.data(), SigmaR, tau2(M + 1), qsLogPsi.data(), qsSL.data(), qsLogXi.data(), qsCum.data());
      qsValid = true; qsM = M; qsCumValid = false;
    }
  }
  // draw a rule from q_S: qsCum holds exp(log xi - max) from computeQS and is
  // turned into cumulative sums on first use
  int sampleQS() {
    if (!qsCumValid) {
      double c = 0;
      for (int r = 0; r < D.nrules; ++r) { c += qsCum[r]; qsCum[r] = c; }
      qsCumValid = true;
    }
    double u = unif() * qsCum[D.nrules - 1];
    int r = (int)(std::upper_bound(qsCum.begin(), qsCum.end(), u) - qsCum.begin());
    r = std::min(r, D.nrules - 1);
    while (!D.valid[r] && r > 0) --r;          // guard against u on a flat step
    return r;
  }
  // S_jb += sign * binned g(X; T_(j0,l0), (muL, muR)), via the table
  void addSingleToS(double* Sarr, int rule, double muL, double muR, double sign) {
    const int* row = D.table.data() + (size_t)rule * D.nbins;
    for (int b = 0; b < D.nbins; ++b) Sarr[b] += sign * (muL * row[b] + muR * (D.Njb[b] - row[b]));
  }

  // ---- prior draws [App. C, LazyPriorTree] -------------------------
  void branch(Tree& T, int k) {
    if (T.nd[k].nV > 0 && unif() < Psplit(T.nd[k].depth)) splitAndRecurse(T, k);
  }
  void splitAndRecurse(Tree& T, int k) {
    int j, l; drawRule(T.nd, k, j, l);
    structSplit(T.nd, D, k, j, l); T.K += 1;
    int a = T.nd[k].left, b = T.nd[k].right;
    branch(T, a); branch(T, b);
  }
  // (L1)-(L3): returns the kind; SINGLE sets `rule`; DEEP leaves the structure
  // (no segments) in T
  int lazyPriorTree(int& rule, Tree& T) {
    rule = -1;
    if (!D.haveV0() || unif() < 1.0 - P.alpha) return STUMP;
    int nV0 = (int)D.V0.size();
    int j = D.V0[unifInt(nV0)];
    int l = 1 + unifInt(D.C[j]);
    rule = D.ruleIndex(j, l);
    const double P1 = Psplit(1);
    bool gl = (l >= 2) || (nV0 >= 2), gr = (l <= D.C[j] - 1) || (nV0 >= 2);
    bool sL = gl && (unif() < P1);
    bool sR = gr && (unif() < P1);
    if (!sL && !sR) return SINGLE;
    T.resetStump(n, nt, W, nV0);
    structSplit(T.nd, D, 0, j, l); T.K = 2;
    int a = T.nd[0].left, b = T.nd[0].right;
    if (sL) splitAndRecurse(T, a);
    if (sR) splitAndRecurse(T, b);
    return DEEP;
  }
  // single-split tree with root rule r (training segments only)
  void buildSingle(Tree& T, int r) {
    T.resetStump(n, nt, W, (int)D.V0.size());
    structSplit(T.nd, D, 0, D.ruleJ[r], D.ruleL[r]); T.K = 2;
    routeTrain(T);
  }
  // GeomCount [App. C]: number of pi^R draws up to the first one in A_X
  long geomCount() {
    cnt[C_GEOM_CALLS] += 1;
    if (D.Z1) return 1;
    long g = 0;
    for (;;) {
      ++g; cnt[C_GEOM_DRAWS] += 1;
      int rule; int kind = lazyPriorTree(rule, *scratchG);
      if (kind == STUMP) return g;
      if (kind == SINGLE) { if (D.valid[rule]) return g; continue; }
      if (routeTrain(*scratchG)) return g;
    }
  }
  void insertU(Tree* t, int u) {        // ins_u
    int M = (int)ens.size();
    if (u == M) ens.push_back(t);
    else { ens.push_back(ens[u]); ens[u] = t; }
  }
  Tree* deleteU(int u) {                // del_u
    Tree* t = ens[u];
    if (u == (int)ens.size() - 1) ens.pop_back();
    else { ens[u] = ens.back(); ens.pop_back(); }
    return t;
  }
  // remove the contribution of T from r (T leaves the ensemble)
  void removeFromR(Tree& T) {
    for (Node& e : T.nd) if (e.used && e.left < 0) e.mu = 0.0;
    flushTree(T);
  }

  // ---- step (i): backfitting [App. C] ------
  // lists of T: leaves (leafBuf), growable leaves L_g(T) (LgBuf), N(T) (NBuf); O(K)
  void collectLists(const Tree& T) {
    collectLeaves(T.nd, leafBuf);
    LgBuf.clear(); for (int k : leafBuf) if (T.nd[k].nV > 0) LgBuf.push_back(k);
    collectN(T.nd, NBuf);
  }
  // R_m-sums of every leaf (node .s; the largest from SigmaR); all trees clean
  void allSums(Tree& T) {
    trueSums(T, leafBuf);
    for (int k : leafBuf) { Node& e = T.nd[k]; e.s += e.cnt * e.mu; }
  }
  // unfused order: lists and all leaf sums first; returns sum of mu^2 of T
  double prepareVisit(Tree& T) {
    collectLists(T);
    allSums(T);
    double oldS2 = 0;
    for (int k : leafBuf) oldS2 += T.nd[k].mu * T.nd[k].mu;
    return oldS2;
  }
  // fused order, step (1): R_m-sums of the leaves outside
  // D_eta = {d1, d2} (-1: none), skipping the largest of them, k° (kCirc; -1
  // when every leaf lies in D_eta, so that n_k° := 0).  completeKcirc() forms
  // s_k° = SigmaR + sum_k n_k muR_k - (all other leaf sums) once the structure
  // pass has formed the current sums of D_eta.
  int kCirc = -1;
  void sumsOutside(Tree& T, int d1, int d2) {
    Nodes& nd = T.nd; kCirc = -1;
    for (int k : leafBuf) { if (k == d1 || k == d2) continue; if (kCirc < 0 || nd[k].len() > nd[kCirc].len()) kCirc = k; }
    for (int k : leafBuf) {
      if (k == d1 || k == d2 || k == kCirc) continue;
      nd[k].s = segRawD(T, k) - nd[k].cnt * Doff + nd[k].cnt * nd[k].muR;
    }
  }
  void completeKcirc(Tree& T) {
    if (kCirc < 0) return;
    Nodes& nd = T.nd; double tot = SigmaR;
    for (int k : leafBuf) { tot += nd[k].cnt * nd[k].muR; if (k != kCirc) tot -= nd[k].s; }
    nd[kCirc].s = tot;
  }
  // child statistics of a grow of leaf eta by (j,l): left count cL and left
  // R_m-sum sL.  With fusedTot the same pass also forms the current R_m-sum of
  // eta (item 5 step (2): "the total over the segment for a grow").
  void growStats(Tree& T, int eta, int j, int l, bool fusedTot, double& cL, double& sL) {
    Node& e = T.nd[eta];
    double rawL, rawT;
    if (fusedTot) {
      if (eta == 0) rootStatsTD(j, l, cL, rawL, rawT);        // stump: all rows, in row order
      else splitStatsTD(T.perm.data(), e.begin, e.end, j, l, cL, rawL, rawT);
      e.s = rawT - e.cnt * Doff + e.cnt * e.muR;
    } else {
      if (eta == 0) rootStatsD(j, l, cL, rawL);
      else splitStatsD(T.perm.data(), e.begin, e.end, j, l, cL, rawL);
    }
    sL = rawL - cL * Doff + cL * e.muR;
  }
  // log A_G of Eq. AccGrow from the child statistics; NEG_INF if a child
  // would hold fewer than n_min observations (T' not in A_X)
  double growLogAstats(const Tree& T, int eta, int j, int l, double t2, double cL, double sL, double& sR) {
    const Node& e = T.nd[eta];
    double cR = e.cnt - cL;
    sR = e.s - sL;
    if (cL < D.nmin || cR < D.nmin) return NEG_INF;
    int nVL, nVR; childNV(T.nd, D, eta, j, l, nVL, nVR);
    int d = e.depth; double Pc = Psplit(d + 1);
    bool parentInN = false;
    if (e.parent >= 0) { const Node& pa = T.nd[e.parent]; int sib = (pa.left == eta) ? pa.right : pa.left; parentInN = T.nd[sib].left < 0; }
    int nNp = (int)NBuf.size() + 1 - (parentInN ? 1 : 0);
    double rhoGT = T.isStump() ? 1.0 : P.rhoG;
    return logP(d) - log1mP(d) + std::log1p(-(nVL > 0 ? Pc : 0.0)) + std::log1p(-(nVR > 0 ? Pc : 0.0))
         + lpsi(cL, sL, t2) + lpsi(cR, sR, t2) - lpsi(e.cnt, e.s, t2)
         + std::log(P.rhoP) + std::log((double)LgBuf.size()) - std::log(rhoGT) - std::log((double)nNp);
  }
  // unfused grow ratio (leaf sums already in node .s); used by the test hooks
  double growLogA(Tree& T, int eta, int j, int l, double t2, double& sL, double& sR) {
    double cL; growStats(T, eta, j, l, false, cL, sL);
    return growLogAstats(T, eta, j, l, t2, cL, sL, sR);
  }
  // log A_P of Eq. AccPrune for eta in N(T)
  double pruneLogA(const Tree& T, int eta, double t2) const {
    const Node& e = T.nd[eta];
    const Node& a = T.nd[e.left]; const Node& b = T.nd[e.right];
    int d = e.depth; double Pc = Psplit(d + 1);
    double PL = a.nV > 0 ? Pc : 0.0, PR = b.nV > 0 ? Pc : 0.0;
    int nLgp = (int)LgBuf.size() - (a.nV > 0) - (b.nV > 0) + 1;
    double rhoGTp = (eta == 0) ? 1.0 : P.rhoG;
    return log1mP(d) - logP(d) - std::log1p(-PL) - std::log1p(-PR)
         + lpsi(a.cnt + b.cnt, a.s + b.s, t2) - lpsi(a.cnt, a.s, t2) - lpsi(b.cnt, b.s, t2)
         + std::log(rhoGTp) + std::log((double)NBuf.size()) - std::log(P.rhoP) - std::log((double)nLgp);
  }
  // child statistics of a change at eta in N(T) to (j,l): new-left count cL and
  // R_m-sum sL.  With fusedTot the same pass forms the current R_m-sums of the
  // two children (item 5 step (2): "a second accumulator split by the current rule").
  void changeStats(Tree& T, int eta, int j, int l, bool fusedTot, double& cL, double& sL) {
    Node& e = T.nd[eta];
    Node& a = T.nd[e.left]; Node& b = T.nd[e.right];
    if (eta == 0) {                                        // single-split tree: all rows, in row order
      double raw, cLa;
      if (fusedTot) {
        double sOL, sT; rootChangeStatsTD(j, l, e.var, e.cut, cL, raw, cLa, sOL, sT);
        a.s = sOL - a.cnt * Doff + a.cnt * a.muR; b.s = (sT - sOL) - b.cnt * Doff + b.cnt * b.muR;
      } else rootChangeStatsD(j, l, e.var, e.cut, cL, raw, cLa);
      sL = raw - cL * Doff + cLa * a.muR + (cL - cLa) * b.muR;
    } else {
      double cLa, rLa, cLb, rLb;
      if (fusedTot) {
        double tA, tB;
        splitStatsTD(T.perm.data(), a.begin, a.end, j, l, cLa, rLa, tA);
        splitStatsTD(T.perm.data(), b.begin, b.end, j, l, cLb, rLb, tB);
        a.s = tA - a.cnt * Doff + a.cnt * a.muR; b.s = tB - b.cnt * Doff + b.cnt * b.muR;
      } else {
        splitStatsD(T.perm.data(), a.begin, a.end, j, l, cLa, rLa);
        splitStatsD(T.perm.data(), b.begin, b.end, j, l, cLb, rLb);
      }
      cL = cLa + cLb;
      sL = (rLa - cLa * Doff + cLa * a.muR) + (rLb - cLb * Doff + cLb * b.muR);
    }
  }
  // log A_C of Eq. AccChange from the child statistics; NEG_INF if invalid
  double changeLogAstats(const Tree& T, int eta, int j, int l, double t2, double cL, double sL, double& sR,
                         int& nVL, int& nVR) {
    const Node& e = T.nd[eta];
    const Node& a = T.nd[e.left]; const Node& b = T.nd[e.right];
    double cR = e.cnt - cL;
    sR = (a.s + b.s) - sL;
    if (cL < D.nmin || cR < D.nmin) return NEG_INF;
    childNV(T.nd, D, eta, j, l, nVL, nVR);
    double Pc = Psplit(e.depth + 1);
    return std::log1p(-(nVL > 0 ? Pc : 0.0)) + std::log1p(-(nVR > 0 ? Pc : 0.0))
         - std::log1p(-(a.nV > 0 ? Pc : 0.0)) - std::log1p(-(b.nV > 0 ? Pc : 0.0))
         + lpsi(cL, sL, t2) + lpsi(cR, sR, t2) - lpsi(a.cnt, a.s, t2) - lpsi(b.cnt, b.s, t2);
  }
  double changeLogA(Tree& T, int eta, int j, int l, double t2, double& cLo, double& sL, double& sR,
                    int& nVL, int& nVR) {
    changeStats(T, eta, j, l, false, cLo, sL);
    return changeLogAstats(T, eta, j, l, t2, cLo, sL, sR, nVL, nVR);
  }
  // re-partition the segment of eta in N(T) by (j,l) after an accepted change
  // or redraw; the children get R_m-sums (sL, sR) and a common reflected value
  void applyRule(Tree& T, int eta, int j, int l, int nVL, int nVR, double sL, double sR) {
    double v = equalizeChildren(T, eta);
    int A = T.nd[eta].left, B = T.nd[eta].right;
    int bg = T.nd[eta].begin, en = T.nd[eta].end, tb = T.nd[eta].tbegin, te = T.nd[eta].tend;
    double cl; int na = partTrain(T.perm.data(), bg, en, j, l, cl);
    int ta = (nt > 0 && te > tb) ? partTest(T.tperm.data(), tb, te, j, l) : 0;
    T.nd[eta].var = j; T.nd[eta].cut = l;
    Node& x = T.nd[A]; Node& y = T.nd[B];
    x.begin = bg; x.end = bg + na; y.begin = bg + na; y.end = en;
    x.tbegin = tb; x.tend = tb + ta; y.tbegin = tb + ta; y.tend = te;
    x.cnt = cl; y.cnt = T.nd[eta].cnt - cl; x.nV = nVL; y.nV = nVR;
    x.s = sL; y.s = sR; x.mu = y.mu = x.muR = y.muR = v;
  }
  // Cut-point redraw [App. C, Eq. CutGibbs]: eta in N(T) keeps its variable j,
  // l' is drawn from w_eta(l') / W_eta over C_j(eta) = {lo+1, ..., hi-1}.  One
  // pass over the observations of eta forms per-bin counts c_b and R_m-sums
  // t_b for b = lo..hi-1; cumulative sums give (n_L, s_L)(l') for every l'.
  // At the root of a single-split tree the counts are the root counts N_jb and
  // the pass reads the rows in storage order.  With fusedTot the same pass
  // forms the current sums of the two children and completes s_k°.
  // Always accepted; l' = l is a self-transition.  qLogW (if non-null)
  // receives log w_eta(l') (NEG_INF where zero) for the redraw tests.
  std::vector<double> qCb, qSb, qW;
  void cutRedraw(Tree& T, int eta, double t2, bool fusedTot, std::vector<double>* qLogW = nullptr) {
    cnt[C_REDRAW_P] += 1;
    const int j = T.nd[eta].var, l0 = T.nd[eta].cut, A = T.nd[eta].left, B = T.nd[eta].right;
    int lo, hi; rangeOf(T.nd, eta, j, D.C[j], lo, hi);
    const int nb = hi - lo, nc = nb - 1;       // bins lo..hi-1; cut-points lo+1..hi-1
    if (nc <= 1 && !fusedTot && !qLogW) return;   // C_j(eta) = {l}: the draw is deterministic
    qCb.assign(nb, 0.0); qSb.assign(nb, 0.0);
    double* qc = qCb.data(); double* qs = qSb.data();
    if (eta == 0) {
      rootBinAccD(j, qs);                        // lo = 0: qs indexed by the bin itself
      const double* Nj = D.Njb.data() + D.binOff[j];
      for (int b = 0; b < nb; ++b) qc[b] = Nj[b];
    } else {
      const Node& e = T.nd[eta];
      binAccD(T.perm.data(), e.begin, e.end, j, lo, qc, qs);
    }
    const double addL = T.nd[A].muR - Doff, addR = T.nd[B].muR - Doff;
    double sA = 0, sB = 0;
    for (int b = 0; b < nb; ++b) {
      bool left = (lo + b) < l0;
      qs[b] += qc[b] * (left ? addL : addR);     // t_b: R_m-sum of bin b
      if (left) sA += qs[b]; else sB += qs[b];
    }
    if (fusedTot) { T.nd[A].s = sA; T.nd[B].s = sB; completeKcirc(T); }
    if (nc <= 1 && !qLogW) return;
    const Node& e = T.nd[eta];
    const double tot = e.cnt, S = sA + sB;
    const double l1mPc = std::log1p(-Psplit(e.depth + 1));
    const int v = e.nV;
    qW.resize(nc);
    PsiMemo* pq = P.likOff ? nullptr : &memoFor(t2);
    double cL = 0, sL = 0, mx = NEG_INF, lp2 = 0; bool have = false; int npos = 0;
    for (int k = 0; k < nc; ++k) {
      const int lp = lo + 1 + k;
      const double cb = qc[lp - 1 - lo];
      cL += cb; sL += qs[lp - 1 - lo];
      const double cR = tot - cL;
      if (cL < D.nmin || cR < D.nmin) { qW[k] = NEG_INF; continue; }
      // consecutive l' separated only by empty bins give the same partition:
      // Psi is evaluated once per distinct partition
      if (!have || cb != 0.0) {
        lp2 = P.likOff ? 0.0 : lpsiQ(*pq, cL, sL) + lpsiQ(*pq, cR, S - sL); have = true;
      }
      // (1 - P_L(l'))(1 - P_R(l')): a child is growable iff |V(eta)| >= 2 or its range in j is >= 2
      const double lw = lp2 + ((v >= 2 || lp - lo >= 2) ? l1mPc : 0.0) + ((v >= 2 || hi - lp >= 2) ? l1mPc : 0.0);
      qW[k] = lw; ++npos;
      if (lw > mx) mx = lw;
    }
    if (qLogW) *qLogW = qW;
    if (npos <= 1) return;                       // only the current l is in the support
    double Z = 0;
    for (int k = 0; k < nc; ++k) { if (qW[k] == NEG_INF) qW[k] = 0.0; else { qW[k] = std::exp(qW[k] - mx); Z += qW[k]; } }
    double u = unif() * Z; int kk = -1;          // inverse CDF
    for (int k = 0; k < nc; ++k) { if (qW[k] <= 0.0) continue; kk = k; u -= qW[k]; if (u < 0.0) break; }
    const int ln = lo + 1 + kk;
    if (ln == l0) return;
    cnt[C_REDRAW_MOVED] += 1;
    double sLn = 0; for (int b = 0; b < ln - lo; ++b) sLn += qs[b];
    const int nVL = v - 1 + ((ln - lo - 1) >= 1 ? 1 : 0), nVR = v - 1 + ((hi - ln - 1) >= 1 ? 1 : 0);
    applyRule(T, eta, j, ln, nVL, nVR, sLn, S - sLn);
  }
  // ---- internal cut-point redraw (Appendix C) ------------------------------------------------------------------------
  // eta is uniform on the internal nodes of T.  eta keeps its variable j, every other rule of T is kept, and l' is
  // drawn from p(l') propto pi^R(T^(l')) 1{T^(l') in A_X} prod_{leaves k} Psi(n_k(l'), s_k(l'); tau2, sigma2)
  // over C_j(eta) = {lo+1, ..., hi-1} (leaves of T integrated; R_m sums).  pi^R(T^(l')) > 0 iff every j-rule of
  // the left subtree has its cut below l' and every j-rule of the right subtree above l'; A_X needs every leaf to
  // keep >= n_min.  Gibbs step on T_m given (T_-m, sigma^2, G): under Eq. ExtendedTarget G_m is independent of T_m.
  // Must be followed by the leaf draw of the visit.  Needs R_m(c) = r_c - Doff + muR(leaf(c)) on the rows of T and
  // the R_m sums of the leaves outside the subtree in node .s (true after the structure steps of a visit).
  // forceEta >= 0 and lwOut (test hooks) fix eta and return the candidate log weights without moving.
  // Cost: one pass over the rows of eta (bin in j, R_m value, the leaf reached in each subtree), a counting sort by
  // bin, then a sweep over l' that moves the rows of one bin at a time and re-evaluates Psi only at the leaves they
  // touch.  Only nodes whose j-range is bounded by the cut of eta ("tied" nodes) carry l'-dependent prior factors.
  std::vector<int> irInt, irLoc, irBin, irLL, irLR, irCntB, irPos, irLeaves, irStamp, irTouch;
  std::vector<int> irSub, irTiedK, irTiedSide, irTiedB, irTiedBase;
  std::vector<double> irRm, irWt, irN, irS, irLp, irLw, irSW, irSRm;
  std::vector<int> irSLL, irSLR;
  int irClock = 0, irNL = 0;               // irNL: leaves of the left subtree (local indices 0..irNL-1)
  template <class B>
  void irCollect(const Tree& T, int eta, int j) {
    const Nodes& nd = T.nd; const B* cj = colT<B>(D, j);
    const int A = nd[eta].left, Bn = nd[eta].right; int t = 0;
    // a row of a left-subtree leaf already knows its left leaf and is routed through the right subtree only
    // (and vice versa); irLeaves lists the left subtree first
    for (int k : irLeaves) {
      const Node& e = nd[k]; const double add = e.muR - Doff; const bool inL = irLoc[k] < irNL;
      const int root = inL ? Bn : A;
      for (int q = e.begin; q < e.end; ++q, ++t) {
        const int c = T.perm[q]; const double w = D.weighted ? D.w[c] : 1.0;
        irBin[t] = (int)cj[c]; irWt[t] = w; irRm[t] = w * (R[c] + add);
        int a = root; while (nd[a].left >= 0) a = ((int)colT<B>(D, nd[a].var)[c] < nd[a].cut) ? nd[a].left : nd[a].right;
        if (inL) { irLL[t] = irLoc[k]; irLR[t] = irLoc[a]; } else { irLL[t] = irLoc[a]; irLR[t] = irLoc[k]; }
      }
    }
  }
  // l'-dependent part of log pi^R(T^(l')): tied node of the left subtree has j-range (bound, l'), of the right
  // subtree (l', bound); |V| = base + 1{range holds a cut-point}
  double irLogPrior(const Nodes& nd, int j, int lp) const {
    double out = 0;
    for (size_t i = 0; i < irTiedK.size(); ++i) {
      const Node& e = nd[irTiedK[i]];
      const int w = irTiedSide[i] == 0 ? lp - irTiedB[i] - 1 : irTiedB[i] - lp - 1;   // cut-points in the j-range
      const int v = irTiedBase[i] + (w >= 1);
      if (e.left < 0) { if (v > 0) out += log1mP(e.depth); continue; }
      out -= std::log((double)v);
      if (e.var == j) out -= std::log((double)w);
    }
    return out;
  }
  void internalRedraw(Tree& T, double t2, int forceEta = -1, std::vector<double>* lwOut = nullptr, int* loOut = nullptr) {
    Nodes& nd = T.nd;
    int eta = forceEta;
    if (eta < 0) {
      irInt.clear(); for (int k = 0; k < (int)nd.size(); ++k) if (nd[k].used && nd[k].left >= 0) irInt.push_back(k);
      if (irInt.empty()) return;
      eta = irInt[unifInt((int)irInt.size())];
    }
    cnt[C_IR_P] += 1;
    const int j = nd[eta].var, l0 = nd[eta].cut;
    int lo, hi; rangeOf(nd, eta, j, D.C[j], lo, hi);
    // subtree below eta (preorder); leaves get local indices; tied nodes and the support bounds of l'
    irSub.clear(); irLeaves.clear(); irTiedK.clear(); irTiedSide.clear(); irTiedB.clear(); irTiedBase.clear();
    if ((int)irLoc.size() < (int)nd.size()) irLoc.resize(nd.size());
    int maxL = lo, minR = hi; irNL = 0;
    { struct Fr { int k, side; bool tied; int bound; };     // bound: the other end of the j-range of a tied node
      static thread_local std::vector<Fr> stk; stk.clear();
      stk.push_back({nd[eta].right, 1, true, hi}); stk.push_back({nd[eta].left, 0, true, lo});
      while (!stk.empty()) {
        Fr f = stk.back(); stk.pop_back(); const Node& e = nd[f.k];
        irSub.push_back(f.k);
        if (f.tied) {
          const int wOld = f.side == 0 ? l0 - f.bound - 1 : f.bound - l0 - 1;
          irTiedK.push_back(f.k); irTiedSide.push_back(f.side); irTiedB.push_back(f.bound); irTiedBase.push_back(e.nV - (wOld >= 1));
        }
        if (e.left < 0) { irLoc[f.k] = (int)irLeaves.size(); irLeaves.push_back(f.k); if (f.side == 0) irNL = (int)irLeaves.size(); continue; }
        if (e.var == j) {
          if (f.side == 0) maxL = std::max(maxL, e.cut); else minR = std::min(minR, e.cut);
          // left subtree: the left child's upper bound becomes e.cut (untied), the right child stays tied
          // with lower bound e.cut; mirror image in the right subtree
          if (f.side == 0) { stk.push_back({e.right, 0, f.tied, e.cut}); stk.push_back({e.left, 0, false, 0}); }
          else { stk.push_back({e.right, 1, false, 0}); stk.push_back({e.left, 1, f.tied, e.cut}); }
        } else { stk.push_back({e.right, f.side, f.tied, f.bound}); stk.push_back({e.left, f.side, f.tied, f.bound}); }
      } }
    const int lmin = maxL + 1, lmax = minR - 1;          // the support of pi^R(T^(l')) in l'
    if (loOut) *loOut = lmin;
    if (lmin >= lmax && !lwOut) return;                  // only l' = l0
    const Node& E = nd[eta];
    const int nr = E.end - E.begin;
    cnt[C_ROWS_IR] += nr;
    irBin.resize(nr); irLL.resize(nr); irLR.resize(nr); irRm.resize(nr); irWt.resize(nr);
    if (D.wide) irCollect<uint16_t>(T, eta, j); else irCollect<uint8_t>(T, eta, j);
    // counting sort by bin (bins lo..hi-1)
    const int nb = hi - lo;
    irCntB.assign(nb + 1, 0);
    for (int t = 0; t < nr; ++t) irCntB[irBin[t] - lo + 1] += 1;
    for (int b = 0; b < nb; ++b) irCntB[b + 1] += irCntB[b];
    // rows stored in bin order (sorted copies, so that the sweep over l' reads them sequentially)
    irPos.assign(irCntB.begin(), irCntB.end() - 1);
    irSLL.resize(nr); irSLR.resize(nr); irSW.resize(nr); irSRm.resize(nr);
    for (int t = 0; t < nr; ++t) { const int q = irPos[irBin[t] - lo]++; irSLL[q] = irLL[t]; irSLR[q] = irLR[t]; irSW[q] = irWt[t]; irSRm[q] = irRm[t]; }
    const int K = (int)irLeaves.size();
    irN.assign(K, 0.0); irS.assign(K, 0.0); irLp.assign(K, 0.0);
    if ((int)irStamp.size() < K) irStamp.assign(K, 0);
    for (int t = 0; t < nr; ++t) { const int k = (irBin[t] < lmin) ? irLL[t] : irLR[t]; irN[k] += irWt[t]; irS[k] += irRm[t]; }
    PsiMemo* pq = P.likOff ? nullptr : &memoFor(t2);
    int nbad = 0; double lik = 0;
    for (int k = 0; k < K; ++k) { if (irN[k] < D.nmin) ++nbad; if (pq) { irLp[k] = lpsiQ(*pq, irN[k], irS[k]); lik += irLp[k]; } }
    const int nc = std::max(0, lmax - lmin + 1);
    irLw.assign(nc, NEG_INF);
    double mx = NEG_INF; int npos = 0;
    for (int i = 0; i < nc; ++i) {
      const int lp = lmin + i;
      if (i > 0) {                                       // rows of bin lp - 1 move to the left subtree
        const int q0 = irCntB[lp - 1 - lo], q1 = irCntB[lp - lo];
        if (q1 > q0) {
          ++irClock; irTouch.clear();
          for (int q = q0; q < q1; ++q) {
            const int a = irSLR[q], b = irSLL[q]; const double w = irSW[q], rm = irSRm[q];
            irN[a] -= w; irS[a] -= rm; irN[b] += w; irS[b] += rm;
            if (irStamp[a] != irClock) { irStamp[a] = irClock; irTouch.push_back(a); }
            if (irStamp[b] != irClock) { irStamp[b] = irClock; irTouch.push_back(b); }
          }
          for (int k : irTouch) {
            nbad -= (irLp[k] == NEG_INF);
            if (irN[k] < D.nmin) { lik -= (irLp[k] == NEG_INF ? 0.0 : irLp[k]); irLp[k] = NEG_INF; ++nbad; continue; }
            const double nl = pq ? lpsiQ(*pq, irN[k], irS[k]) : 0.0;
            lik += nl - (irLp[k] == NEG_INF ? 0.0 : irLp[k]); irLp[k] = nl;
          }
        }
      } else {                                           // mark the initially invalid leaves
        for (int k = 0; k < K; ++k) if (irN[k] < D.nmin) { lik -= irLp[k]; irLp[k] = NEG_INF; }
      }
      if (nbad > 0) continue;
      const double lw = lik + irLogPrior(nd, j, lp);
      irLw[i] = lw; ++npos; if (lw > mx) mx = lw;
    }
    if (lwOut) { *lwOut = irLw; return; }
    if (npos <= 1) return;
    double Z = 0;
    for (int i = 0; i < nc; ++i) { if (irLw[i] == NEG_INF) irLw[i] = 0.0; else { irLw[i] = std::exp(irLw[i] - mx); Z += irLw[i]; } }
    double u = unif() * Z; int kk = -1;
    for (int i = 0; i < nc; ++i) { if (irLw[i] <= 0.0) continue; kk = i; u -= irLw[i]; if (u < 0.0) break; }
    const int ln = lmin + kk;
    if (ln == l0) return;
    cnt[C_IR_MOVED] += 1;
    // every leaf of the subtree reflects the common value v of its largest leaf, so rows may change leaves
    int kb = irLeaves[0]; for (int k : irLeaves) if (nd[k].len() > nd[kb].len()) kb = k;
    const double v = nd[kb].muR;
    for (int k : irLeaves) {
      Node& e = nd[k];
      if (e.muR != v) { segAdd(T.perm.data(), e.begin, e.end, R.data(), -(v - e.muR)); cnt[C_ROWS_APPLY] += e.len(); }
      e.muR = e.mu = v;
    }
    nd[eta].cut = ln;
    for (size_t i = 0; i < irTiedK.size(); ++i) {        // new |V| of the tied nodes
      const int w = irTiedSide[i] == 0 ? ln - irTiedB[i] - 1 : irTiedB[i] - ln - 1;
      nd[irTiedK[i]].nV = irTiedBase[i] + (w >= 1);
    }
    // re-partition the training and test segments below eta, parents before children
    auto repart = [&](int k) {
      Node& e = nd[k];
      double cl; int na = partTrain(T.perm.data(), e.begin, e.end, e.var, e.cut, cl);
      int ta = (nt > 0 && e.tend > e.tbegin) ? partTest(T.tperm.data(), e.tbegin, e.tend, e.var, e.cut) : 0;
      Node& x = nd[e.left]; Node& y = nd[e.right];
      x.begin = e.begin; x.end = e.begin + na; y.begin = e.begin + na; y.end = e.end;
      x.tbegin = e.tbegin; x.tend = e.tbegin + ta; y.tbegin = e.tbegin + ta; y.tend = e.tend;
      x.cnt = cl; y.cnt = e.cnt - cl;
    };
    repart(eta);
    for (int k : irSub) if (nd[k].left >= 0) repart(k);
    for (int k : irLeaves) { Node& e = nd[k]; e.s = segRawD(T, k) - e.cnt * Doff + e.cnt * v; }
  }

  // visit tree m: H_T structure steps (grow / prune / change / redraw), leaf
  // draw, residual update.  Keeps N_leaf, S_mu and SigmaR current and leaves
  // the R_m leaf sums in node .s.  With P.fused the first step uses the fused
  // pass of App. C; otherwise every leaf sum is formed first.  Both
  // orders make the same random draws and the same decisions (tested in test-sampler.R).
  void visitTree(int m) {
    Tree& T = *ens[m];
    const int oldK = T.K;
    const int M = (int)ens.size();
    const double t2 = tau2(M);
    double oldS2;
    if (P.fused) { collectLists(T); oldS2 = 0; for (int k : leafBuf) oldS2 += T.nd[k].mu * T.nd[k].mu; }
    else oldS2 = prepareVisit(T);
    for (int h = 0; h < P.HT; ++h) {
      const bool first = P.fused && h == 0;      // leaf sums not formed yet
      if (h > 0) collectLists(T);
      int type;
      if (T.isStump()) type = 0;
      else {
        double u = unif();
        type = (u < P.rhoG) ? 0 : (u < P.rhoG + P.rhoP ? 1 : (u < P.rhoG + P.rhoP + P.rhoC ? 2 : 3));
      }
      if (type == 0) {
        cnt[C_GROW_P] += 1;
        if (LgBuf.empty()) { if (first) allSums(T); continue; }   // self-transition
        int eta = LgBuf[unifInt((int)LgBuf.size())];
        int j, l; drawRule(T.nd, eta, j, l);
        if (first) sumsOutside(T, eta, -1);
        double cL, sL, sR;
        growStats(T, eta, j, l, first, cL, sL);
        if (first) completeKcirc(T);
        double la = growLogAstats(T, eta, j, l, t2, cL, sL, sR);
        if (la == NEG_INF) cnt[C_GROW_INVALID] += 1;           // T' not in A_X: rejected
        else if (std::log(unif()) < la) {
          splitLeaf(T, eta, j, l);
          T.nd[T.nd[eta].left].s = sL; T.nd[T.nd[eta].right].s = sR;
          cnt[C_GROW_A] += 1;
        }
      } else if (type == 1) {
        cnt[C_PRUNE_P] += 1;
        int eta = NBuf[unifInt((int)NBuf.size())];
        if (first) { sumsOutside(T, -1, -1); completeKcirc(T); }
        double la = pruneLogA(T, eta, t2);
        if (std::log(unif()) < la) {
          double s = T.nd[T.nd[eta].left].s + T.nd[T.nd[eta].right].s;
          double v = equalizeChildren(T, eta);
          collapseNode(T, eta);
          T.nd[eta].s = s; T.nd[eta].muR = v; T.nd[eta].mu = v;
          cnt[C_PRUNE_A] += 1;
        }
      } else if (type == 2) {
        cnt[C_CHANGE_P] += 1;
        int eta = NBuf[unifInt((int)NBuf.size())];
        int j, l; drawRule(T.nd, eta, j, l);
        if (j == T.nd[eta].var && l == T.nd[eta].cut) {
          if (first) allSums(T);
          cnt[C_CHANGE_A] += 1;                                // self-transition
        } else {
          if (first) sumsOutside(T, T.nd[eta].left, T.nd[eta].right);
          double cL, sL, sR; int nVL, nVR;
          changeStats(T, eta, j, l, first, cL, sL);
          if (first) completeKcirc(T);
          double la = changeLogAstats(T, eta, j, l, t2, cL, sL, sR, nVL, nVR);
          if (la == NEG_INF) cnt[C_CHANGE_INVALID] += 1;
          else if (std::log(unif()) < la) {
            applyRule(T, eta, j, l, nVL, nVR, sL, sR);
            cnt[C_CHANGE_A] += 1;
          }
        }
      } else {
        int eta = NBuf[unifInt((int)NBuf.size())];
        if (first) sumsOutside(T, T.nd[eta].left, T.nd[eta].right);
        cutRedraw(T, eta, t2, first);
      }
    }
    // internal cut-point redraws; not during the count warm-up.
    // per-sweep rate: floor(r) + Bernoulli(r - floor(r)) redraws with r = H_I_sweep / M, M the current count.
    // The redraw leaves M unchanged and is pi-invariant on every slice {M = m}, so an M-dependent number of
    // applications is pi-invariant
    if (iterCount >= P.warmSweeps) {
      if (P.HIsweep > 0) {
        const double r = P.HIsweep / (double)M; int k = (int)std::floor(r);
        if (unif() < r - k) ++k;
        for (int h = 0; h < k; ++h) internalRedraw(T, t2);
      }
    }
    // leaf draw and residual update
    collectLeaves(T.nd, leafBuf);
    double newS2 = 0, sr = 0;
    for (int k : leafBuf) {
      Node& e = T.nd[k];
      double mu = drawLeaf(e.cnt, e.s, t2);
      e.mu = mu; newS2 += mu * mu; sr += e.s - e.cnt * mu;
    }
    SigmaR = sr;
    flushTree(T);
    Nleaf += T.K - oldK; Smu += newS2 - oldS2;
  }

  // ---- step (i'): in-scan partner-stump moves [App. C] ----------------------
  void loadPartner(int m) {
    pT = ens[m]; collectLeaves(pT->nd, pNode);
    size_t K = pNode.size(); pn.resize(K); ps.resize(K); pmu.resize(K);
    for (size_t k = 0; k < K; ++k) { const Node& e = pT->nd[pNode[k]]; pn[k] = e.cnt; ps[k] = e.s; pmu[k] = e.mu; }
  }
  // log Psi_2(T, T_stump; v, t2, sigma2) by Eq. PsiStump (Lemma PsiStump)
  double logPsiStump(int K, const double* nk, const double* sk, double t2) {
    stV.resize(K); stMh.resize(K);
    double W_ = 0, sm = 0, lp = 0;
    for (int k = 0; k < K; ++k) {
      double nn = P.likOff ? 0.0 : nk[k], s = P.likOff ? 0.0 : sk[k];
      double V = 1.0 / (nn / sigma2 + 1.0 / t2);
      double mh = V * s / sigma2;
      stV[k] = V; stMh[k] = mh; W_ += V / t2; sm += mh;
      lp += lpsi(nn, s, t2);
    }
    double KW = (double)K + 1.0 - W_;
    stG = 1.0 / (t2 * KW); stSum = sm;
    return lp - 0.5 * std::log(KW) + 0.5 * stG * sm * sm;
  }
  // O(K) joint draw of (mu', c) of Lemma PsiStump; returns c
  double drawStumpJoint(int K, double t2, double* out) {
    double z0 = norm_rand(), sg = std::sqrt(stG), tot = 0;
    for (int k = 0; k < K; ++k) {
      double th = stMh[k] + stG * stV[k] * stSum + std::sqrt(stV[k]) * norm_rand() + sg * stV[k] * z0;
      out[k] = th; tot += th;
    }
    double c = tot / (K + 1.0) + std::sqrt(t2 / (K + 1.0)) * norm_rand();
    for (int k = 0; k < K; ++k) out[k] -= c;
    return c;
  }
  // log r^S_M(x, m) of Eq. ScanStumpApp at a state with M trees
  double scanLogR(int M, int K, const double* nk, const double* sk, const double* mu) {
    double t2n = tau2(M + 1), t2 = tau2(M);
    double lp2 = logPsiStump(K, nk, sk, t2n);
    double lp1 = 0, mm2 = 0;
    for (int k = 0; k < K; ++k) { lp1 += lpsi(nk[k], sk[k], t2); mm2 += mu[k] * mu[k]; }
    double lLam = (M == 1) ? 0.0 : logLambda(M, (double)(Nleaf - K), Smu - mm2);
    return logBBratio(M) + lLam + logPiCirc() + lp2 - lp1;
  }
  // (S1)-(S3)
  void scanBirth(int m) {
    int M = (int)ens.size();
    if (M >= P.Mmax) { cnt[C_S_NULL] += 1; rbRec(RB_SCAN, M, true, 0.0); return; }
    cnt[C_SB_P] += 1;
    int K = (int)pNode.size();
    double lr = scanLogR(M, K, pn.data(), ps.data(), pmu.data());
    rbRec(RB_SCAN, M, true, std::min(1.0, std::exp(lr)));
    if (!(std::log(unif()) < lr)) return;
    cnt[C_SB_A] += 1;
    newMu.resize(K);
    double c = drawStumpJoint(K, tau2(M + 1), newMu.data());
    double dS = 0, sr = 0;
    for (int k = 0; k < K; ++k) {
      double mo = pmu[k], mn = newMu[k];
      pT->nd[pNode[k]].mu = mn; pmu[k] = mn;
      dS += mn * mn - mo * mo; sr += ps[k] - pn[k] * mn;
    }
    markDirty(*pT);
    Tree* t = getTree(); t->nd[0].mu = t->nd[0].muR = c;
    Doff += c;                                        // R' = R_m - g_m(mu') - c
    SigmaR = sr - W * c;
    Smu += dS + c * c; Nleaf += 1;
    t->G = geomCount();
    int u = unifInt(M + 1);
    insertU(t, u);
    if (u == m) {        // the partner in slot m is now the new stump; its R_m sum is sum_k(s_k - n_k mu'_k)
      pT = t; pNode.assign(1, 0); pn.assign(1, W); ps.assign(1, sr); pmu.assign(1, c);
    } else {
      for (int k = 0; k < K; ++k) ps[k] -= pn[k] * c;
    }
  }
  // (D1)-(D3)
  void scanDeath(int m) {
    int Mp = (int)ens.size();
    if (m >= Mp - 1) { cnt[C_S_NULL] += 1; return; }   // needs m < M' (1-based)
    cnt[C_SD_P] += 1;
    int u = unifInt(Mp);
    Tree* Tu = ens[u];
    if (!Tu->isStump()) { cnt[C_SD_NOTSTUMP] += 1; rbRec(RB_SCAN, Mp, false, 0.0); return; }
    int M = Mp - 1;
    double cu = Tu->nd[0].mu;
    Tree* Q;
    if (u != m) {
      Q = pT; qNode = pNode; qn = pn; qmu = pmu; qs.resize(pNode.size());
      for (size_t k = 0; k < pNode.size(); ++k) qs[k] = ps[k] + pn[k] * cu;
    } else {             // partner is the tree in slot M' of x': one O(n) pass
      Q = ens[Mp - 1];
      cnt[C_S_UMPASS] += 1;
      flushDirty();
      collectLeaves(Q->nd, qNode);
      trueSums(*Q, qNode);
      size_t K = qNode.size(); qn.resize(K); qs.resize(K); qmu.resize(K);
      for (size_t k = 0; k < K; ++k) {
        const Node& e = Q->nd[qNode[k]];
        qn[k] = e.cnt; qmu[k] = e.mu; qs[k] = e.s + e.cnt * (e.mu + cu);
      }
    }
    int K = (int)qNode.size();
    Nleaf -= 1; Smu -= cu * cu;                       // non-partner trees of x~ exclude the stump
    double lr = scanLogR(M, K, qn.data(), qs.data(), qmu.data());
    Nleaf += 1; Smu += cu * cu;
    rbRec(RB_SCAN, Mp, false, std::min(1.0, std::exp(-lr)) / (double)Tu->G);
    if (!(std::log(unif()) < -lr)) return;
    if (Tu->G > 1 && !(unif() < 1.0 / (double)Tu->G)) { cnt[C_GDEATH_REJ] += 1; return; }
    cnt[C_SD_A] += 1;
    double t2 = tau2(M), dS = 0, sr = 0;
    for (int k = 0; k < K; ++k) {
      double mn = drawLeaf(qn[k], qs[k], t2);
      Q->nd[qNode[k]].mu = mn; dS += mn * mn - qmu[k] * qmu[k]; qmu[k] = mn;
      sr += qs[k] - qn[k] * mn;
    }
    markDirty(*Q);
    Doff -= cu;                                       // R = R_m - g_m(mu)
    SigmaR = sr;
    Smu += dS - cu * cu; Nleaf -= 1;
    deleteU(u); putTree(Tu);
    pT = Q; pNode = qNode; pn = qn; ps = qs; pmu = qmu;
  }
  // step (i) with (i'): "while m <= M" [Algorithm 1]
  void backfit(bool on) {
    for (int m = 0; m < (int)ens.size(); ++m) {
      visitTree(m);
      if (on && P.HS > 0) {
        loadPartner(m);
        if (P.debugCheck && !P.geweke) verifyScan(m);
        for (int h = 0; h < P.HS; ++h) {
          if (unif() < 0.5) scanBirth(m); else scanDeath(m);
          if (P.debugCheck && !P.geweke) verifyScan(m);
        }
        flushDirty();
      }
    }
    if (P.H > 0) rebuildS(); else { foldD(); Sfresh = false; }   // (S is read only by (ii) and (ii*))
    recomputeTotals();
  }

  // ---- step (ii): birth--death [App. C] -------------------------------------
  // log r_M for a birth of (kind, rule / tree Ts with routed segments) from the
  // current state with M trees
  double birthLogR(int kind, int rule, Tree* Ts) {
    int M = (int)ens.size();
    double t2 = tau2(M + 1);
    double lr = logBDfac(M, (double)Nleaf, Smu);
    if (kind == STUMP) lr += lpsi(W, SigmaR, t2) - logOmega();
    else if (kind == SINGLE) {
      ensureQS(M);
      double lg = D.logGamma[rule], lp = qsLogPsi[rule];
      lr += lg + lp - lse(std::log(P.omega) + lg, std::log1p(-P.omega) + lp - qsLogZ);
    } else {
      collectLeaves(Ts->nd, leafT);
      trueSums(*Ts, leafT);
      double lp = 0;
      for (int k : leafT) lp += lpsi(Ts->nd[k].cnt, Ts->nd[k].s, t2);
      lr += lp - logOmega();
    }
    return lr;
  }

  void birthStep() {
    int M = (int)ens.size();
    int kind, rule = -1;
    if (!D.haveR0() || unif() < P.omega) kind = lazyPriorTree(rule, *scratch);
    else { ensureQS(M); rule = sampleQS(); kind = SINGLE; }
    int cP = (kind == STUMP) ? C_B_STUMP_P : (kind == SINGLE ? C_B_SINGLE_P : C_B_DEEP_P);
    cnt[cP] += 1;
    bool ok = true;
    if (kind == SINGLE) ok = D.valid[rule];
    else if (kind == DEEP) ok = routeTrain(*scratch);
    if (!ok) { cnt[C_BIRTH_INVALID] += 1; rbRec(RB_BD, M, true, 0.0); return; }   // T* not in A_X
    double lr = birthLogR(kind, rule, scratch);
    rbRec(RB_BD, M, true, std::min(1.0, std::exp(lr)));
    if (!(std::log(unif()) < lr)) return;
    cnt[cP + 1] += 1;
    double t2 = tau2(M + 1);
    Tree* t;
    if (kind == STUMP) {
      t = getTree();
      double mu = drawLeaf(W, SigmaR, t2);
      t->nd[0].mu = mu; t->nd[0].muR = mu; Doff += mu;
      SigmaR -= W * mu;
      if (Sfresh) for (int b = 0; b < D.nbins; ++b) S[b] -= mu * D.Njb[b];
      Smu += mu * mu;
    } else if (kind == SINGLE) {
      // ensureQS(M) was called in birthLogR: qsSL[rule] is s^L at R
      double nL = D.ruleNL[rule], sL = qsSL[rule];
      double muL = drawLeaf(nL, sL, t2), muR = drawLeaf(W - nL, SigmaR - sL, t2);
      t = getTree(); buildSingle(*t, rule);
      t->nd[t->nd[0].left].mu = muL; t->nd[t->nd[0].right].mu = muR;
      flushTree(*t); routeTest(*t);
      SigmaR -= nL * muL + (W - nL) * muR;
      if (Sfresh) { if (D.haveTable) addSingleToS(S.data(), rule, muL, muR, -1.0); else Sfresh = false; }
      Smu += muL * muL + muR * muR;
    } else {
      t = scratch; scratch = getTree();
      // node .s holds the leaf sums of R over t (from birthLogR)
      double sr = SigmaR;
      for (int k : leafT) {
        Node& e = t->nd[k];
        e.mu = drawLeaf(e.cnt, e.s, t2); Smu += e.mu * e.mu; sr -= e.cnt * e.mu;
      }
      flushTree(*t); routeTest(*t);
      SigmaR = sr;
      Sfresh = false;
    }
    Nleaf += t->K;
    t->G = geomCount();
    insertU(t, unifInt(M + 1));
    qsValid = false;
  }

  // log r_M(x, T_u) at the reduced state x = del_u(x'); fills Stil and the
  // tilde cache for single-split trees; returns SigmaR of the reduced residual
  double deathLogR(int u, double& SigTil) {
    Tree& T = *ens[u];
    int M = (int)ens.size() - 1;
    double t2 = tau2(M + 1);
    double NL = (double)(Nleaf - T.K), Sm = Smu - T.sumMu2();
    double lr = logBDfac(M, NL, Sm);
    if (T.isStump()) {
      SigTil = SigmaR + W * T.nd[0].mu;
      lr += lpsi(W, SigTil, t2) - logOmega();
    } else if (T.isSingle()) {
      int rule = D.ruleIndex(T.nd[0].var, T.nd[0].cut);
      double muL = T.nd[T.nd[0].left].mu, muR = T.nd[T.nd[0].right].mu;
      double nL = D.ruleNL[rule];
      SigTil = SigmaR + nL * muL + (W - nL) * muR;
      if (D.haveTable) {
        if (!Sfresh) rebuildS();
        std::copy(S.begin(), S.end(), Stil.begin());
        addSingleToS(Stil.data(), rule, muL, muR, +1.0);
      } else {                     // O(np) without the table
        std::fill(Stil.begin(), Stil.end(), 0.0);
        for (int k : {T.nd[0].left, T.nd[0].right}) {
          const Node& e = T.nd[k];
          for (int t = e.begin; t < e.end; ++t) {
            int i = T.perm[t]; double v = D.wt(i) * (R[i] - Doff + e.mu);
            for (int j = 0; j < p; ++j) Stil[D.binOff[j] + D.bin(i, j)] += v;
          }
        }
      }
      double lZ = computeQS(Stil.data(), SigTil, t2, tilLogPsi.data(), tilSL.data(), tilLogXi.data());
      double lg = D.logGamma[rule], lp = tilLogPsi[rule];
      lr += lg + lp - lse(std::log(P.omega) + lg, std::log1p(-P.omega) + lp - lZ);
    } else {
      collectLeaves(T.nd, leafT);
      trueSums(T, leafT);
      double lp = 0, add = 0;
      for (int k : leafT) { const Node& e = T.nd[k]; lp += lpsi(e.cnt, e.s + e.cnt * e.mu, t2); add += e.cnt * e.mu; }
      SigTil = SigmaR + add;
      lr += lp - logOmega();
    }
    return lr;
  }

  // lower bound on log r_M(x, T_u) for a single-split T_u: Z_S at the reduced
  // residual is at least the rule's own weight xi_jl, so Psi_jl / Z_S <= |V0| C_j
  double deathLogRlowerSingle(const Tree& T) {
    int M = (int)ens.size() - 1;
    double t2 = tau2(M + 1);
    int j = T.nd[0].var, l = T.nd[0].cut, rule = D.ruleIndex(j, l);
    const Node& a = T.nd[T.nd[0].left]; const Node& b = T.nd[T.nd[0].right];
    double sLt;                                   // sum of the reduced residual over the left leaf
    if (Sfresh) { sLt = 0; const double* Sj = S.data() + D.binOff[j]; for (int q = 0; q < l; ++q) sLt += Sj[q]; }
    else sLt = segRawD(T, T.nd[0].left) - a.cnt * Doff;
    sLt += a.cnt * a.mu;
    double SigTil = SigmaR + a.cnt * a.mu + b.cnt * b.mu;
    double lp = lpsi(a.cnt, sLt, t2) + lpsi(b.cnt, SigTil - sLt, t2);
    double lg = D.logGamma[rule];
    double lcap = std::log((double)D.V0.size()) + std::log((double)D.C[j]);
    return logBDfac(M, (double)(Nleaf - T.K), Smu - T.sumMu2()) + lg + lp
         - lse(std::log(P.omega) + lg, std::log1p(-P.omega) + lcap);
  }
  // MH decision of a death of slot u for the uniform exp(lu), before the 1/G_u
  // factor: 1 = pass, 0 = reject, 2 = rejected by the bound (bound-first
  // single-split death, App. C; the same decision as the direct
  // evaluation for the same U, since r_M >= r_M^-).  rec receives the RB
  // record a-hat: min{1,1/r}/G_u for a direct evaluation; for a bound-first
  // death 0 if the bound rejects and min{1,1/r}/(min{1,1/r^-} G_u) otherwise,
  // which is unbiased for a_d given (x, u) and lies in [0, 1/G_u].
  int deathDecide(int u, int kind, double lu, double& lr, double& SigTil, double& rec) {
    Tree* T = ens[u];
    if (kind == SINGLE && P.lazyDeath && D.haveR0()) {
      const double lrlo = deathLogRlowerSingle(*T);
      if (!(lu < -lrlo)) { rec = 0.0; lr = lrlo; return 2; }
      lr = deathLogR(u, SigTil);
      rec = std::min(1.0, std::exp(-lr)) / std::min(1.0, std::exp(-lrlo)) / (double)T->G;
    } else {
      lr = deathLogR(u, SigTil);
      rec = std::min(1.0, std::exp(-lr)) / (double)T->G;
    }
    return (lu < -lr) ? 1 : 0;
  }
  void deathStep() {
    int Mp = (int)ens.size();
    int u = unifInt(Mp);
    Tree* T = ens[u];
    int kind = T->isStump() ? STUMP : (T->isSingle() ? SINGLE : DEEP);
    int cP = (kind == STUMP) ? C_D_STUMP_P : (kind == SINGLE ? C_D_SINGLE_P : C_D_DEEP_P);
    cnt[cP] += 1;
    double SigTil, lr, rec;
    const double lu = std::log(unif());        // the uniform of the MH decision
    const int dec = deathDecide(u, kind, lu, lr, SigTil, rec);
    rbRec(RB_BD, Mp, false, rec);
    if (dec == 2) cnt[C_LAZY_DEATH_REJ] += 1;
    if (dec != 1) return;
    if (T->G > 1 && !(unif() < 1.0 / (double)T->G)) { cnt[C_GDEATH_REJ] += 1; return; }
    cnt[cP + 1] += 1;
    if (kind == STUMP) {
      double mu = T->nd[0].mu;
      if (Sfresh) for (int b = 0; b < D.nbins; ++b) S[b] += mu * D.Njb[b];
    } else if (kind == SINGLE) {
      std::copy(Stil.begin(), Stil.end(), S.begin());   // S at the reduced residual
      Sfresh = true;
    } else Sfresh = false;
    Nleaf -= T->K; Smu -= T->sumMu2();
    removeFromR(*T);
    SigmaR = SigTil;
    deleteU(u);
    putTree(T);
    qsValid = false;
  }

  // ---- step (ii'): partner steps [App. C] -----------------------------------
  // log Psi_2 [Eq. Psi2] via Cholesky of A = G + (sigma2/tau2) I from nA, nB,
  // Cab (Ka x Kb), sA, sB; leaves the factor in Lch and w = L^{-1} s in wch
  double logPsi2(int Ka, int Kb, double t2) {
    int K = Ka + Kb; double rho = sigma2 / t2;
    Lch.assign((size_t)K * K, 0.0); wch.assign(K, 0.0);
    bool lik = !P.likOff;
    for (int a = 0; a < Ka; ++a) Lch[a * K + a] = (lik ? nA[a] : 0) + rho;
    for (int b = 0; b < Kb; ++b) Lch[(Ka + b) * K + Ka + b] = (lik ? nB[b] : 0) + rho;
    if (lik) for (int a = 0; a < Ka; ++a) for (int b = 0; b < Kb; ++b) Lch[(Ka + b) * K + a] = Cab[a * Kb + b];
    double logdet = 0;
    for (int jc = 0; jc < K; ++jc) {
      double s = Lch[jc * K + jc];
      for (int t = 0; t < jc; ++t) s -= Lch[jc * K + t] * Lch[jc * K + t];
      if (!(s > 0)) Rcpp::stop("Cholesky failure in logPsi2");
      double d = std::sqrt(s); Lch[jc * K + jc] = d; logdet += 2 * std::log(d);
      for (int i2 = jc + 1; i2 < K; ++i2) {
        double v = Lch[i2 * K + jc];
        for (int t = 0; t < jc; ++t) v -= Lch[i2 * K + t] * Lch[jc * K + t];
        Lch[i2 * K + jc] = v / d;
      }
    }
    double ww = 0;
    for (int i2 = 0; i2 < K; ++i2) {
      double v = lik ? (i2 < Ka ? sA[i2] : sB[i2 - Ka]) : 0.0;
      for (int t = 0; t < i2; ++t) v -= Lch[i2 * K + t] * wch[t];
      wch[i2] = v / Lch[i2 * K + i2]; ww += wch[i2] * wch[i2];
    }
    return -0.5 * (logdet - K * std::log(rho)) + ww / (2 * sigma2);
  }
  // beta ~ N(A^{-1}s, sigma2 A^{-1}) from the factor left by logPsi2
  void drawBeta(int K) {
    beta.assign(K, 0.0); zbuf.resize(K);
    double sd = std::sqrt(sigma2);
    for (int i2 = 0; i2 < K; ++i2) zbuf[i2] = wch[i2] + sd * norm_rand();
    for (int i2 = K - 1; i2 >= 0; --i2) {
      double x = zbuf[i2];
      for (int t = i2 + 1; t < K; ++t) x -= Lch[t * K + i2] * beta[t];
      beta[i2] = x / Lch[i2 * K + i2];
    }
  }
  double logPiOverQp(int kind) const {
    if (kind != STUMP) return -std::log1p(-P.omegaP);
    if (!D.haveV0()) return 0.0;
    return std::log1p(-P.alpha) - std::log(P.omegaP + (1 - P.omegaP) * (1 - P.alpha));
  }
  // row -> ordinal of A's leaf
  void buildMap(const Tree& A, const std::vector<int>& LA) {
    for (int a = 0; a < (int)LA.size(); ++a) {
      const Node& e = A.nd[LA[a]];
      for (int t = e.begin; t < e.end; ++t) mapA[A.perm[t]] = a;
    }
  }
  // cross counts Cab (Ka x Kb) between A's leaves LA and B's leaves LB, with
  // raw sums of w r over B's leaves in rawB (largest B leaf by subtraction)
  void crossCounts(const Tree& A, const std::vector<int>& LA, const Tree& B, const std::vector<int>& LB,
                   bool wantRaw, std::vector<double>& rawB) {
    int Ka = (int)LA.size(), Kb = (int)LB.size();
    Cab.assign((size_t)Ka * Kb, 0.0); rawB.assign(Kb, 0.0);
    buildMap(A, LA);
    int kb = 0; for (int b = 1; b < Kb; ++b) if (B.nd[LB[b]].len() > B.nd[LB[kb]].len()) kb = b;
    const double* r = R.data();
    for (int b = 0; b < Kb; ++b) {
      if (b == kb) continue;
      const Node& e = B.nd[LB[b]];
      double raw = 0;
      for (int t = e.begin; t < e.end; ++t) {
        int i = B.perm[t]; double wi = D.weighted ? D.w[i] : 1.0;
        Cab[(size_t)mapA[i] * Kb + b] += wi;
        if (wantRaw) raw += wi * r[i];
      }
      rawB[b] = raw;
    }
    for (int a = 0; a < Ka; ++a) {
      double s = 0; for (int b = 0; b < Kb; ++b) if (b != kb) s += Cab[(size_t)a * Kb + b];
      Cab[(size_t)a * Kb + kb] = A.nd[LA[a]].cnt - s;
    }
  }
  // plain partner birth ratio [Eq. PartnerRatioApp] from the current state,
  // partner m, born structure (kind; Tb with routed segments unless stump)
  double partnerBirthLogR(int m, int kind, Tree* Tb) {
    Tree& A = *ens[m];
    int M = (int)ens.size();
    collectLeaves(A.nd, leafA); trueSums(A, leafA);
    int Ka = (int)leafA.size();
    nA.resize(Ka); sA.resize(Ka); muA.resize(Ka);
    double totA = 0, mm2 = 0;
    for (int a = 0; a < Ka; ++a) {
      const Node& e = A.nd[leafA[a]];
      nA[a] = e.cnt; muA[a] = e.mu; sA[a] = e.s + e.cnt * e.mu; totA += sA[a]; mm2 += e.mu * e.mu;
    }
    int Kb;
    if (kind == STUMP) {
      Kb = 1; nB.assign(1, W); sB.assign(1, totA); Cab.assign(Ka, 0.0);
      for (int a = 0; a < Ka; ++a) Cab[a] = nA[a];
    } else {
      collectLeaves(Tb->nd, leafB); Kb = (int)leafB.size();
      crossCounts(A, leafA, *Tb, leafB, true, sTb);
      nB.resize(Kb); sB.resize(Kb);
      int kb = 0; for (int b = 1; b < Kb; ++b) if (Tb->nd[leafB[b]].len() > Tb->nd[leafB[kb]].len()) kb = b;
      double others = 0;
      for (int b = 0; b < Kb; ++b) {
        nB[b] = Tb->nd[leafB[b]].cnt;
        if (b == kb) continue;
        double s = sTb[b] - nB[b] * Doff;
        for (int a = 0; a < Ka; ++a) s += Cab[(size_t)a * Kb + b] * muA[a];
        sB[b] = s; others += s;
      }
      sB[kb] = totA - others;
    }
    double lp2 = logPsi2(Ka, Kb, tau2(M + 1));
    double lpA = 0, t2 = tau2(M);
    for (int a = 0; a < Ka; ++a) lpA += lpsi(nA[a], sA[a], t2);
    double lLam = (M == 1) ? 0.0 : logLambda(M, (double)(Nleaf - Ka), Smu - mm2);
    return logBBratio(M) + lLam + logPiOverQp(kind) + lp2 - lpA;
  }
  void partnerBirth() {
    int M = (int)ens.size();
    if (M >= P.Mmax || M < 1) { cnt[C_PNULL] += 1; rbRec(RB_PLAIN, M, true, 0.0); return; }
    cnt[C_PB_P] += 1;
    int m = unifInt(M);
    int kind, rule = -1;
    if (unif() < P.omegaP) kind = STUMP;
    else {
      kind = lazyPriorTree(rule, *scratch);
      bool ok = true;
      if (kind == SINGLE) { ok = D.valid[rule]; if (ok) buildSingle(*scratch, rule); }
      else if (kind == DEEP) ok = routeTrain(*scratch);
      if (!ok) { cnt[C_BIRTH_INVALID] += 1; rbRec(RB_PLAIN, M, true, 0.0); return; }
    }
    Tree* Tb = (kind == STUMP) ? nullptr : scratch;
    double lr = partnerBirthLogR(m, kind, Tb);
    rbRec(RB_PLAIN, M, true, std::min(1.0, std::exp(lr)));
    if (!(std::log(unif()) < lr)) return;
    cnt[C_PB_A] += 1;
    int Ka = (int)nA.size(), Kb = (int)nB.size();
    drawBeta(Ka + Kb);
    Tree& A = *ens[m];
    Tree* t;
    if (kind == STUMP) t = getTree();
    else { t = scratch; scratch = getTree(); }
    double dS = 0, sr = 0;
    for (int a = 0; a < Ka; ++a) {
      Node& e = A.nd[leafA[a]]; double mn = beta[a];
      dS += mn * mn - e.mu * e.mu; e.mu = mn; sr += sA[a] - nA[a] * mn;
    }
    if (kind == STUMP) { t->nd[0].mu = beta[Ka]; t->nd[0].muR = 0; dS += beta[Ka] * beta[Ka]; sr -= W * beta[Ka]; }
    else for (int b = 0; b < Kb; ++b) {
      Node& e = t->nd[leafB[b]]; double mn = beta[Ka + b]; e.mu = mn; e.muR = 0; dS += mn * mn; sr -= nB[b] * mn;
    }
    flushTree(A); flushTree(*t);
    if (kind != STUMP) routeTest(*t);
    SigmaR = sr; Smu += dS; Nleaf += t->K;
    t->G = geomCount();
    insertU(t, unifInt(M + 1));
    Sfresh = false; qsValid = false;
  }
  // plain partner death ratio from x' (Mp = M+1 trees): removed slot u,
  // partner index m in del_u(x') (pm = its slot in x'); returns log r^p_M(x~, m, T_u)
  double partnerDeathLogR(int u, int m, int& pm) {
    int Mp = (int)ens.size(), M = Mp - 1;
    pm = (m == u) ? Mp - 1 : m;
    Tree& A = *ens[pm]; Tree& B = *ens[u];
    collectLeaves(A.nd, leafA); trueSums(A, leafA);
    collectLeaves(B.nd, leafB); trueSums(B, leafB);
    int Ka = (int)leafA.size(), Kb = (int)leafB.size();
    nA.resize(Ka); muA.resize(Ka); nB.resize(Kb); muB.resize(Kb);
    double mm2 = 0, mu2 = 0;
    for (int a = 0; a < Ka; ++a) { const Node& e = A.nd[leafA[a]]; nA[a] = e.cnt; muA[a] = e.mu; mm2 += e.mu * e.mu; }
    for (int b = 0; b < Kb; ++b) { const Node& e = B.nd[leafB[b]]; nB[b] = e.cnt; muB[b] = e.mu; mu2 += e.mu * e.mu; }
    if (Kb == 1) { Cab.assign(Ka, 0.0); for (int a = 0; a < Ka; ++a) Cab[a] = nA[a]; }
    else crossCounts(A, leafA, B, leafB, false, sTb);
    sA.resize(Ka); sB.resize(Kb);
    for (int a = 0; a < Ka; ++a) {
      double s = A.nd[leafA[a]].s + nA[a] * muA[a];
      for (int b = 0; b < Kb; ++b) s += Cab[(size_t)a * Kb + b] * muB[b];
      sA[a] = s;
    }
    for (int b = 0; b < Kb; ++b) {
      double s = B.nd[leafB[b]].s + nB[b] * muB[b];
      for (int a = 0; a < Ka; ++a) s += Cab[(size_t)a * Kb + b] * muA[a];
      sB[b] = s;
    }
    double lp2 = logPsi2(Ka, Kb, tau2(M + 1));
    double lpA = 0, t2 = tau2(M);
    for (int a = 0; a < Ka; ++a) lpA += lpsi(nA[a], sA[a], t2);
    double lLam = (M == 1) ? 0.0 : logLambda(M, (double)(Nleaf - Kb - Ka), Smu - mu2 - mm2);
    int kind = B.isStump() ? STUMP : DEEP;   // pi/q_p only distinguishes the stump
    return logBBratio(M) + lLam + logPiOverQp(kind) + lp2 - lpA;
  }
  void partnerDeath() {
    int Mp = (int)ens.size();
    if (Mp < 2) { cnt[C_PNULL] += 1; rbRec(RB_PLAIN, Mp, false, 0.0); return; }
    cnt[C_PD_P] += 1;
    int M = Mp - 1;
    int u = unifInt(Mp), m = unifInt(M), pm;
    double lr = partnerDeathLogR(u, m, pm);
    Tree* Tu = ens[u]; Tree& A = *ens[pm];
    rbRec(RB_PLAIN, Mp, false, std::min(1.0, std::exp(-lr)) / (double)Tu->G);
    if (!(std::log(unif()) < -lr)) return;
    if (Tu->G > 1 && !(unif() < 1.0 / (double)Tu->G)) { cnt[C_GDEATH_REJ] += 1; return; }
    cnt[C_PD_A] += 1;
    int Ka = (int)nA.size();
    double t2 = tau2(M), dS = 0, sr = 0;
    for (int a = 0; a < Ka; ++a) {
      Node& e = A.nd[leafA[a]];
      double mn = drawLeaf(nA[a], sA[a], t2);
      dS += mn * mn - e.mu * e.mu; e.mu = mn; sr += sA[a] - nA[a] * mn;
    }
    Smu += dS - Tu->sumMu2(); Nleaf -= Tu->K;
    removeFromR(*Tu); flushTree(A);
    SigmaR = sr;
    deleteU(u); putTree(Tu);
    Sfresh = false; qsValid = false;
  }

  // ---- graft--ungraft partner steps [App. C, Lemma Graft, Eq. GURatio] ------
  std::vector<int> fLeaves, fN, gPieceA, gPieceSide, idxBuf; std::vector<double> gPieceN, gPieceS;
  // F(T) of the formal definition: rules rho with S_rho != {} such that, after
  // collapsing S_rho, rho divides exactly the collapsed nodes.  Fills fJ, fL and
  // the nodes of each S_rho in fS[fStart[q], fStart[q+1]).
  int computeF(const Nodes& nd) {
    collectLeaves(nd, fLeaves); collectN(nd, fN);
    candJ.clear(); candL.clear(); fJ.clear(); fL.clear(); fS.clear(); fStart.assign(1, 0);
    for (int k : fN) {
      bool seen = false;
      for (size_t q = 0; q < candJ.size(); ++q) if (candJ[q] == nd[k].var && candL[q] == nd[k].cut) { seen = true; break; }
      if (!seen) { candJ.push_back(nd[k].var); candL.push_back(nd[k].cut); }
    }
    flagBuf.assign(nd.size(), 0);
    for (size_t q = 0; q < candJ.size(); ++q) {
      int j = candJ[q], l = candL[q];
      for (int k : fN) if (nd[k].var == j && nd[k].cut == l) flagBuf[k] = 1;
      bool ok = true;
      for (int lam : fLeaves) {
        int pa = nd[lam].parent;
        if (pa >= 0 && flagBuf[pa]) continue;           // child of a collapsed node
        if (dividesNode(nd, D, lam, j, l)) { ok = false; break; }
      }
      if (ok) {
        fJ.push_back(j); fL.push_back(l);
        for (int k : fN) if (flagBuf[k]) fS.push_back(k);
        fStart.push_back((int)fS.size());
      }
      for (int k : fN) flagBuf[k] = 0;
    }
    return (int)fJ.size();
  }
  // log r^G_M(x, m, rho) for an ungraft of slot m by F-entry q; fills the
  // Gram quantities and mapT/sideT (T leaf -> T^- leaf, side of rho)
  double ungraftLogR(int m, int q) {
    Tree& T = *ens[m];
    int M = (int)ens.size();
    int j = fJ[q], l = fL[q], rule = D.ruleIndex(j, l);
    collectLeaves(T.nd, leafA); trueSums(T, leafA);
    int K = (int)leafA.size();
    flagBuf.assign(T.nd.size(), 0);
    for (int t = fStart[q]; t < fStart[q + 1]; ++t) flagBuf[fS[t]] = 1;
    mapT.assign(K, -1); sideT.assign(K, 0); leafB.clear();      // leafB: node of each T^- leaf
    std::vector<int>& idxOf = idxBuf;                             // node -> T^- index
    idxOf.assign(T.nd.size(), -1);
    int Km = 0;
    for (int a = 0; a < K; ++a) {
      int k = leafA[a]; int pa = T.nd[k].parent;
      if (pa >= 0 && flagBuf[pa]) {
        if (idxOf[pa] < 0) { idxOf[pa] = Km++; leafB.push_back(pa); }
        mapT[a] = idxOf[pa]; sideT[a] = (T.nd[pa].left == k) ? 0 : 1;
      } else {
        mapT[a] = Km++; leafB.push_back(k); sideT[a] = sideOf(T.nd, D, k, j, l);
      }
    }
    nA.assign(Km, 0.0); sA.assign(Km, 0.0); nB.assign(2, 0.0); sB.assign(2, 0.0); Cab.assign((size_t)Km * 2, 0.0);
    double lp1 = 0, mm2 = 0, t2 = tau2(M);
    sTa.resize(K);
    for (int a = 0; a < K; ++a) {
      const Node& e = T.nd[leafA[a]];
      double s = e.s + e.cnt * e.mu;
      int x = mapT[a], sd = sideT[a];
      nA[x] += e.cnt; sA[x] += s; nB[sd] += e.cnt; sB[sd] += s; Cab[(size_t)x * 2 + sd] += e.cnt;
      lp1 += lpsi(e.cnt, s, t2); mm2 += e.mu * e.mu;
      sTa[a] = s;
    }
    double lgam = 0;
    for (int t = fStart[q]; t < fStart[q + 1]; ++t) lgam += logGrowFac(T.nd, fS[t], j, l);
    double lp2 = logPsi2(Km, 2, tau2(M + 1));
    double lLam = (M == 1) ? 0.0 : logLambda(M, (double)(Nleaf - K), Smu - mm2);
    return logBBratio(M) + lLam + D.logPiSingle[rule] - lgam + std::log((double)fJ.size()) + lp2 - lp1;
  }
  void ungraftStep() {
    int M = (int)ens.size();
    if (M >= P.Mmax || M < 1) { cnt[C_PNULL] += 1; rbRec(RB_GU, M, true, 0.0); return; }
    cnt[C_UG_P] += 1;
    int m = unifInt(M);
    Tree& T = *ens[m];
    int nF = computeF(T.nd);
    if (nF == 0) { cnt[C_UG_NULL] += 1; rbRec(RB_GU, M, true, 0.0); return; }
    int q = unifInt(nF);
    int j = fJ[q], l = fL[q], rule = D.ruleIndex(j, l);
    double lr = ungraftLogR(m, q);
    rbRec(RB_GU, M, true, std::min(1.0, std::exp(lr)));
    if (!(std::log(unif()) < lr)) return;
    cnt[C_UG_A] += 1;
    int Km = (int)nA.size(), K = (int)leafA.size();
    drawBeta(Km + 2);
    double aL = beta[Km], aR = beta[Km + 1];
    double dS = 0, sr = 0;
    for (int a = 0; a < K; ++a) {
      Node& e = T.nd[leafA[a]];
      double v = beta[mapT[a]] + (sideT[a] == 0 ? aL : aR);
      dS -= e.mu * e.mu; e.mu = v; sr += sTa[a] - e.cnt * v;
    }
    flushTree(T);                                           // r now reflects nu + a on every T leaf
    for (int t = fStart[q]; t < fStart[q + 1]; ++t) collapseNode(T, fS[t]);
    for (int x = 0; x < Km; ++x) { Node& e = T.nd[leafB[x]]; e.mu = e.muR = beta[x]; dS += beta[x] * beta[x]; }
    Tree* t = getTree(); buildSingle(*t, rule); routeTest(*t);
    Node& L = t->nd[t->nd[0].left]; Node& Rn = t->nd[t->nd[0].right];
    L.mu = L.muR = aL; Rn.mu = Rn.muR = aR; dS += aL * aL + aR * aR;
    SigmaR = sr; Smu += dS; Nleaf += 2 - (fStart[q + 1] - fStart[q]);
    t->G = geomCount();
    insertU(t, unifInt(M + 1));
    Sfresh = false; qsValid = false;
  }
  // graft death from x' (Mp = M+1 trees): slot u (single-split T_rho), partner
  // index m of del_u(x'); returns false if rejected at once, else log r^G_M(x,m,rho)
  bool graftLogR(int u, int m, int& pm, double& lr) {
    int Mp = (int)ens.size(), M = Mp - 1;
    Tree& Tu = *ens[u];
    if (!Tu.isSingle()) return false;
    int j = Tu.nd[0].var, l = Tu.nd[0].cut, rule = D.ruleIndex(j, l);
    double aL = Tu.nd[Tu.nd[0].left].mu, aR = Tu.nd[Tu.nd[0].right].mu;
    pm = (m == u) ? Mp - 1 : m;
    Tree& T = *ens[pm];
    collectLeaves(T.nd, leafA);
    int Km = (int)leafA.size();
    collectN(T.nd, fN);
    for (int k : fN) if (T.nd[k].var == j && T.nd[k].cut == l) return false;   // S_rho(T^-) != {}
    mapT.assign(Km, 0);                                     // 1 if divided
    int ndiv = 0;
    for (int a = 0; a < Km; ++a) { mapT[a] = dividesNode(T.nd, D, leafA[a], j, l) ? 1 : 0; ndiv += mapT[a]; }
    if (ndiv == 0) return false;                            // L_rho(T^-) = {}
    trueSums(T, leafA);
    gPieceA.clear(); gPieceSide.clear(); gPieceN.clear(); gPieceS.clear();
    nA.assign(Km, 0.0); sA.assign(Km, 0.0); nB.assign(2, 0.0); sB.assign(2, 0.0); Cab.assign((size_t)Km * 2, 0.0);
    double mm2 = 0;
    for (int a = 0; a < Km; ++a) {
      const Node& e = T.nd[leafA[a]];
      double nu = e.mu; mm2 += nu * nu;
      nA[a] = e.cnt;
      if (!mapT[a]) {
        int sd = sideOf(T.nd, D, leafA[a], j, l);
        double s = e.s + e.cnt * (nu + (sd == 0 ? aL : aR));
        gPieceA.push_back(a); gPieceSide.push_back(sd); gPieceN.push_back(e.cnt); gPieceS.push_back(s);
      } else {
        double cL, rawL; splitStatsD(T.perm.data(), e.begin, e.end, j, l, cL, rawL);
        double cR = e.cnt - cL;
        if (cL < D.nmin || cR < D.nmin) return false;      // a new leaf of T holds < n_min
        double sTL = rawL - cL * Doff, sTR = e.s - sTL;
        gPieceA.push_back(a); gPieceSide.push_back(0); gPieceN.push_back(cL); gPieceS.push_back(sTL + cL * (nu + aL));
        gPieceA.push_back(a); gPieceSide.push_back(1); gPieceN.push_back(cR); gPieceS.push_back(sTR + cR * (nu + aR));
      }
    }
    double lp1 = 0, t2 = tau2(M);
    for (size_t q = 0; q < gPieceA.size(); ++q) {
      int a = gPieceA[q], sd = gPieceSide[q];
      sA[a] += gPieceS[q]; nB[sd] += gPieceN[q]; sB[sd] += gPieceS[q]; Cab[(size_t)a * 2 + sd] += gPieceN[q];
      lp1 += lpsi(gPieceN[q], gPieceS[q], t2);
    }
    // |F(T)| and the grow factors of the grafted nodes, on a structural copy
    tmpNd = T.nd;
    double lgam = 0;
    for (int a = 0; a < Km; ++a) if (mapT[a]) { lgam += logGrowFac(T.nd, leafA[a], j, l); structSplit(tmpNd, D, leafA[a], j, l); }
    int nF = computeF(tmpNd);
    double lp2 = logPsi2(Km, 2, tau2(M + 1));
    double lLam = (M == 1) ? 0.0 : logLambda(M, (double)(Nleaf - 2 - Km), Smu - aL * aL - aR * aR - mm2);
    lr = logBBratio(M) + lLam + D.logPiSingle[rule] - lgam + std::log((double)nF) + lp2 - lp1;
    return true;
  }
  void graftStep() {
    int Mp = (int)ens.size();
    if (Mp < 2) { cnt[C_PNULL] += 1; rbRec(RB_GU, Mp, false, 0.0); return; }
    cnt[C_GR_P] += 1;
    int u = unifInt(Mp);
    if (!ens[u]->isSingle()) { cnt[C_GR_REJ0] += 1; rbRec(RB_GU, Mp, false, 0.0); return; }
    int M = Mp - 1, m = unifInt(M), pm;
    double lr;
    if (!graftLogR(u, m, pm, lr)) { cnt[C_GR_REJ0] += 1; rbRec(RB_GU, Mp, false, 0.0); return; }
    Tree* Tu = ens[u]; Tree& T = *ens[pm];
    rbRec(RB_GU, Mp, false, std::min(1.0, std::exp(-lr)) / (double)Tu->G);
    if (!(std::log(unif()) < -lr)) return;
    if (Tu->G > 1 && !(unif() < 1.0 / (double)Tu->G)) { cnt[C_GDEATH_REJ] += 1; return; }
    cnt[C_GR_A] += 1;
    int j = Tu->nd[0].var, l = Tu->nd[0].cut;
    double aL = Tu->nd[Tu->nd[0].left].mu, aR = Tu->nd[Tu->nd[0].right].mu;
    double dS = -(aL * aL + aR * aR), sr = 0, t2 = tau2(M);
    int Km = (int)leafA.size(), ndiv = 0;
    // pieces are in leaf order: an undivided leaf has one, a divided leaf two (left, right)
    size_t q = 0;
    for (int a = 0; a < Km; ++a) {
      int k = leafA[a];
      double nu = T.nd[k].mu; dS -= nu * nu;
      if (!mapT[a]) {
        Node& e = T.nd[k];
        e.muR = nu + (gPieceSide[q] == 0 ? aL : aR);          // absorb T_u's contribution
        double mn = drawLeaf(gPieceN[q], gPieceS[q], t2);
        e.mu = mn; dS += mn * mn; sr += gPieceS[q] - gPieceN[q] * mn; ++q;
      } else {
        ++ndiv;
        splitLeaf(T, k, j, l);
        int kl = T.nd[k].left, kr = T.nd[k].right;
        for (int side = 0; side < 2; ++side, ++q) {
          Node& e = T.nd[side == 0 ? kl : kr];
          e.muR = nu + (side == 0 ? aL : aR);
          double mn = drawLeaf(gPieceN[q], gPieceS[q], t2);
          e.mu = mn; dS += mn * mn; sr += gPieceS[q] - gPieceN[q] * mn;
        }
      }
    }
    flushTree(T);
    SigmaR = sr; Smu += dS; Nleaf += ndiv - 2;
    deleteU(u); putTree(Tu);
    Sfresh = false; qsValid = false;
  }

  // ---- absorb--extract moves [App. C, Lemma AE, Eq. AERatio] ----------------
  // separable nodes of nd (leaves in fLeaves, N(T) in fN must be current)
  int computeNsep(const Nodes& nd) {
    sepNodes.clear();
    for (int eta : fN) {
      int j = nd[eta].var, l = nd[eta].cut; bool ok = true;
      for (int lam : fLeaves) {
        if (nd[lam].parent == eta) continue;
        if (dividesNode(nd, D, lam, j, l)) { ok = false; break; }
      }
      if (ok) sepNodes.push_back(eta);
    }
    return (int)sepNodes.size();
  }
  // the log of the M-free part of Eq. AERatio for partner leaves (mu over
  // fLeaves of nd), separable node eta, |N_sep| = nsep, from a state with M trees
  double aeLogR(const Nodes& nd, int eta, int nsep, int M, double NLnon, double Smnon) {
    int j = nd[eta].var, l = nd[eta].cut, rule = D.ruleIndex(j, l);
    int K = (int)fLeaves.size();
    double muL = nd[nd[eta].left].mu, muR = nd[nd[eta].right].mu, Dl = muR - muL;
    cvec.clear(); cvec.push_back(0.0); cvec.push_back(-Dl); cvec.push_back(muL);
    double mm2 = 0;
    for (int lam : fLeaves) {
      mm2 += nd[lam].mu * nd[lam].mu;
      if (nd[lam].parent == eta) continue;
      int sd = sideOf(nd, D, lam, j, l);
      cvec.push_back(nd[lam].mu - (sd == 1 ? Dl : 0.0));
    }
    double cb = 0; for (double v : cvec) cb += v; cb /= (double)(K + 1);
    double ss = 0; for (double v : cvec) ss += (v - cb) * (v - cb);
    cbarAE = cb;
    double t2 = tau2(M), t2n = tau2(M + 1);
    double lLam = (M == 1) ? 0.0 : logLambda(M, NLnon, Smnon);
    double lgam = logGrowFac(nd, eta, j, l);
    return logBBratio(M) + lLam + D.logPiSingle[rule] - lgam + std::log((double)nsep)
         + 0.5 * K * std::log(t2 / t2n) - 0.5 * std::log(K + 1.0) + mm2 / (2 * t2) - ss / (2 * t2n);
  }
  double cbarAE = 0;
  void extractStep() {
    int M = (int)ens.size();
    if (M == 0 || M >= P.Mmax) { cnt[C_AE_NULL] += 1; rbRec(RB_AE, M, true, 0.0); return; }
    cnt[C_EX_P] += 1;
    int m = unifInt(M);
    Tree& T = *ens[m];
    collectLeaves(T.nd, fLeaves); collectN(T.nd, fN);
    int ns = computeNsep(T.nd);
    if (ns == 0) { cnt[C_EX_NULL] += 1; rbRec(RB_AE, M, true, 0.0); return; }
    int eta = sepNodes[unifInt(ns)];
    double mm2 = T.sumMu2();
    double lr = aeLogR(T.nd, eta, ns, M, (double)(Nleaf - T.K), Smu - mm2);
    rbRec(RB_AE, M, true, std::min(1.0, std::exp(lr)));
    if (!(std::log(unif()) < lr)) return;
    cnt[C_EX_A] += 1;
    int j = T.nd[eta].var, l = T.nd[eta].cut, rule = D.ruleIndex(j, l);
    int K = T.K;
    double v = cbarAE + std::sqrt(tau2(M + 1) / (K + 1.0)) * norm_rand();
    double muL = T.nd[T.nd[eta].left].mu, muR = T.nd[T.nd[eta].right].mu;
    double aL = v, aR = v + (muR - muL);
    double dS = -mm2;
    for (int lam : fLeaves) {
      if (T.nd[lam].parent == eta) continue;
      int sd = sideOf(T.nd, D, lam, j, l);
      Node& e = T.nd[lam]; e.mu = e.muR = e.mu - (sd == 0 ? aL : aR); dS += e.mu * e.mu;
    }
    collapseNode(T, eta);
    { Node& e = T.nd[eta]; e.mu = e.muR = muL - v; dS += e.mu * e.mu; }
    Tree* t = getTree(); buildSingle(*t, rule); routeTest(*t);
    Node& L = t->nd[t->nd[0].left]; Node& Rn = t->nd[t->nd[0].right];
    L.mu = L.muR = aL; Rn.mu = Rn.muR = aR; dS += aL * aL + aR * aR;
    Smu += dS; Nleaf += 1;
    t->G = geomCount();
    insertU(t, unifInt(M + 1));
    qsValid = false;
  }
  void absorbStep() {
    int Mp = (int)ens.size(), M = Mp - 1;
    if (M < 1) { cnt[C_AE_NULL] += 1; rbRec(RB_AE, Mp, false, 0.0); return; }
    cnt[C_AB_P] += 1;
    int u = unifInt(Mp);
    Tree* Tu = ens[u];
    if (!Tu->isSingle()) { cnt[C_AB_REJ0] += 1; rbRec(RB_AE, Mp, false, 0.0); return; }
    int m = unifInt(M), pm = (m == u) ? Mp - 1 : m;
    double lr;
    int eta;
    if (!absorbLogR(u, pm, eta, lr)) { cnt[C_AB_REJ0] += 1; rbRec(RB_AE, Mp, false, 0.0); return; }
    rbRec(RB_AE, Mp, false, std::min(1.0, std::exp(-lr)) / (double)Tu->G);
    if (!(std::log(unif()) < -lr)) return;
    if (Tu->G > 1 && !(unif() < 1.0 / (double)Tu->G)) { cnt[C_GDEATH_REJ] += 1; return; }
    cnt[C_AB_A] += 1;
    Tree& T = *ens[pm];
    int j = Tu->nd[0].var, l = Tu->nd[0].cut;
    double aL = Tu->nd[Tu->nd[0].left].mu, aR = Tu->nd[Tu->nd[0].right].mu;
    double dS = -(aL * aL + aR * aR) - T.sumMu2();
    collectLeaves(T.nd, leafA);
    for (int lam : leafA) {
      if (lam == eta) continue;
      int sd = sideOf(T.nd, D, lam, j, l);
      Node& e = T.nd[lam]; e.mu = e.muR = e.mu + (sd == 0 ? aL : aR); dS += e.mu * e.mu;
    }
    double nu = T.nd[eta].mu;
    splitLeaf(T, eta, j, l);
    Node& x = T.nd[T.nd[eta].left]; Node& y = T.nd[T.nd[eta].right];
    x.mu = x.muR = nu + aL; y.mu = y.muR = nu + aR; dS += x.mu * x.mu + y.mu * y.mu;
    Smu += dS; Nleaf -= 1;
    deleteU(u); putTree(Tu);
    qsValid = false;
  }
  // absorb ratio: T_u (single-split) into the tree in slot pm of x'; returns
  // false if rejected at once; eta = the leaf of T^- that rho divides
  bool absorbLogR(int u, int pm, int& eta, double& lr) {
    int Mp = (int)ens.size(), M = Mp - 1;
    Tree& Tu = *ens[u]; Tree& T = *ens[pm];
    if (!Tu.isSingle()) return false;                         // (A1)
    int j = Tu.nd[0].var, l = Tu.nd[0].cut, rule = D.ruleIndex(j, l);
    double aL = Tu.nd[Tu.nd[0].left].mu, aR = Tu.nd[Tu.nd[0].right].mu;
    collectLeaves(T.nd, leafA);
    eta = -1; int ndiv = 0;
    for (int lam : leafA) if (dividesNode(T.nd, D, lam, j, l)) { eta = lam; ++ndiv; }
    if (ndiv != 1) return false;                              // L_rho(T^-) is not a single leaf
    double nL = D.ruleNL[rule];
    for (int lam : leafA) if (lam != eta && sideOf(T.nd, D, lam, j, l) == 0) nL -= T.nd[lam].cnt;
    double nR = T.nd[eta].cnt - nL;
    if (nL < D.nmin || nR < D.nmin) return false;
    // x: partner T = graft_rho(T^-) at eta with mu = Phi^{-1}(nu, a), on a structural copy
    tmpNd = T.nd;
    double nu2 = 0;
    for (int lam : leafA) {
      nu2 += T.nd[lam].mu * T.nd[lam].mu;
      if (lam == eta) continue;
      int sd = sideOf(T.nd, D, lam, j, l);
      tmpNd[lam].mu += (sd == 0 ? aL : aR);
    }
    structSplit(tmpNd, D, eta, j, l);
    tmpNd[tmpNd[eta].left].mu = T.nd[eta].mu + aL; tmpNd[tmpNd[eta].right].mu = T.nd[eta].mu + aR;
    collectLeaves(tmpNd, fLeaves); collectN(tmpNd, fN);
    int ns = computeNsep(tmpNd);
    // non-partner trees of x: every tree of x' except u and pm
    lr = aeLogR(tmpNd, eta, ns, M, (double)(Nleaf - 2 - T.K), Smu - aL * aL - aR * aR - nu2);
    return true;
  }

  // =============================================================================================
  // Optional kernels (not described in the paper).  Two optional
  // updates of the extended target (Eq. ExtendedTarget); every flag is off by default, and with all
  // flags off no random number is drawn here, so the sampler of the reported results is unchanged.
  //   A  exact auxiliary refresh                  [auxiliary refresh]
  //   C  likelihood-only replica exchange         [replica exchange]: this replica's pieces
  //      (likelihood exponent betaT, tempered sigma^2 draw, log-likelihood); the swap driver is in
  //      sampler.cpp.
  // =============================================================================================

  // ---- C (per replica): likelihood exponent ------------------------------------------------------
  // The replica targets p_ext(x) L(Y | x)^beta.  For fixed s = sigma^2,
  //   L^beta = (2 pi s)^{(1-beta) W/2} beta^{-W/2} N(Y; f, (s/beta) I),
  // so every update that keeps s fixed is invariant for the powered target if it is invariant for the
  // Gaussian likelihood with variance s/beta.  We therefore keep sigma2 = s / beta (the effective
  // variance read by all fixed-s code) and the true variance in sTrue.  Only the sigma^2 update and the
  // swap use sTrue.  beta = 0: the likelihood is switched off (likOff) and every update is a prior draw.
  double betaT = 1.0, sTrue = 1.0;
  bool likOffBase = false;            // P.likOff as requested by the user (prior-recovery test mode)
  void setBeta(double b) {
    betaT = b;
    P.likOff = likOffBase || !(b > 0);
    sigma2 = (b > 0) ? sTrue / b : sTrue;
    qsValid = false;
  }
  // log L(Y | x) of the untempered Gaussian likelihood at the true variance (all W observations,
  // including the within-class sum of squares Qw); used by the swap
  double logLik() {
    flushDirty(); foldD();
    double ss = D.Qw;
    if (D.weighted) for (int i = 0; i < n; ++i) ss += D.w[i] * R[i] * R[i];
    else for (int i = 0; i < n; ++i) ss += R[i] * R[i];
    return -0.5 * W * std::log(2.0 * M_PI * sTrue) - ss / (2.0 * sTrue);
  }

  // ---- A. exact auxiliary refresh ------------------------------------------------------------------
  // Under the extended target the G_m are independent of everything else with law
  // varsigma(g) = g Z^2 (1-Z)^{g-1}, the law of H1 + H2 - 1 for independent H1, H2 ~ p_Z.  GeomCount
  // draws H ~ p_Z exactly (its successful tree is discarded).  The refreshed set is all active trees
  // or a uniform subset of fixed size given M, independent of the G values.  Z_X = 1 certified: G = 1.
  std::vector<int> arIdx;
  void auxRefresh() {
    const int M = (int)ens.size();
    cnt[C_AR_CALLS] += 1;
    if (M == 0) return;
    if (D.Z1) { for (Tree* t : ens) t->G = 1; return; }
    if (P.gRefreshK <= 0 || P.gRefreshK >= M) {
      for (Tree* t : ens) { const long h1 = geomCount(), h2 = geomCount(); t->G = h1 + h2 - 1; }
      cnt[C_AR_TREES] += M;
    } else {
      arIdx.resize(M); std::iota(arIdx.begin(), arIdx.end(), 0);
      for (int b = 0; b < P.gRefreshK; ++b) {
        const int k = b + unifInt(M - b); std::swap(arIdx[b], arIdx[k]);
        const long h1 = geomCount(), h2 = geomCount(); ens[arIdx[b]]->G = h1 + h2 - 1;
      }
      cnt[C_AR_TREES] += P.gRefreshK;
    }
  }

  // dispersed initial state: every slot holds a tree drawn from pi^R until it lies in A_X, with leaves
  // drawn from their prior N(0, tau^2_M); G = 1 (any positive initial value is valid).  Initial state only.
  void initFromPrior() {
    const int M = (int)ens.size();
    if (M == 0) return;
    const double sd = std::sqrt(tau2(M));
    for (Tree* t : ens) {
      do { t->resetStump(n, nt, W, (int)D.V0.size()); branch(*t, 0); } while (!routeTrain(*t));
      routeTest(*t);
      for (Node& e : t->nd) if (e.used && e.left < 0) { e.muR = 0.0; e.mu = sd * norm_rand(); }
      t->G = 1;
      flushTree(*t);
    }
    foldD(); recomputeTotals(); Sfresh = false; qsValid = false;
  }
  double meanG(long& gmax) const { double s = 0; gmax = 0; for (const Tree* t : ens) { s += (double)t->G; gmax = std::max(gmax, t->G); } return ens.empty() ? 0.0 : s / ens.size(); }
  // ---- step (iii) --------------------------------------------------------------
  // Replica with likelihood exponent beta (C): s | . ~ IG(nu/2 + beta W/2, (nu lambda + beta RSS)/2) and
  // sigma2 = s / beta; at beta = 1 these are the expressions of the posterior sampler, bit for bit.
  void drawSigma2() {
    if (P.likOff) {
      double prec = R::rgamma(P.nu / 2.0, 2.0 / (P.nu * P.lambda));
      sTrue = 1.0 / prec; sigma2 = (betaT > 0) ? sTrue / betaT : sTrue; qsValid = false; foldD(); return;
    }
    double c = Doff, ss = D.Qw, s = 0; double* r = R.data();
    if (D.weighted) for (int i = 0; i < n; ++i) { double v = r[i] - c; r[i] = v; ss += D.w[i] * v * v; s += D.w[i] * v; }
    else for (int i = 0; i < n; ++i) { double v = r[i] - c; r[i] = v; ss += v * v; s += v; }
    Doff = 0; SigmaR = s;
    double prec = R::rgamma((P.nu + betaT * W) / 2.0, 2.0 / (P.nu * P.lambda + betaT * ss));
    sTrue = 1.0 / prec; sigma2 = sTrue / betaT; qsValid = false;
  }

  // ---- step (iii'): intercept -------------------------------------------------
  // mu0 | rest ~ N(m, v) with v = 1 / (W / sigma2 + 1 / sigmaInt2) and m = v * sum_c w_c (Yc_c - f_c) / sigma2,
  // where sum_c w_c (Yc_c - f_c) = SigmaR + W mu0 (SigmaR is the residual sum with the current mu0).  sigma2 is the
  // effective variance (s / beta under tempering); likOff: a prior draw.  Called with Doff = 0 (after step (iii)).
  // A change d of mu0 shifts every class residual and Ycls by -d (Ycls stores the data minus mu0).
  void drawMu0() {
    if (!P.intercept) return;
    double v, m;
    if (P.likOff) { v = P.sigmaInt2; m = 0.0; }
    else { v = 1.0 / (W / sigma2 + 1.0 / P.sigmaInt2); m = v * (SigmaR + W * mu0) / sigma2; }
    const double nu0 = m + std::sqrt(v) * norm_rand(), d = nu0 - mu0;
    double* r = R.data(); double s = 0;
    if (D.weighted) for (int i = 0; i < n; ++i) { r[i] -= Doff + d; Ycls[i] -= d; s += D.w[i] * r[i]; }
    else for (int i = 0; i < n; ++i) { r[i] -= Doff + d; Ycls[i] -= d; s += r[i]; }
    Doff = 0; SigmaR = s; mu0 = nu0;
    Sfresh = false; qsValid = false;
  }

  // ---- step (iii''): level shifts ------------------------------------------------
  // The data identify mu0 + (overall level of the trees) much better than mu0 alone, so the single-coordinate
  // step above moves slowly along that direction.  For each active tree t in turn, the move
  //   (mu0, mu_t1, ..., mu_tK) -> (mu0 + d, mu_t1 - d, ..., mu_tK - d)
  // leaves f, the residual and the likelihood unchanged.  d is drawn from its exact conditional, which involves the
  // priors only:  d ~ N(m, 1/a), a = 1/sigmaInt2 + K/tau2_M, m = (sum_k mu_tk / tau2_M - mu0 / sigmaInt2) / a
  // (a Gibbs step along a translation, unit Jacobian).  O(K_t) per tree; Ycls (data minus mu0) is shifted once.
  // Called at the end of the sweep, when every tree is clean (mu = muR) and Doff = 0.
  void levelShift() {
    if (!P.intercept || ens.empty()) return;
    const double t2 = tau2((int)ens.size());
    double tot = 0;
    for (Tree* tp : ens) {
      Tree& T = *tp; double sm = 0; int K = 0;
      for (const Node& e : T.nd) if (e.used && e.left < 0) { sm += e.mu; ++K; }
      const double a = 1.0 / P.sigmaInt2 + K / t2, m = (sm / t2 - mu0 / P.sigmaInt2) / a;
      const double d = m + norm_rand() / std::sqrt(a);
      for (Node& e : T.nd) if (e.used && e.left < 0) { Smu += (e.mu - d) * (e.mu - d) - e.mu * e.mu; e.mu -= d; e.muR -= d; }
      mu0 += d; tot += d;
    }
    for (int i = 0; i < n; ++i) Ycls[i] -= tot;
    cnt[C_LEVEL] += (double)ens.size();
  }

  // ---- one sweep --------------------------------------------------------------
  std::chrono::steady_clock::time_point tick0;
  void tick(int k) {
    if (!P.profile) return;
    auto t1 = std::chrono::steady_clock::now();
    tsec[k] += std::chrono::duration<double>(t1 - tick0).count(); tick0 = t1;
  }
  void sweep() {
    if (P.profile) tick0 = std::chrono::steady_clock::now();
    if (P.gRefresh > 0 && (iterCount % P.gRefresh) == P.gRefresh - 1) auxRefresh();   // A
    bool on = unif() < 1.0 - P.epsP;                   // partner coin, state-independent
    // count warm-up (burn-in only, so the target is unchanged): every count-changing kernel off for the first
    // warmSweeps sweeps
    const bool warm = iterCount < P.warmSweeps;
    if (warm) on = false;
    backfit(on);                                       // (i) with (i')
    tick(K_BACKFIT);
    if (!warm) for (int h = 0; h < P.H; ++h) {         // (ii)
      int M = (int)ens.size();
      if (unif() < rhoB(M)) birthStep(); else deathStep();
    }
    tick(K_BD);
    if (on && !ens.empty()) {                          // (ii')
      for (int h = 0; h < P.Hp; ++h) {
        if (unif() < P.omegaG) { if (unif() < 0.5) ungraftStep(); else graftStep(); }
        else { if (unif() < 0.5) partnerBirth(); else partnerDeath(); }
      }
    }
    tick(K_PARTNER);
    if (on) for (int h = 0; h < P.HA; ++h) { if (unif() < 0.5) extractStep(); else absorbStep(); }   // (ii'')
    tick(K_AE);
    if (!P.sigmaFixed) drawSigma2(); else foldD();     // (iii)
    drawMu0();                                         // (iii') intercept (no-op when off)
    levelShift();                                      // (iii'') level shifts (no-op when off)
    tick(K_SIGMA);
    if (P.geweke) {                                    // test mode: Y | f, sigma2
      for (int i = 0; i < n; ++i) {
        double f = Ycls[i] - R[i];
        R[i] = std::sqrt(sigma2 / D.wt(i)) * norm_rand();
        Ycls[i] = f + R[i];
      }
      if (W > n + 0.5) D.Qw = sigma2 * R::rchisq(W - n);
      recomputeSigmaR();
      Sfresh = false; qsValid = false;
    }
    ++iterCount;
    if (P.debugCheck && !P.geweke) debugVerify();
  }

  // ---- verification (debugCheck) ----------------------------------------------
  int routeRow(const Nodes& nd, int c) const {
    int k = 0;
    while (nd[k].left >= 0) k = (D.bin(c, nd[k].var) < nd[k].cut) ? nd[k].left : nd[k].right;
    return k;
  }
  int routeTestRow(const Nodes& nd, int i) const {
    int k = 0;
    while (nd[k].left >= 0) k = (D.tbin(i, nd[k].var) < nd[k].cut) ? nd[k].left : nd[k].right;
    return k;
  }
  // truth: f from the trees' current mu; represented residual includes pending
  void verifyScan(int m) {
    if (m >= (int)ens.size() || ens[m] != pT) dbg[7] += 1e6;   // partner must occupy slot m
    std::vector<double> ft(n, 0.0), pend(n, 0.0);
    double Sm = 0; long NL = 0;
    for (Tree* tp : ens) {
      const Tree& T = *tp;
      for (int c = 0; c < n; ++c) {
        int k = routeRow(T.nd, c); ft[c] += T.nd[k].mu;
        if (T.dirty) pend[c] += T.nd[k].mu - T.nd[k].muR;
      }
      for (const Node& e : T.nd) if (e.used && e.left < 0) { Sm += e.mu * e.mu; ++NL; }
    }
    double srt = 0;
    for (int c = 0; c < n; ++c) {
      double rt = Ycls[c] - ft[c], rs = R[c] - Doff - pend[c];
      dbg[6] = std::max(dbg[6], std::fabs(rs - rt)); srt += D.wt(c) * rt;
    }
    dbg[6] = std::max(dbg[6], std::fabs(srt - SigmaR));
    std::vector<double> sm(pT->nd.size(), 0.0);
    for (int c = 0; c < n; ++c) { int k = routeRow(pT->nd, c); sm[k] += D.wt(c) * (Ycls[c] - ft[c] + pT->nd[k].mu); }
    for (size_t k = 0; k < pNode.size(); ++k) {
      dbg[7] = std::max(dbg[7], std::fabs(sm[pNode[k]] - ps[k]));
      dbg[7] = std::max(dbg[7], std::fabs(pT->nd[pNode[k]].mu - pmu[k]));
      dbg[7] = std::max(dbg[7], std::fabs(pT->nd[pNode[k]].cnt - pn[k]));
    }
    dbg[7] = std::max(dbg[7], std::fabs(Sm - Smu));
    dbg[7] = std::max(dbg[7], (double)std::labs(NL - Nleaf));
  }
  // recompute every running quantity from scratch (end of sweep: all clean)
  void debugVerify() {
    std::vector<double> f(n, 0.0);
    double Sm = 0; long NL = 0;
    for (Tree* tp : ens) {
      const Tree& T = *tp;
      if (T.dirty) dbg[2] += 1;
      if (T.G < 1) dbg[2] += 1;
      int K = 0;
      for (size_t k = 0; k < T.nd.size(); ++k) {
        const Node& e = T.nd[k];
        if (!e.used) continue;
        if (e.left < 0) {
          ++K; Sm += e.mu * e.mu;
          if (e.mu != e.muR) dbg[2] += 1;
          if (e.cnt < D.nmin) dbg[2] += 1;                   // validity (A_X)
          double wsum = 0;
          for (int t = e.begin; t < e.end; ++t) {
            int c = T.perm[t];
            if (routeRow(T.nd, c) != (int)k) dbg[1] += 1;
            wsum += D.wt(c); f[c] += e.mu;
          }
          if (std::fabs(wsum - e.cnt) > 1e-9) dbg[2] += 1;
          for (int t = e.tbegin; t < e.tend; ++t) if (routeTestRow(T.nd, T.tperm[t]) != (int)k) dbg[1] += 1;
        } else {
          const Node& a = T.nd[e.left]; const Node& b = T.nd[e.right];
          if (a.begin != e.begin || b.end != e.end || a.end != b.begin) dbg[1] += 1;
          if (nt > 0 && (a.tbegin != e.tbegin || b.tend != e.tend || a.tend != b.tbegin)) dbg[1] += 1;
          if (std::fabs(a.cnt + b.cnt - e.cnt) > 1e-9) dbg[2] += 1;
          int lo, hi; rangeOf(T.nd, (int)k, e.var, D.C[e.var], lo, hi);
          if (!(lo < e.cut && e.cut < hi)) dbg[2] += 1;       // rule available at the node
        }
      }
      if (K != T.K) dbg[2] += 1;
      NL += K;
      if (T.nd[0].end - T.nd[0].begin != n) dbg[1] += 1;
    }
    double sr = 0;
    for (int c = 0; c < n; ++c) {
      double rt = Ycls[c] - f[c];
      dbg[0] = std::max(dbg[0], std::fabs((R[c] - Doff) - rt)); sr += D.wt(c) * rt;
    }
    dbg[0] = std::max(dbg[0], std::fabs(sr - SigmaR));
    dbg[3] = std::max(dbg[3], std::fabs(Sm - Smu));
    dbg[4] = std::max(dbg[4], (double)std::labs(NL - Nleaf));
    if (Sfresh) {
      std::vector<double> S2(D.nbins, 0.0);
      for (int j = 0; j < p; ++j) for (int c = 0; c < n; ++c) S2[D.binOff[j] + D.bin(c, j)] += D.wt(c) * (R[c] - Doff);
      for (int b = 0; b < D.nbins; ++b) dbg[5] = std::max(dbg[5], std::fabs(S2[b] - S[b]));
    }
  }

  // ---- outputs -------------------------------------------------------------------
  void predictTest(double* out) const {
    for (const Tree* tp : ens) {
      const Tree& T = *tp;
      if (T.isStump()) { double mu = T.nd[0].mu; for (int i = 0; i < nt; ++i) out[i] += mu; continue; }
      for (const Node& e : T.nd) {
        if (!e.used || e.left >= 0) continue;
        double mu = e.mu;
        for (int t = e.tbegin; t < e.tend; ++t) out[T.tperm[t]] += mu;
      }
    }
  }
};

}  // namespace SizeBART

#endif
