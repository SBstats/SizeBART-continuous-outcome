// sampler.cpp -- Rcpp entry points for the SizeBART collapsed sampler.
#include "SizeBART_core.h"
#include <chrono>
#include <string>
#include <memory>

using namespace Rcpp;
using namespace SizeBART;

// data list: Xb (rows = bin classes or observations, 0-based bins), C, nmin,
// alpha, beta, w (class weights or NULL), Qw, Z1, Xtb, tableMax
static void fillData(Data& D, const List& data) {
  IntegerMatrix Xb = data["Xb"];
  IntegerVector C = data["C"];
  D.n = Xb.nrow(); D.p = Xb.ncol();
  D.nmin = as<int>(data["nmin"]);
  if (D.nmin < 1) stop("n.min must be >= 1");
  D.alpha = as<double>(data["alpha"]); D.beta = as<double>(data["beta"]);
  D.C.assign(C.begin(), C.end());
  int Cmax = 0; for (int c : D.C) Cmax = std::max(Cmax, c);
  D.wide = Cmax > 255;
  size_t np = (size_t)D.n * D.p;
  if (D.wide) D.X16.resize(np); else D.X8.resize(np);
  for (size_t t = 0; t < np; ++t) {
    int v = Xb[t];
    if (v < 0 || v > D.C[t / D.n]) stop("bin index out of range");
    if (D.wide) D.X16[t] = (uint16_t)v; else D.X8[t] = (uint8_t)v;
  }
  D.weighted = data.containsElementNamed("w") && !Rf_isNull(data["w"]);
  if (D.weighted) {
    NumericVector w = data["w"];
    if (w.size() != D.n) stop("length(w) != number of rows");
    D.w.assign(w.begin(), w.end());
    D.W = 0; for (double x : D.w) D.W += x;
  } else D.W = D.n;
  D.Qw = data.containsElementNamed("Qw") ? as<double>(data["Qw"]) : 0.0;
  D.Z1 = data.containsElementNamed("Z1") && as<bool>(data["Z1"]);
  if (data.containsElementNamed("Xtb") && !Rf_isNull(data["Xtb"])) {
    IntegerMatrix Xt = data["Xtb"];
    D.nt = Xt.nrow();
    size_t nt = (size_t)D.nt * D.p;
    if (D.wide) D.Xt16.resize(nt); else D.Xt8.resize(nt);
    for (size_t t = 0; t < nt; ++t) {
      int v = Xt[t];
      if (v < 0 || v > D.C[t / D.nt]) stop("test bin index out of range");
      if (D.wide) D.Xt16[t] = (uint16_t)v; else D.Xt8[t] = (uint8_t)v;
    }
  }
  int tableMax = data.containsElementNamed("tableMax") ? as<int>(data["tableMax"]) : (1 << 22);
  prepareData(D, tableMax);
}

static Params fillParams(const List& pr) {
  Params P;
  P.Mmax = as<int>(pr["Mmax"]);
  P.aTheta = as<double>(pr["a_theta"]); P.bTheta = as<double>(pr["b_theta"]);
  P.alpha = as<double>(pr["alpha"]); P.beta = as<double>(pr["beta"]);
  P.sigmaMu2 = as<double>(pr["sigma_mu2"]);
  P.nu = as<double>(pr["nu"]); P.lambda = as<double>(pr["lambda"]);
  P.fixedTau = as<bool>(pr["fixed_tau"]); P.tau2fixed = as<double>(pr["tau2_fixed"]);
  NumericVector rho = pr["rho"];
  if (rho.size() != 3 && rho.size() != 4) stop("rho must have length 4 (grow, prune, change, redraw) or 3 (redraw off)");
  P.rhoG = rho[0]; P.rhoP = rho[1]; P.rhoC = rho[2]; P.rhoQ = rho.size() > 3 ? (double)rho[3] : 0.0;
  if (pr.containsElementNamed("intercept")) P.intercept = as<bool>(pr["intercept"]);
  if (pr.containsElementNamed("sigma_int2")) P.sigmaInt2 = as<double>(pr["sigma_int2"]);
  if (pr.containsElementNamed("H_T")) P.HT = as<int>(pr["H_T"]);
  if (pr.containsElementNamed("fused")) P.fused = as<bool>(pr["fused"]);
  P.omega = as<double>(pr["omega"]); P.H = as<int>(pr["H"]);
  P.omegaP = as<double>(pr["omega_p"]); P.Hp = as<int>(pr["H_p"]); P.epsP = as<double>(pr["eps_p"]);
  if (pr.containsElementNamed("H_S")) P.HS = as<int>(pr["H_S"]);
  if (pr.containsElementNamed("omega_g")) P.omegaG = as<double>(pr["omega_g"]);
  if (pr.containsElementNamed("H_A")) P.HA = as<int>(pr["H_A"]);
  if (pr.containsElementNamed("H_I_sweep")) P.HIsweep = as<double>(pr["H_I_sweep"]);
  if (pr.containsElementNamed("warm_sweeps")) P.warmSweeps = as<int>(pr["warm_sweeps"]);
  P.likOff = as<bool>(pr["lik_off"]); P.geweke = as<bool>(pr["geweke"]);
  P.sigmaFixed = as<bool>(pr["sigma_fixed"]);
  P.sigma2init = as<double>(pr["sigma2_init"]);
  P.Minit = as<int>(pr["M_init"]);
  if (pr.containsElementNamed("debug_check")) P.debugCheck = as<bool>(pr["debug_check"]);
  if (pr.containsElementNamed("rb")) P.rb = as<bool>(pr["rb"]);
  if (pr.containsElementNamed("rb_mask")) P.rbMask = as<int>(pr["rb_mask"]);
  if (pr.containsElementNamed("rb_b")) P.rbB = as<int>(pr["rb_b"]);
  if (P.rbB < 1) stop("rb.b must be >= 1");
  if (pr.containsElementNamed("profile")) P.profile = as<bool>(pr["profile"]);
  if (pr.containsElementNamed("lazy_death")) P.lazyDeath = as<bool>(pr["lazy_death"]);
  // optional kernels (not in the paper); absent = off
  if (pr.containsElementNamed("g_refresh")) P.gRefresh = as<int>(pr["g_refresh"]);
  if (pr.containsElementNamed("g_refresh_k")) P.gRefreshK = as<int>(pr["g_refresh_k"]);
  if (pr.containsElementNamed("init_prior")) P.initPrior = as<bool>(pr["init_prior"]);
  if (P.gRefresh < 0 || P.gRefreshK < 0) stop("g_refresh and g_refresh_k must be >= 0");
  if (!(P.omega > 0 && P.omega <= 1)) stop("omega must lie in (0,1]");
  if (!(P.omegaP > 0 && P.omegaP < 1)) stop("omega_p must lie in (0,1)");
  if (!(P.omegaG >= 0 && P.omegaG <= 1)) stop("omega_g must lie in [0,1]");
  // eps_p = 0 (coin always on) is allowed for testing only;
  // Prop. Sweep's ergodicity argument needs eps_p > 0.
  if (!(P.epsP >= 0 && P.epsP <= 1)) stop("eps_p must lie in [0,1]");
  if (!(P.alpha > 0 && P.alpha < 1)) stop("alpha must lie in (0,1)");
  if (P.H < 0 || P.Hp < 0 || P.HS < 0 || P.HA < 0) stop("H, H_S, H_p and H_A must be >= 0");
  if (P.HT < 1) stop("H.T must be >= 1");
  if (P.rhoG <= 0 || P.rhoP <= 0 || P.rhoC < 0 || P.rhoQ < 0) stop("rho: grow and prune probabilities must be > 0, change and redraw >= 0");
  if (std::fabs(P.rhoG + P.rhoP + P.rhoC + P.rhoQ - 1.0) > 1e-12) stop("rho must sum to 1");
  return P;
}

// ---------------------------------------------------------------------------
// Stored ensembles: per stored draw, the trees in slot order; per tree, the
// nodes in breadth-first order with local child indices (-1 at leaves).
// ---------------------------------------------------------------------------
struct EnsStore {
  std::vector<int> drawStart, treeStart, var, cut, left, right;
  std::vector<double> mu;
  void addTree(const Tree& T) {
    treeStart.push_back((int)var.size());
    std::vector<int> order(1, 0), loc(T.nd.size(), -1);
    loc[0] = 0;
    for (size_t q = 0; q < order.size(); ++q) {
      const Node& e = T.nd[order[q]];
      if (e.left >= 0) {
        loc[e.left] = (int)order.size(); order.push_back(e.left);
        loc[e.right] = (int)order.size(); order.push_back(e.right);
      }
    }
    for (int k : order) {
      const Node& e = T.nd[k];
      var.push_back(e.left >= 0 ? e.var : -1); cut.push_back(e.left >= 0 ? e.cut : -1);
      left.push_back(e.left >= 0 ? loc[e.left] : -1); right.push_back(e.left >= 0 ? loc[e.right] : -1);
      mu.push_back(e.left >= 0 ? 0.0 : e.mu);
    }
  }
  List toList() {
    drawStart.push_back((int)treeStart.size());
    treeStart.push_back((int)var.size());
    return List::create(_["draw_start"] = wrap(drawStart), _["tree_start"] = wrap(treeStart),
                        _["var"] = wrap(var), _["cut"] = wrap(cut), _["left"] = wrap(left),
                        _["right"] = wrap(right), _["mu"] = wrap(mu));
  }
};

// [[Rcpp::export(.ts_run)]]
List ts_run(List data, List params, NumericVector Yc, int n_burn, int n_keep, int thin,
            bool store_train, bool store_test, bool store_w, bool verbose) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  if (Yc.size() != D.n) stop("length(Yc) != number of rows");
  const bool storeTrees = params.containsElementNamed("store_trees") && as<bool>(params["store_trees"]);
  const long nPost = (long)n_keep * thin;
  P.rbNB = (int)std::max(1L, (nPost + P.rbB - 1) / P.rbB);      // N_RB = ceil((Q - B) / b_RB)
  Sampler S(D, P);
  int Minit = P.Minit >= 0 ? P.Minit
              : (int)std::ceil((double)P.Mmax * P.aTheta / (P.aTheta + P.bTheta) - 1e-12);
  Minit = std::min(Minit, P.Mmax);
  S.init(Yc.begin(), Minit, P.sigma2init);
  if (P.initPrior) S.initFromPrior();

  const int n = D.n, nt = D.nt;
  long total = (long)n_burn + (long)n_keep * thin;
  NumericMatrix ftr(store_train ? n_keep : 0, store_train ? n : 0);
  NumericMatrix fte(store_test && nt > 0 ? n_keep : 0, store_test && nt > 0 ? nt : 0);
  IntegerMatrix Wm(store_w ? n_keep : 0, store_w ? P.Mmax : 0);
  NumericVector sig2(n_keep), mu0v(n_keep), theta(n_keep), Smu(n_keep), llk(n_keep), gmean(n_keep);
  IntegerVector gmaxv(n_keep), dmaxv(n_keep);
  IntegerVector Mk(n_keep), Nl(n_keep), Mtrace(total), Ns(n_keep);
  const int KH = 64;
  NumericVector leafHist(KH), depthHist(KH);
  std::vector<double> pred(nt);
  std::vector<int> lab(P.Mmax);
  EnsStore ES;
  auto t0 = std::chrono::steady_clock::now();
  int kpos = 0;
  std::vector<double> timeTrace; timeTrace.reserve((size_t)(total / 1000 + 1));
  // ---- replica exchange (C): temperatures 1 = beta_0 > ... > beta_{K-1} >= 0 -------------------
  // Each replica object is a persistent complete state (trees, leaves, G, sigma^2); a swap exchanges the
  // temperatures of two neighbouring states, which is the complete-state swap of the replica-exchange kernel.
  // Swaps after every round of sweeps, neighbouring pairs (k, k+1) with k of the round's parity (fixed
  // deterministic even/odd schedule; each swap is invariant).  Draws are recorded from the state at beta = 1.
  std::vector<double> betas(1, 1.0);
  if (params.containsElementNamed("pt_betas") && !Rf_isNull(params["pt_betas"])) {
    NumericVector b = params["pt_betas"]; betas.assign(b.begin(), b.end());
  }
  const int KT = (int)betas.size();
  if (KT < 1 || betas[0] != 1.0) stop("pt_betas must start at 1");
  for (int k = 1; k < KT; ++k) if (!(betas[k] < betas[k - 1]) || betas[k] < 0) stop("pt_betas must be strictly decreasing and >= 0");
  std::vector<std::unique_ptr<Sampler>> extra;
  std::vector<Sampler*> reps(1, &S);
  for (int k = 1; k < KT; ++k) { extra.emplace_back(new Sampler(D, P)); extra.back()->init(Yc.begin(), Minit, P.sigma2init);
    if (P.initPrior) extra.back()->initFromPrior(); reps.push_back(extra.back().get()); }
  std::vector<int> slot(KT), tempOf(KT), lastEnd(KT, -1), roundTrips(KT, 0);
  std::vector<double> swAtt(std::max(0, KT - 1), 0.0), swAcc(std::max(0, KT - 1), 0.0);
  for (int k = 0; k < KT; ++k) { slot[k] = k; tempOf[k] = k; if (KT > 1) reps[k]->setBeta(betas[k]); }
  if (KT > 1) { lastEnd[0] = 0; lastEnd[KT - 1] = 1; }
  IntegerMatrix ptM(KT > 1 ? total : 0, KT > 1 ? KT : 0);
  NumericMatrix ptS2(KT > 1 ? total : 0, KT > 1 ? KT : 0);
  IntegerVector ptCold(KT > 1 ? total : 0);
  Sampler* Cp = &S;
  for (long q = 1; q <= total; ++q) {
    // RB accumulators of batch ceil((q - B) / b_RB) for q > B (Algorithm 1)
    S.rbSweep = q; S.rbBatch = (q > n_burn) ? (int)((q - n_burn - 1) / P.rbB) : -1;
    for (Sampler* r : reps) r->sweep();
    if (KT > 1) {
      for (int k = (int)(q % 2); k + 1 < KT; k += 2) {
        const int a = slot[k], b = slot[k + 1];
        const double la = reps[a]->logLik(), lb = reps[b]->logLik();
        swAtt[k] += 1;
        if (std::log(unif()) < (betas[k] - betas[k + 1]) * (lb - la)) {
          swAcc[k] += 1;
          slot[k] = b; slot[k + 1] = a; tempOf[a] = k + 1; tempOf[b] = k;
          reps[a]->setBeta(betas[k + 1]); reps[b]->setBeta(betas[k]);
        }
      }
      for (int i = 0; i < KT; ++i) {            // round trips: cold -> hottest -> cold
        if (tempOf[i] == KT - 1) lastEnd[i] = 1;
        else if (tempOf[i] == 0) { if (lastEnd[i] == 1) roundTrips[i] += 1; lastEnd[i] = 0; }
      }
      for (int k = 0; k < KT; ++k) { ptM(q - 1, k) = (int)reps[slot[k]]->ens.size(); ptS2(q - 1, k) = reps[slot[k]]->sTrue; }
      ptCold[q - 1] = slot[0];
      Cp = reps[slot[0]];
    }
    int M = (int)Cp->ens.size();
    Mtrace[q - 1] = M;
    double th = R::rbeta(P.aTheta + M, P.bTheta + P.Mmax - M);   // (iv) reporting only
    if (q > n_burn && ((q - n_burn) % thin) == 0) {
      auto ts0 = std::chrono::steady_clock::now();
      if (store_train) for (int i = 0; i < n; ++i) ftr(kpos, i) = Cp->Ycls[i] - Cp->R[i] + Cp->mu0;   // mu0 + trees
      if (store_test && nt > 0) {
        std::fill(pred.begin(), pred.end(), 0.0);
        Cp->predictTest(pred.data());
        for (int i = 0; i < nt; ++i) fte(kpos, i) = pred[i] + Cp->mu0;
      }
      if (store_w) {       // uniformly random M-subset of labels (Prop. Collapsed)
        std::iota(lab.begin(), lab.end(), 0);
        for (int r = 0; r < M; ++r) { int s = r + unifInt(P.Mmax - r); std::swap(lab[r], lab[s]); Wm(kpos, lab[r]) = 1; }
      }
      if (storeTrees) { ES.drawStart.push_back((int)ES.treeStart.size()); for (Tree* t : Cp->ens) ES.addTree(*t); }
      sig2[kpos] = (KT > 1) ? Cp->sTrue : Cp->sigma2; theta[kpos] = th; Mk[kpos] = M; mu0v[kpos] = Cp->mu0;
      Cp->recomputeTotals(); Nl[kpos] = (int)Cp->Nleaf; Smu[kpos] = Cp->Smu;
      int nst = 0;
      for (Tree* t : Cp->ens) { nst += t->isStump(); leafHist[std::min(t->K, KH - 1)] += 1; depthHist[std::min(t->depthMax(), KH - 1)] += 1; }
      Ns[kpos] = nst;
      { long gm; gmean[kpos] = Cp->meanG(gm); gmaxv[kpos] = (int)gm; int dm = 0; for (Tree* t : Cp->ens) dm = std::max(dm, t->depthMax()); dmaxv[kpos] = dm;
        llk[kpos] = Cp->logLik(); }
      ++kpos;
      if (P.profile) S.tsec[K_STORE] += std::chrono::duration<double>(std::chrono::steady_clock::now() - ts0).count();
    }
    if (q % 1000 == 0)            // elapsed seconds at every 1000th sweep (checkpoint timing; no RNG)
      timeTrace.push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    if (q % 100 == 0) {
      Rcpp::checkUserInterrupt();
      if (verbose) Rcpp::Rcout << "  iter " << q << " / " << total << "  M = " << M
                               << "  sigma = " << std::sqrt((KT > 1) ? Cp->sTrue : Cp->sigma2) << "\n";
    }
  }
  double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  NumericVector counts(C_NCOUNT);
  CharacterVector cn(C_NCOUNT);
  for (int c = 0; c < C_NCOUNT; ++c) { counts[c] = 0; for (Sampler* r : reps) counts[c] += r->cnt[c]; cn[c] = COUNT_NAMES[c]; }
  counts.attr("names") = cn;
  NumericVector prof = NumericVector::create(_["backfit"] = S.tsec[K_BACKFIT], _["birth_death"] = S.tsec[K_BD],
                                             _["partner"] = S.tsec[K_PARTNER], _["absorb_extract"] = S.tsec[K_AE],
                                             _["sigma"] = S.tsec[K_SIGMA], _["store_predict"] = S.tsec[K_STORE]);
  List out = List::create(
    _["f_train"] = ftr, _["f_test"] = fte, _["w"] = Wm,
    _["sigma2"] = sig2, _["theta"] = theta, _["M"] = Mk, _["M_trace"] = Mtrace,
    _["Nleaf"] = Nl, _["Smu"] = Smu, _["n_stumps"] = Ns, _["leaf_hist"] = leafHist, _["depth_hist"] = depthHist,
    _["counts"] = counts, _["seconds"] = secs, _["profile"] = prof,
    _["n_rules_root"] = D.nrules, _["n_valid_root"] = D.nvalid, _["table"] = D.haveTable, _["Z1"] = D.Z1,
    _["debug"] = NumericVector::create(_["max_R_err"] = S.dbg[0], _["segment_errs"] = S.dbg[1],
                                       _["struct_errs"] = S.dbg[2], _["Smu_err"] = S.dbg[3],
                                       _["Nleaf_err"] = S.dbg[4], _["S_cache_err"] = S.dbg[5],
                                       _["scan_R_err"] = S.dbg[6], _["scan_partner_err"] = S.dbg[7]));
  out["time_trace"] = NumericVector(timeTrace.begin(), timeTrace.end());
  out["mu0"] = mu0v;
  out["loglik"] = llk; out["G_mean"] = gmean; out["G_max"] = gmaxv; out["depth_max"] = dmaxv;
  if (KT > 1) {
    NumericMatrix cr(KT, C_NCOUNT);
    for (int i = 0; i < KT; ++i) for (int c = 0; c < C_NCOUNT; ++c) cr(i, c) = reps[i]->cnt[c];
    out["pt"] = List::create(_["betas"] = wrap(betas), _["swap_attempts"] = wrap(swAtt), _["swap_accepts"] = wrap(swAcc),
                             _["round_trips"] = wrap(roundTrips), _["M_by_temp"] = ptM, _["s2_by_temp"] = ptS2,
                             _["cold_state"] = ptCold, _["counts_by_state"] = cr);
  }
  if (storeTrees) out["trees"] = ES.toList();
  if (P.rb) {       // accumulators [App. C], arrays group x level (0..Mmax+1) x batch
    int L = P.Mmax + 2, NB = P.rbNB;
    IntegerVector dims = IntegerVector::create(RB_NG, L, NB);
    auto arr = [&](const std::vector<double>& v) {
      NumericVector a(RB_NG * L * NB);
      for (int b = 0; b < NB; ++b) for (int g = 0; g < RB_NG; ++g) for (int k = 0; k < L; ++k)
        a[g + RB_NG * (k + L * b)] = v[((size_t)b * RB_NG + g) * L + k];
      a.attr("dim") = dims; return a;
    };
    out["rb"] = List::create(_["S_b"] = arr(S.rbSB), _["n_b"] = arr(S.rbNB), _["v_b"] = arr(S.rbVB),
                             _["S_d"] = arr(S.rbSD), _["n_d"] = arr(S.rbND), _["v_d"] = arr(S.rbVD),
                             _["mask"] = P.rbMask, _["b_RB"] = P.rbB, _["N_RB"] = NB);
  }
  return out;
}

// Predictions of stored ensembles at a binned design (without the Ybar shift)
// [[Rcpp::export(.ts_predict_trees)]]
NumericMatrix ts_predict_trees(List trees, IntegerMatrix Xb) {
  IntegerVector ds = trees["draw_start"], ts = trees["tree_start"], var = trees["var"], cut = trees["cut"],
                lf = trees["left"], rt = trees["right"];
  NumericVector mu = trees["mu"];
  int nd = ds.size() - 1, nt = Xb.nrow();
  NumericMatrix out(nd, nt);
  for (int d = 0; d < nd; ++d) {
    for (int t = ds[d]; t < ds[d + 1]; ++t) {
      int base = ts[t];
      for (int i = 0; i < nt; ++i) {
        int k = 0;
        while (lf[base + k] >= 0) k = (Xb(i, var[base + k]) < cut[base + k]) ? lf[base + k] : rt[base + k];
        out(d, i) += mu[base + k];
      }
    }
  }
  return out;
}

// ---------------------------------------------------------------------------
// Test hooks: build a state from R and evaluate one acceptance ratio with the
// same member functions the chain uses.
// Tree spec: list(var, cut, left, right, mu), 0-based child indices, node 0 root.
// ---------------------------------------------------------------------------
static void buildFromSpec(Sampler& S, Tree& T, const List& spec, std::vector<int>& map) {
  IntegerVector var = spec["var"], cut = spec["cut"], left = spec["left"], right = spec["right"];
  NumericVector mu = spec["mu"];
  int nn = var.size();
  map.assign(nn, -1);
  T.resetStump(S.n, S.nt, S.W, (int)S.D.V0.size());
  map[0] = 0;
  std::vector<int> stack(1, 0);
  while (!stack.empty()) {
    int k = stack.back(); stack.pop_back();
    int id = map[k];
    if (left[k] >= 0) {
      if (!dividesNode(T.nd, S.D, id, var[k], cut[k])) stop("spec rule not available at its node (range)");
      structSplit(T.nd, S.D, id, var[k], cut[k]); T.K += 1;
      map[left[k]] = T.nd[id].left; map[right[k]] = T.nd[id].right;
      stack.push_back(left[k]); stack.push_back(right[k]);
    }
  }
  if (!S.routeTrain(T)) stop("spec tree is not in A_X (a leaf holds fewer than n_min observations)");
  S.routeTest(T);
  for (int k = 0; k < nn; ++k) if (left[k] < 0) { T.nd[map[k]].mu = mu[k]; T.nd[map[k]].muR = 0; }
}
static void buildState(Sampler& S, const List& state, std::vector<std::vector<int>>& maps) {
  NumericVector Yc = state["Yc"];
  List trees = state["trees"];
  S.init(Yc.begin(), 0, as<double>(state["sigma2"]));
  maps.resize(trees.size());
  for (int m = 0; m < trees.size(); ++m) {
    Tree* t = S.getTree(); buildFromSpec(S, *t, trees[m], maps[m]); S.addTreeInit(t);
    if (!Rf_isNull(state["G"])) { IntegerVector G = state["G"]; t->G = G[m]; }
  }
  S.rebuildS();
}
static int classifySpec(const Data& D, const List& spec, int& rule) {
  IntegerVector left = spec["left"], var = spec["var"], cut = spec["cut"];
  rule = -1;
  if (left[0] < 0) return STUMP;
  IntegerVector right = spec["right"];
  if (left[left[0]] < 0 && left[right[0]] < 0) { rule = D.ruleIndex(var[0], cut[0]); return SINGLE; }
  return DEEP;
}

// [[Rcpp::export(.ts_test_ratio)]]
double ts_test_ratio(List data, List params, List state, List move) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  std::string type = as<std::string>(move["type"]);
  int Mcur = (int)S.ens.size();
  if (type == "grow" || type == "prune" || type == "change") {
    int m = as<int>(move["tree"]);
    Tree& T = *S.ens[m];
    S.prepareVisit(T);
    int eta = maps[m][as<int>(move["node"])];
    double t2 = S.tau2(Mcur), sL, sR, cL; int a, b;
    if (type == "grow") return S.growLogA(T, eta, as<int>(move["var"]), as<int>(move["cut"]), t2, sL, sR);
    if (type == "prune") return S.pruneLogA(T, eta, t2);
    return S.changeLogA(T, eta, as<int>(move["var"]), as<int>(move["cut"]), t2, cL, sL, sR, a, b);
  }
  if (type == "birth") {
    List ts = move["Tstar"]; int rule; int kind = classifySpec(D, ts, rule);
    std::vector<int> mp;
    if (kind == SINGLE && !D.valid[rule]) return R_NegInf;
    if (kind == DEEP) buildFromSpec(S, *S.scratch, ts, mp);
    return S.birthLogR(kind, rule, S.scratch);
  }
  if (type == "death") { double st; return S.deathLogR(as<int>(move["u"]), st); }
  if (type == "pbirth") {
    List ts = move["Tstar"]; int rule; int kind = classifySpec(D, ts, rule);
    std::vector<int> mp;
    if (kind != STUMP) buildFromSpec(S, *S.scratch, ts, mp);
    return S.partnerBirthLogR(as<int>(move["m"]), kind, kind == STUMP ? nullptr : S.scratch);
  }
  if (type == "pdeath") { int pm; return S.partnerDeathLogR(as<int>(move["u"]), as<int>(move["m"]), pm); }
  if (type == "ungraft") {       // log r^G_M(x, m, rho), rho = (var, cut) must lie in F(T_m)
    int m = as<int>(move["m"]), j = as<int>(move["var"]), l = as<int>(move["cut"]);
    int nF = S.computeF(S.ens[m]->nd);
    for (int q = 0; q < nF; ++q) if (S.fJ[q] == j && S.fL[q] == l) return S.ungraftLogR(m, q);
    stop("rule not in F(T_m)");
  }
  if (type == "graft") {         // log r^G_M(x, m, rho) evaluated from x' (the death uses its negative)
    int pm; double lr;
    if (!S.graftLogR(as<int>(move["u"]), as<int>(move["m"]), pm, lr)) return NA_REAL;
    return lr;
  }
  if (type == "extract") {       // log r^A_M(x, m, eta), eta a separable node (spec index)
    int m = as<int>(move["m"]); Tree& T = *S.ens[m];
    int eta = maps[m][as<int>(move["node"])];
    collectLeaves(T.nd, S.fLeaves); collectN(T.nd, S.fN);
    int ns = S.computeNsep(T.nd);
    bool ok = false; for (int k : S.sepNodes) ok |= (k == eta);
    if (!ok) stop("node is not separable");
    return S.aeLogR(T.nd, eta, ns, Mcur, (double)(S.Nleaf - T.K), S.Smu - T.sumMu2());
  }
  if (type == "absorb") {        // log r^A_M(x, m, eta) evaluated from x'
    int u = as<int>(move["u"]), m = as<int>(move["m"]);
    int pm = (m == u) ? Mcur - 1 : m, eta; double lr;
    if (!S.absorbLogR(u, pm, eta, lr)) return NA_REAL;
    return lr;
  }
  if (type == "F") {             // |F(T_m)|
    return (double)S.computeF(S.ens[as<int>(move["m"])]->nd);
  }
  if (type == "Nsep") {
    Tree& T = *S.ens[as<int>(move["m"])];
    collectLeaves(T.nd, S.fLeaves); collectN(T.nd, S.fN);
    return (double)S.computeNsep(T.nd);
  }
  stop("unknown move type");
  return 0;
}

// Apply one full kernel step of the given type to a state built from R and
// return the resulting state (for invariance tests of single kernels).
// [[Rcpp::export(.ts_test_step)]]
List ts_test_step(List data, List params, List state, std::string type, int reps) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  for (int r = 0; r < reps; ++r) {
    if (type == "ae") { if (unif() < 0.5) S.extractStep(); else S.absorbStep(); }
    else if (type == "gu") { if (S.ens.empty()) continue; if (unif() < 0.5) S.ungraftStep(); else S.graftStep(); }
    else if (type == "plain") { if (S.ens.empty()) continue; if (unif() < 0.5) S.partnerBirth(); else S.partnerDeath(); }
    else if (type == "bd") { int M = (int)S.ens.size(); if (unif() < S.rhoB(M)) S.birthStep(); else S.deathStep(); }
    else if (type == "sweep") S.sweep();
    else if (type == "ar") S.auxRefresh();               // A
    else stop("unknown step type");
    if (type != "sweep") { S.foldD(); S.recomputeTotals(); }
  }
  S.debugVerify();
  int M = (int)S.ens.size();
  IntegerVector K(M), G(M), single(M);
  NumericVector f(D.n);
  for (int m = 0; m < M; ++m) {
    const Tree& T = *S.ens[m]; K[m] = T.K; G[m] = (int)T.G; single[m] = T.isSingle();
    for (const Node& e : T.nd) if (e.used && e.left < 0) for (int t = e.begin; t < e.end; ++t) f[T.perm[t]] += e.mu;
  }
  NumericVector counts(C_NCOUNT);
  for (int c = 0; c < C_NCOUNT; ++c) counts[c] = S.cnt[c];
  return List::create(_["M"] = M, _["K"] = K, _["G"] = G, _["single"] = single, _["f"] = f,
                      _["Smu"] = S.Smu, _["counts"] = counts,
                      _["debug"] = NumericVector(S.dbg, S.dbg + 8));
}

// Root precomputation, exposed for tests
// [[Rcpp::export(.ts_test_root)]]
List ts_test_root(List data) {
  Data D; fillData(D, data);
  IntegerMatrix tab(D.haveTable ? D.nrules : 0, D.haveTable ? D.nbins : 0);
  if (D.haveTable) for (int r = 0; r < D.nrules; ++r) for (int b = 0; b < D.nbins; ++b) tab(r, b) = D.table[(size_t)r * D.nbins + b];
  return List::create(_["j"] = wrap(D.ruleJ), _["l"] = wrap(D.ruleL), _["nL"] = wrap(D.ruleNL),
                      _["logGamma"] = wrap(D.logGamma), _["logPiSingle"] = wrap(D.logPiSingle),
                      _["valid"] = wrap(std::vector<int>(D.valid.begin(), D.valid.end())),
                      _["V0"] = wrap(D.V0), _["table"] = tab, _["wide"] = D.wide, _["Z1"] = D.Z1);
}

// q_S weights and log Z_S at a residual vector (for tests of the cache).
// [[Rcpp::export(.ts_test_qs)]]
List ts_test_qs(List data, List params, NumericVector Rv, double sigma2, int M) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  S.init(Rv.begin(), 0, sigma2);
  S.rebuildS();
  double lz = S.computeQS(S.S.data(), S.SigmaR, S.tau2(M + 1), S.qsLogPsi.data(), S.qsSL.data(), S.qsLogXi.data());
  return List::create(_["logZ"] = lz, _["logPsi"] = wrap(S.qsLogPsi), _["logXi"] = wrap(S.qsLogXi),
                      _["S"] = wrap(S.S));
}

// Draws from pi^R with LazyPriorTree: kind, number of leaves, depth, validity
// [[Rcpp::export(.ts_test_lazy_prior)]]
List ts_test_lazy_prior(List data, List params, int ndraw) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  NumericVector z(D.n);
  S.init(z.begin(), 0, 1.0);
  IntegerVector K(ndraw), dep(ndraw), kind(ndraw), valid(ndraw);
  for (int d = 0; d < ndraw; ++d) {
    int rule; int kd = S.lazyPriorTree(rule, *S.scratch);
    kind[d] = kd;
    if (kd == STUMP) { K[d] = 1; dep[d] = 0; valid[d] = 1; }
    else if (kd == SINGLE) { K[d] = 2; dep[d] = 1; valid[d] = D.valid[rule]; }
    else { K[d] = S.scratch->K; dep[d] = S.scratch->depthMax(); valid[d] = S.routeTrain(*S.scratch); }
  }
  return List::create(_["K"] = K, _["depth"] = dep, _["kind"] = kind, _["valid"] = valid);
}

// GeomCount draws [App. C]
// [[Rcpp::export(.ts_test_geomcount)]]
IntegerVector ts_test_geomcount(List data, List params, int ndraw) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  NumericVector z(D.n);
  S.init(z.begin(), 0, 1.0);
  IntegerVector out(ndraw);
  for (int d = 0; d < ndraw; ++d) out[d] = (int)S.geomCount();
  return out;
}

// DrawRule frequencies at node `node` (spec index) of a spec tree
// [[Rcpp::export(.ts_test_drawrule)]]
IntegerMatrix ts_test_drawrule(List data, List params, List spec, int node, int ndraw) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  NumericVector z(D.n);
  S.init(z.begin(), 0, 1.0);
  std::vector<int> mp;
  buildFromSpec(S, *S.scratch, spec, mp);
  int k = mp[node];
  IntegerMatrix out(ndraw, 2);
  for (int d = 0; d < ndraw; ++d) { int j, l; S.drawRule(S.scratch->nd, k, j, l); out(d, 0) = j; out(d, 1) = l; }
  return out;
}

// ---------------------------------------------------------------------------
// Test hooks for the in-scan kernel [App. C]
// ---------------------------------------------------------------------------
// "sbirth" (partner m, 0-based) returns log r^S_M(x, m); "sdeath" (dying slot
// u, partner index m in del_u(x')) returns log r^S_M(del_u(x'), m).
// [[Rcpp::export(.ts_test_scan)]]
double ts_test_scan(List data, List params, List state, List move) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  std::string type = as<std::string>(move["type"]);
  int Mcur = (int)S.ens.size();
  auto stats = [&](Tree& T, double shift, std::vector<double>& nk, std::vector<double>& sk,
                   std::vector<double>& mk) {
    std::vector<int> L; collectLeaves(T.nd, L); S.trueSums(T, L);
    nk.clear(); sk.clear(); mk.clear();
    for (int k : L) { const Node& e = T.nd[k]; nk.push_back(e.cnt); sk.push_back(e.s + e.cnt * (e.mu + shift)); mk.push_back(e.mu); }
  };
  std::vector<double> nk, sk, mk;
  if (type == "sbirth") {
    int m = as<int>(move["m"]);
    stats(*S.ens[m], 0.0, nk, sk, mk);
    return S.scanLogR(Mcur, (int)nk.size(), nk.data(), sk.data(), mk.data());
  }
  if (type == "sdeath") {
    int u = as<int>(move["u"]), m = as<int>(move["m"]);
    if (!S.ens[u]->isStump()) stop("tree u must be a stump");
    if (m >= Mcur - 1) stop("need m < M' - 1 (0-based)");
    double cu = S.ens[u]->nd[0].mu;
    Tree& Q = (u != m) ? *S.ens[m] : *S.ens[Mcur - 1];
    stats(Q, cu, nk, sk, mk);
    S.Nleaf -= 1; S.Smu -= cu * cu;
    return S.scanLogR(Mcur - 1, (int)nk.size(), nk.data(), sk.data(), mk.data());
  }
  stop("unknown move type");
  return 0;
}

// Lemma PsiStump: closed-form log Psi_2 and ndraw joint draws of (mu, c)
// [[Rcpp::export(.ts_test_psistump)]]
List ts_test_psistump(NumericVector nk, NumericVector sk, double t2, double s2, int ndraw) {
  Data D; D.n = 1; D.p = 1; D.W = 1; D.C.assign(1, 0); D.X8.assign(1, 0); prepareData(D, 0);
  Params P; Sampler S(D, P); S.sigma2 = s2;
  int K = nk.size();
  double lp = S.logPsiStump(K, nk.begin(), sk.begin(), t2);
  NumericMatrix dr(ndraw, K + 1);
  std::vector<double> out(K);
  for (int d = 0; d < ndraw; ++d) {
    double c = S.drawStumpJoint(K, t2, out.data());
    for (int k = 0; k < K; ++k) dr(d, k) = out[k];
    dr(d, K) = c;
  }
  return List::create(_["logPsi2"] = lp, _["draws"] = dr);
}

// ---------------------------------------------------------------------------
// Test hooks for the redraw moves
// ---------------------------------------------------------------------------
// log w_eta(l') of Eq. CutGibbs for l' = lo+1..hi-1 at node `node` (spec index)
// of tree `tree` (0-based), computed by the kernel's own pass; and, if ndraw >
// 0, the cut-points l' of ndraw independent redraws from the same state
// together with a check of the re-partitioned segments against fresh routing.
// [[Rcpp::export(.ts_test_redraw)]]
List ts_test_redraw(List data, List params, List state, int tree, int node, int ndraw, bool fused) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  std::vector<double> lw; int lo = 0, hi = 0, var = -1;
  IntegerVector draws(ndraw); int segErr = 0; double sumErr = 0;
  for (int d = -1; d < ndraw; ++d) {
    Sampler S(D, P);
    std::vector<std::vector<int>> maps;
    buildState(S, state, maps);
    Tree& T = *S.ens[tree];
    int eta = maps[tree][node];
    if (T.nd[eta].left < 0 || T.nd[T.nd[eta].left].left >= 0 || T.nd[T.nd[eta].right].left >= 0)
      stop("node must have two leaf children");
    var = T.nd[eta].var; rangeOf(T.nd, eta, var, D.C[var], lo, hi);
    double t2 = S.tau2((int)S.ens.size());
    if (fused) { S.collectLists(T); S.sumsOutside(T, T.nd[eta].left, T.nd[eta].right); }
    else S.prepareVisit(T);
    if (d < 0) { S.cutRedraw(T, eta, t2, fused, &lw); continue; }
    S.cutRedraw(T, eta, t2, fused);
    draws[d] = T.nd[eta].cut;
    // segments and child statistics after the move against fresh routing
    const Node& e = T.nd[eta];
    for (int k : {e.left, e.right}) {
      const Node& x = T.nd[k]; double s = 0, c = 0;
      for (int t = x.begin; t < x.end; ++t) {
        int r = T.perm[t];
        if (S.routeRow(T.nd, r) != k) ++segErr;
        s += D.wt(r) * (S.R[r] - S.Doff + x.muR); c += D.wt(r);
      }
      for (int t = x.tbegin; t < x.tend; ++t) if (S.routeTestRow(T.nd, T.tperm[t]) != k) ++segErr;
      sumErr = std::max(sumErr, std::fabs(s - x.s)); sumErr = std::max(sumErr, std::fabs(c - x.cnt));
    }
  }
  NumericVector out(lw.begin(), lw.end());
  return List::create(_["logw"] = out, _["lo"] = lo, _["hi"] = hi, _["var"] = var, _["draws"] = draws,
                      _["seg_errs"] = segErr, _["sum_err"] = sumErr);
}

// One visit of tree `tree` (0-based) from a state built from R, with the fused
// or the unfused order; returns the leaf sums, leaf values and structure
// afterwards (call with the same seed for both orders).
// [[Rcpp::export(.ts_test_visit)]]
List ts_test_visit(List data, List params, List state, int tree, bool fused) {
  Data D; fillData(D, data);
  Params P = fillParams(params); P.fused = fused;
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  S.visitTree(tree);
  const Tree& T = *S.ens[tree];
  std::vector<double> s, mu, cntv; std::vector<int> var, cut;
  for (const Node& e : T.nd) {
    if (!e.used) continue;
    if (e.left < 0) { s.push_back(e.s); mu.push_back(e.mu); cntv.push_back(e.cnt); }
    else { var.push_back(e.var); cut.push_back(e.cut); }
  }
  NumericVector counts(C_NCOUNT);
  for (int c = 0; c < C_NCOUNT; ++c) counts[c] = S.cnt[c];
  counts.attr("names") = CharacterVector(COUNT_NAMES, COUNT_NAMES + C_NCOUNT);
  return List::create(_["s"] = wrap(s), _["mu"] = wrap(mu), _["cnt"] = wrap(cntv), _["var"] = wrap(var),
                      _["cut"] = wrap(cut), _["K"] = T.K, _["SigmaR"] = S.SigmaR, _["counts"] = counts);
}

// Decision and RB record of a death of slot u (0-based) for a given uniform U
// (App. C); lazy_death in params selects bound-first or direct.
// [[Rcpp::export(.ts_test_death_record)]]
List ts_test_death_record(List data, List params, List state, int u, double U) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  Tree* T = S.ens[u];
  int kind = T->isStump() ? STUMP : (T->isSingle() ? SINGLE : DEEP);
  double lr = 0, st = 0, rec = 0;
  double lrlo = (kind == SINGLE && D.haveR0()) ? S.deathLogRlowerSingle(*T) : NA_REAL;
  int dec = S.deathDecide(u, kind, std::log(U), lr, st, rec);
  double lrfull = S.deathLogR(u, st);
  return List::create(_["decision"] = dec, _["rec"] = rec, _["log_r"] = lrfull, _["log_r_lower"] = lrlo,
                      _["kind"] = kind, _["G"] = (double)T->G);
}

// ---------------------------------------------------------------------------
// Test hooks for the optional kernels.  Same member functions as the chain.
// ---------------------------------------------------------------------------
// log L(Y | x) of a state at its variance (the quantity used by the replica swap)
// [[Rcpp::export(.ts_test_loglik)]]
double ts_test_loglik(List data, List params, List state) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  S.flushDirty(); S.foldD();
  return S.logLik();
}

// reps successive exact auxiliary refreshes of one state (the refresh changes only G, so every draw
// is an independent draw of G given the ensemble): reps x M matrix of auxiliary counts.
// [[Rcpp::export(.ts_test_aux)]]
IntegerMatrix ts_test_aux(List data, List params, List state, int reps) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  const int M = (int)S.ens.size();
  IntegerMatrix G(reps, M);
  for (int r = 0; r < reps; ++r) { S.auxRefresh(); for (int m = 0; m < M; ++m) G(r, m) = (int)S.ens[m]->G; }
  return G;
}

// test hook: log weights of the internal cut-point redraw of tree m (0-based) at spec node
// `node` (0-based), over l' = lmin, lmin + 1, ...; constants in l' omitted
// [[Rcpp::export(.ts_test_ir_weights)]]
List ts_test_ir_weights(List data, List params, List state, int m, int node) {
  Data D; fillData(D, data);
  Params P = fillParams(params);
  Sampler S(D, P);
  std::vector<std::vector<int>> maps;
  buildState(S, state, maps);
  S.flushDirty();
  Tree& T = *S.ens[m];
  std::vector<double> lw; int lmin = -1;
  S.internalRedraw(T, S.tau2((int)S.ens.size()), maps[m][node], &lw, &lmin);
  return List::create(_["lmin"] = lmin, _["lw"] = wrap(lw));
}
