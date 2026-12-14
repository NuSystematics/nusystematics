#pragma once

/*
 * \file ArgonSpectralFunctionModel.hh
 *
 * \brief JLab-constrained argon spectral-function model P(p,E) and its parameter variations,
 *        used to build per-event weights w = P'(p,E)/P(p,E) at the struck nucleon's momentum p and
 *        removal energy E.
 *
 *  P(p,E) = sum_a S_a |phi_a(p)|^2 f_a(E) + P_corr(p,E)       (Jiang et al., PRD 105, 112002, Eqs. 5-6)
 *
 *  * Protons:  argon (e,e'p) fit, PRD 105, 112002 (arXiv:2203.01748), Table 7 (S_a) and Table 8
 *              (E_a, sigma_a), both "with priors"; Maxwell-Boltzmann-like line shape, Eq. (13).
 *  * Neutrons: titanium proton fit as a proxy for argon neutrons, PRD 107, 012005 (arXiv:2209.14108),
 *              Tables 5 and 6, "with priors"; Gaussian line shape.
 *  * phi_a(p): harmonic oscillator, b = 1.93 fm.              (APPROXIMATION)
 *  * P_corr:   Eq. (10) relative-momentum shape, E = E_thr + (A-2)/(A-1) p^2/2M, Gaussian smearing
 *              for c.m. motion.                              (APPROXIMATION of the Eq. (8) convolution)
 *  Total strength is fixed to 18 (p) / 22 (n), the normalisation of GENIE's pke40{p,n}_tot tables.
 *
 *  Knob definitions (the papers quote fitted parameters, not knobs; the choices below are ours):
 *    PeakPos           all E_a moved coherently by sigma * dE_a
 *    Width             all sigma_a moved coherently by sigma * dsigma_a (floor 0.5 MeV)
 *    CorrStrength      correlated strength S_corr moved by sigma * dS_corr
 *    CorrThreshold     correlated threshold E_thr moved by sigma * dE_thr
 *    DeepShellStrength strength moved from shallow to deep (1p, 1s) shells by sigma * (quadrature sum
 *                      of the deep-shell dS_a), total mean-field strength fixed
 *  The weight is set to 1 where the nominal density is below 1e-4 of its maximum, and clipped to [0, wmax].
 *
 *  GENIE CV -> JLab model: ratio of this model to GENIE's tabulated SF (bilinear interpolation of
 *  pke40{p,n}_tot.data), applied as a linear dial w = 1 + sigma (r - 1).
 *
 *  Units: MeV, MeV/c throughout.
 *  Reference implementation: sfweight/sf_model.py (Ar25+ technote).
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace nusyst {

class ArgonSpectralFunctionModel {
public:
  enum Species { kProton = 0, kNeutron = 1 };
  enum Knob { kPeakPos = 0, kWidth, kCorrStrength, kCorrThreshold, kDeepShellStrength, kNKnobs };

  static std::string KnobName(int k) {
    static const char *n[] = {"PeakPos", "Width", "CorrStrength", "CorrThreshold", "DeepShellStrength"};
    return n[k];
  }

  struct Orbital {
    std::string name;
    int n, l;
    double S, dS, E, dE, s, ds;
  };
  struct Params {
    std::vector<Orbital> orb; // S, E, s possibly varied
    double corrS, Ethr;
  };

  ArgonSpectralFunctionModel() {
    // name, n, l, S, dS, E [MeV], dE, sigma [MeV], dsigma
    fOrb[kProton] = {{"1d3/2", 1, 2, 0.89, 0.11, 12.53, 0.02, 1.9, 0.4},
                     {"2s1/2", 2, 0, 1.72, 0.15, 12.92, 0.02, 3.8, 0.8},
                     {"1d5/2", 1, 2, 3.52, 0.26, 18.23, 0.02, 9.2, 0.9},
                     {"1p1/2", 1, 1, 1.53, 0.21, 28.8, 0.7, 12.1, 1.0},
                     {"1p3/2", 1, 1, 3.07, 0.05, 33.0, 0.3, 9.3, 0.5},
                     {"1s1/2", 1, 0, 2.51, 0.05, 53.4, 1.1, 28.3, 2.2}};
    fCorr[kProton] = {3.77, 0.28, 24.1, 2.7};
    fOrb[kNeutron] = {{"1f7/2", 1, 3, 1.53, 0.25, 11.32, 0.10, 8.00, 5.57},
                      {"1d3/2", 1, 2, 2.79, 0.37, 12.30, 0.24, 7.00, 0.61},
                      {"2s1/2", 2, 0, 2.00, 0.11, 12.77, 0.25, 7.00, 3.76},
                      {"1d5/2", 1, 2, 2.25, 0.16, 15.86, 0.20, 2.17, 0.27},
                      {"1p1/2", 1, 1, 2.00, 0.20, 33.33, 0.60, 3.17, 0.45},
                      {"1p3/2", 1, 1, 2.90, 0.20, 39.69, 0.62, 5.52, 0.70},
                      {"1s1/2", 1, 0, 2.14, 0.10, 53.84, 1.86, 11.63, 1.90}};
    fCorr[kNeutron] = {4.71, 0.31, 25.20, 0.02};

    // normalisation of the Eq. (10) shape: trapezoid on [0, 1500] MeV/c, 3001 points (as the reference)
    double sum = 0, prev = 0;
    for (int i = 0; i <= 3000; ++i) {
      double p = 0.5 * i, v = 4 * M_PI * p * p * NRel(p);
      if (i > 0) sum += 0.5 * (v + prev) * 0.5;
      prev = v;
    }
    fNRelNorm = sum;

    for (int s = 0; s < 2; ++s) {
      fNominal[s] = Nominal(Species(s));
      double dmax = 0; // max of nominal density on p in [1,600] (300 pts), E in [0,200] (400 pts)
      for (int i = 0; i < 300; ++i)
        for (int j = 0; j < 400; ++j)
          dmax = std::max(dmax, Density(1 + i * 599. / 299, j * 200. / 399, fNominal[s], Species(s)));
      fDMax[s] = dmax;
    }
  }

  Params Nominal(Species sp) const {
    Params th;
    th.orb = fOrb[sp];
    th.corrS = fCorr[sp][0];
    th.Ethr = fCorr[sp][2];
    return th;
  }

  Params Vary(Species sp, Knob knob, double sigma) const {
    Params th = Nominal(sp);
    const auto &orb = fOrb[sp];
    for (size_t i = 0; i < orb.size(); ++i) {
      if (knob == kPeakPos) th.orb[i].E = orb[i].E + sigma * orb[i].dE;
      if (knob == kWidth) th.orb[i].s = std::max(orb[i].s + sigma * orb[i].ds, 0.5);
    }
    if (knob == kCorrStrength) th.corrS = fCorr[sp][0] + sigma * fCorr[sp][1];
    if (knob == kCorrThreshold) th.Ethr = fCorr[sp][2] + sigma * fCorr[sp][3];
    if (knob == kDeepShellStrength) {
      double dd2 = 0, Sd = 0, Ss = 0;
      for (const auto &o : orb) {
        if (IsDeep(o)) { dd2 += o.dS * o.dS; Sd += o.S; }
        else Ss += o.S;
      }
      double dd = sigma * std::sqrt(dd2);
      for (auto &o : th.orb) o.S *= IsDeep(o) ? (Sd + dd) / Sd : (Ss - dd) / Ss;
    }
    return th;
  }

  double Density(double p, double E, Params const &th, Species sp) const {
    double mf = 0, tot = th.corrS;
    for (const auto &o : th.orb) {
      mf += o.S * HOMom2(o.n, o.l, p) * Line(E, o.E, o.s, sp);
      tot += o.S;
    }
    return (mf + Corr(p, E, th.corrS, th.Ethr)) * (sp == kProton ? 18. : 22.) / tot;
  }

  /// w = P_{knob @ sigma}(p,E) / P_nominal(p,E)
  double Weight(double p, double E, Species sp, Knob knob, double sigma, double wmax = 5) const {
    double d0 = Density(p, E, fNominal[sp], sp);
    if (d0 < 1e-4 * fDMax[sp]) return 1;
    double d1 = Density(p, E, Vary(sp, knob, sigma), sp);
    return std::clamp(d1 / d0, 0., wmax);
  }

  // ---- GENIE CV table --------------------------------------------------------------------------
  /// Read pke40{p,n}_tot.data (header "nE nk / 0 0 / Emax kmax", then nk blocks: k, nE (E,P) pairs)
  void LoadGENIETable(Species sp, std::string const &fn) {
    std::ifstream f(fn);
    if (!f) throw std::runtime_error("[ERROR]: cannot open GENIE SF table " + fn);
    int nE, nk;
    double d;
    f >> nE >> nk >> d >> d >> d >> d;
    Table &t = fTab[sp];
    t.k.resize(nk);
    t.E.resize(nE);
    t.P.assign(size_t(nk) * nE, 0);
    for (int ik = 0; ik < nk; ++ik) {
      f >> t.k[ik];
      for (int iE = 0; iE < nE; ++iE) f >> t.E[iE] >> t.P[size_t(ik) * nE + iE];
    }
    if (!f) throw std::runtime_error("[ERROR]: failed to parse GENIE SF table " + fn);
    // threshold reference: max over E in [0,200] (2000 pts) at p = 150 MeV/c (as the reference)
    double gmax = 0;
    for (int j = 0; j < 2000; ++j) gmax = std::max(gmax, GENIEDensity(150, j * 200. / 1999, sp));
    t.gmax = gmax;
    t.loaded = true;
  }
  bool HasGENIETable(Species sp) const { return fTab[sp].loaded; }

  /// bilinear interpolation of the GENIE table, 0 outside its range
  double GENIEDensity(double p, double E, Species sp) const {
    const Table &t = fTab[sp];
    if (t.k.empty() || p < t.k.front() || p > t.k.back() || E < t.E.front() || E > t.E.back()) return 0;
    size_t i = std::min<size_t>(std::upper_bound(t.k.begin(), t.k.end(), p) - t.k.begin(), t.k.size() - 1) - 1;
    size_t j = std::min<size_t>(std::upper_bound(t.E.begin(), t.E.end(), E) - t.E.begin(), t.E.size() - 1) - 1;
    double u = (p - t.k[i]) / (t.k[i + 1] - t.k[i]), v = (E - t.E[j]) / (t.E[j + 1] - t.E[j]);
    size_t nE = t.E.size();
    return (1 - u) * (1 - v) * t.P[i * nE + j] + u * (1 - v) * t.P[(i + 1) * nE + j] +
           (1 - u) * v * t.P[i * nE + j + 1] + u * v * t.P[(i + 1) * nE + j + 1];
  }

  /// linear dial between GENIE's table (sigma = 0) and the JLab-fitted model (sigma = 1)
  double WeightGENIEToJLab(double p, double E, Species sp, double sigma, double wmax = 5) const {
    if (!fTab[sp].loaded) throw std::runtime_error("[ERROR]: GENIE SF table not loaded");
    double g = GENIEDensity(p, E, sp);
    double r = (g > 1e-4 * fTab[sp].gmax) ? Density(p, E, fNominal[sp], sp) / g : 1.;
    return std::clamp(1 + sigma * (r - 1), 0., wmax);
  }

private:
  static constexpr double kHbarC = 197.327; // MeV fm
  static constexpr double kMN = 938.9;      // MeV
  static constexpr int kA = 40;
  static constexpr double kBHO = 1.93 / kHbarC; // MeV^-1

  struct Table {
    std::vector<double> k, E, P;
    double gmax = 0;
    bool loaded = false;
  };

  std::array<std::vector<Orbital>, 2> fOrb;
  std::array<std::array<double, 4>, 2> fCorr; // S, dS, Ethr, dEthr
  std::array<Params, 2> fNominal;
  std::array<double, 2> fDMax;
  std::array<Table, 2> fTab;
  double fNRelNorm;

  static bool IsDeep(Orbital const &o) { return o.name[0] == '1' && (o.name[1] == 'p' || o.name[1] == 's'); }

  static double Laguerre(int n, double a, double x) {
    if (n == 0) return 1;
    double L0 = 1, L1 = 1 + a - x;
    for (int k = 1; k < n; ++k) {
      double L2 = ((2 * k + 1 + a - x) * L1 - (k + a) * L0) / (k + 1);
      L0 = L1;
      L1 = L2;
    }
    return L1;
  }

  /// |phi_nl(p)|^2 of a 3D harmonic oscillator, normalised with 4 pi p^2 dp
  static double HOMom2(int n, int l, double p) {
    double x = (p * kBHO) * (p * kBHO);
    int nr = n - 1;
    double lognorm = std::log(2.) + std::lgamma(nr + 1.) - std::lgamma(nr + l + 1.5) + 3 * std::log(kBHO);
    double L = Laguerre(nr, l + 0.5, x);
    return std::exp(lognorm) * std::pow(x, l) * L * L * std::exp(-x) / (4 * M_PI);
  }

  static double Line(double E, double Ea, double s, Species sp) {
    if (sp == kNeutron) return std::exp(-0.5 * std::pow((E - Ea) / s, 2)) / (std::sqrt(2 * M_PI) * s);
    double x = (E - Ea + s) / s; // Maxwell-Boltzmann-like, Eq. (13); peak at E = Ea
    return x > 0 ? 4 / (std::sqrt(M_PI) * s) * x * x * std::exp(-x * x) : 0.;
  }

  static double NRel(double p) {
    double pf = p / kHbarC; // fm^-1
    return 0.23444 * std::exp(-3.2272 * pf * pf) + 0.006989 * std::exp(-0.23308 * pf * pf);
  }

  double Corr(double p, double E, double S, double Ethr) const {
    double E0 = Ethr + double(kA - 2) / (kA - 1) * p * p / (2 * kMN);
    double sE = std::max(p * kHbarC * std::sqrt(1 / (2 * 0.98)) / kMN, 2.0);
    return S * NRel(p) / fNRelNorm * std::exp(-0.5 * std::pow((E - E0) / sE, 2)) / (std::sqrt(2 * M_PI) * sE);
  }
};

} // namespace nusyst
