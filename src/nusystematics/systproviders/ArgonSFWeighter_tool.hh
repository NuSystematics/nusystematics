#pragma once

#include "nusystematics/interface/IGENIESystProvider_tool.hh"
#include "nusystematics/responsecalculators/ArgonSpectralFunctionModel.hh"

#include <memory>
#include <string>
#include <vector>

/*
 * \class ArgonSFWeighter
 *
 * \brief Weights for the argon spectral function (removal energy and momentum of the struck nucleon),
 *        constrained by the JLab (e,e'p) shell-model fits. Alternative to the kinematic
 *        removal-energy shift: w = P'(p,E)/P(p,E) evaluated at the struck nucleon.
 *
 *  Parameters (any subset may be configured; variations are in units of the fit's 1 sigma):
 *    SF_PeakPos, SF_Width, SF_CorrStrength, SF_CorrThreshold, SF_DeepShellStrength
 *    SF_GENIEToJLab   linear dial from GENIE's tabulated SF (0) to the JLab-fitted model (1)
 *
 *  Applies to: 40Ar targets, QE/RES/DIS (CC and NC) with a struck proton or neutron.
 *  Not applied (w = 1): 2p2h (GENIE stores only an on-shell nucleon cluster), COH, other targets.
 *
 *  The removal energy is recovered from the struck nucleon's four-momentum,
 *    E = M_N - E_hit - p^2 / (2 M_rem),
 *  with M_rem the spectator remnant mass, since RemovalEnergy() is not persisted in CAF GENIE records.
 *
 *  See ArgonSpectralFunctionModel.hh for the model, references and knob definitions.
 *  Developed for the SBND Ar25+ knob set (GENIE AR25, SpectralFunc nuclear model).
 */
class ArgonSFWeighter : public nusyst::IGENIESystProvider_tool {
public:
  explicit ArgonSFWeighter(fhicl::ParameterSet const &);

  bool SetupResponseCalculator(fhicl::ParameterSet const &);
  fhicl::ParameterSet GetExtraToolOptions() { return tool_options; }
  systtools::SystMetaData BuildSystMetaData(fhicl::ParameterSet const &, systtools::paramId_t);
  systtools::event_unit_response_t GetEventResponse(genie::EventRecord const &);
  std::string AsString() { return "ArgonSFWeighter"; }

  /// struck-nucleon momentum [MeV/c] and recovered removal energy [MeV]; false if not applicable
  static bool GetStruckNucleon(genie::EventRecord const &, int &pdg, double &p, double &E);

private:
  fhicl::ParameterSet tool_options;
  std::unique_ptr<nusyst::ArgonSpectralFunctionModel> fModel;
  double fWMax = 5;
  int verbosity_level = 0;

  static const std::vector<std::string> &ParamNames();
  // per configured parameter: index into ParamNames() and into the SystMetaData
  std::vector<std::pair<int, size_t>> fParams;
};
