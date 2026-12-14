#pragma once

#include "nusystematics/interface/IGENIESystProvider_tool.hh"

#include "TH3.h"

#include <memory>
#include <string>
#include <vector>

/*
 * \class RESTemplateReweight
 *
 * \brief Shape-only (E_nu, |q|, q0) template reweighting of CC resonant events on 40Ar.
 *
 *  Built for the SBND Ar25+ knob set: the AR25 SpectralFunc nuclear model shifts RES lepton-side
 *  kinematics relative to AR23 (LFG) through the off-shell struck nucleon (same GENIE build,
 *  identical free-nucleon RES cross section). The template r(E_nu, q3, q0) = AR23/AR25 is normalised
 *  per E_nu bin, so it changes shapes only.
 *
 *  One parameter per configured template, linear dial: w = max(0, 1 + t (r - 1)); t = 1 -> target tune.
 *  Applies to: CC RES on 40Ar, neutrino species listed in the template entry. Other events: w = 1.
 *
 *  Configuration (FHiCL):
 *    <param>_variation_descriptor: "[...]"
 *    RESTemplateReweight_input_manifest: {
 *      input_file: "<path>"          # ROOT file, environment variables expanded
 *      inputs: [ { name: "<param>"  input_hist: "<TH3 name; axes x=E_nu, y=|q|, z=q0 [GeV]>"
 *                  nu_pdgs: [14] } ]
 *    }
 */
class RESTemplateReweight : public nusyst::IGENIESystProvider_tool {
public:
  explicit RESTemplateReweight(fhicl::ParameterSet const &);

  bool SetupResponseCalculator(fhicl::ParameterSet const &);
  fhicl::ParameterSet GetExtraToolOptions() { return tool_options; }
  systtools::SystMetaData BuildSystMetaData(fhicl::ParameterSet const &, systtools::paramId_t);
  systtools::event_unit_response_t GetEventResponse(genie::EventRecord const &);
  std::string AsString() { return "RESTemplateReweight"; }

private:
  struct Template {
    std::string name;
    size_t md_index;
    std::vector<int> nu_pdgs;
    std::unique_ptr<TH3> hist;
  };
  fhicl::ParameterSet tool_options;
  std::vector<Template> fTemplates;
  int verbosity_level = 0;
};
