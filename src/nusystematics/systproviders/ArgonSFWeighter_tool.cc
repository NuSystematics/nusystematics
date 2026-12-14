#include "nusystematics/systproviders/ArgonSFWeighter_tool.hh"
#include "nusystematics/utility/exceptions.hh"

#include "systematicstools/utility/FHiCLSystParamHeaderUtility.hh"

#include "Framework/GHEP/GHepParticle.h"
#include "Framework/GHEP/GHepStatus.h"
#include "Framework/ParticleData/PDGCodes.h"
#include "Framework/ParticleData/PDGLibrary.h"

#include "TSystem.h"

#include <cstdlib>
#include <iostream>

using namespace systtools;
using namespace nusyst;
using namespace fhicl;

namespace {
constexpr int kAr40 = 1000180400;
constexpr int kGENIEToJLab = ArgonSpectralFunctionModel::kNKnobs; // index after the five model knobs
} // namespace

const std::vector<std::string> &ArgonSFWeighter::ParamNames() {
  static const std::vector<std::string> n = {"SF_PeakPos",       "SF_Width",
                                             "SF_CorrStrength",  "SF_CorrThreshold",
                                             "SF_DeepShellStrength", "SF_GENIEToJLab"};
  return n;
}

ArgonSFWeighter::ArgonSFWeighter(ParameterSet const &ps) : IGENIESystProvider_tool(ps) {}

SystMetaData ArgonSFWeighter::BuildSystMetaData(ParameterSet const &cfg, paramId_t id) {
  SystMetaData smd;
  for (auto const &pname : ParamNames()) {
    SystParamHeader phdr;
    if (ParseFhiclToolConfigurationParameter(cfg, pname, phdr, id)) {
      phdr.systParamId = id++;
      smd.push_back(phdr);
    }
  }
  tool_options.put("verbosity_level", cfg.get<int>("verbosity_level", 0));
  tool_options.put("max_weight", cfg.get<double>("max_weight", 5.));
  // directory holding GENIE's pke40{p,n}_tot.data; default: $GENIE/data/evgen/nucl/spectral_functions
  tool_options.put("genie_sf_table_dir", cfg.get<std::string>("genie_sf_table_dir", ""));
  return smd;
}

bool ArgonSFWeighter::SetupResponseCalculator(ParameterSet const &opts) {
  verbosity_level = opts.get<int>("verbosity_level", 0);
  fWMax = opts.get<double>("max_weight", 5.);
  fModel = std::make_unique<ArgonSpectralFunctionModel>();

  SystMetaData const &md = GetSystMetaData();
  for (size_t i = 0; i < ParamNames().size(); ++i) {
    if (HasParam(md, ParamNames()[i])) fParams.emplace_back(int(i), GetParamIndex(md, ParamNames()[i]));
  }
  if (fParams.empty()) {
    throw incorrectly_configured() << "[ERROR]: ArgonSFWeighter configured with no parameters.";
  }

  bool need_table = false;
  for (auto const &pr : fParams) need_table |= (pr.first == kGENIEToJLab);
  if (need_table) {
    std::string dir = opts.get<std::string>("genie_sf_table_dir", "");
    if (dir.empty()) {
      char const *g = std::getenv("GENIE");
      if (!g) {
        throw invalid_ToolConfigurationFHiCL()
            << "[ERROR]: SF_GENIEToJLab needs GENIE's SF tables: set genie_sf_table_dir or $GENIE.";
      }
      dir = std::string(g) + "/data/evgen/nucl/spectral_functions";
    }
    TString d(dir.c_str());
    gSystem->ExpandPathName(d);
    fModel->LoadGENIETable(ArgonSpectralFunctionModel::kProton, std::string(d.Data()) + "/pke40p_tot.data");
    fModel->LoadGENIETable(ArgonSpectralFunctionModel::kNeutron, std::string(d.Data()) + "/pke40n_tot.data");
    if (verbosity_level > 0) std::cout << "[INFO]: ArgonSFWeighter read GENIE SF tables from " << d << std::endl;
  }
  return true;
}

bool ArgonSFWeighter::GetStruckNucleon(genie::EventRecord const &ev, int &pdg, double &p, double &E) {
  genie::Interaction const *in = ev.Summary();
  if (in->InitState().Tgt().Pdg() != kAr40) return false;
  genie::ProcessInfo const &pi = in->ProcInfo();
  if (pi.IsMEC() || pi.IsCoherentProduction()) return false;
  if (!(pi.IsQuasiElastic() || pi.IsResonant() || pi.IsDeepInelastic())) return false;

  genie::GHepParticle const *hit = nullptr;
  double mrem = -1;
  for (int i = 0; i < ev.GetEntries(); ++i) {
    genie::GHepParticle const *q = ev.Particle(i);
    if (!hit && q->Status() == genie::kIStNucleonTarget) hit = q;
    // spectator remnant created with the struck nucleon: nucleus, daughter of the target, intermediate
    if (mrem < 0 && q->Pdg() > 1000000000 && q->FirstMother() == 1 && q->Status() == genie::kIStIntermediateState)
      mrem = q->Mass();
  }
  if (!hit || mrem <= 0) return false;
  pdg = hit->Pdg();
  if (pdg != genie::kPdgProton && pdg != genie::kPdgNeutron) return false;
  double mn = genie::PDGLibrary::Instance()->Find(pdg)->Mass();
  double pp = hit->P4()->P();
  p = 1e3 * pp;
  E = 1e3 * (mn - hit->E() - pp * pp / (2 * mrem));
  return true;
}

event_unit_response_t ArgonSFWeighter::GetEventResponse(genie::EventRecord const &ev) {
  int pdg;
  double p, E;
  if (!GetStruckNucleon(ev, pdg, p, E)) return GetDefaultEventResponse();
  auto sp = (pdg == genie::kPdgProton) ? ArgonSpectralFunctionModel::kProton : ArgonSpectralFunctionModel::kNeutron;

  SystMetaData const &md = GetSystMetaData();
  event_unit_response_t resp;
  for (auto const &pr : fParams) {
    SystParamHeader const &hdr = md[pr.second];
    resp.push_back({hdr.systParamId, {}});
    for (double sig : hdr.paramVariations) {
      resp.back().responses.push_back(
          pr.first == kGENIEToJLab
              ? fModel->WeightGENIEToJLab(p, E, sp, sig, fWMax)
              : fModel->Weight(p, E, sp, ArgonSpectralFunctionModel::Knob(pr.first), sig, fWMax));
    }
  }
  if (verbosity_level > 3) {
    std::cout << "[DEBUG]: ArgonSFWeighter pdg " << pdg << " p " << p << " MeV/c E " << E << " MeV" << std::endl;
  }
  return resp;
}
