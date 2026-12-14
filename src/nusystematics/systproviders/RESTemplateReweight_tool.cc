#include "nusystematics/systproviders/RESTemplateReweight_tool.hh"
#include "nusystematics/utility/exceptions.hh"

#include "systematicstools/utility/FHiCLSystParamHeaderUtility.hh"

#include "Framework/GHEP/GHepParticle.h"

#include "TFile.h"
#include "TLorentzVector.h"
#include "TSystem.h"

#include <algorithm>
#include <iostream>

using namespace systtools;
using namespace nusyst;
using namespace fhicl;

RESTemplateReweight::RESTemplateReweight(ParameterSet const &ps) : IGENIESystProvider_tool(ps) {}

SystMetaData RESTemplateReweight::BuildSystMetaData(ParameterSet const &cfg, paramId_t id) {
  if (!cfg.has_key("RESTemplateReweight_input_manifest") ||
      !cfg.is_key_to_table("RESTemplateReweight_input_manifest")) {
    throw invalid_ToolConfigurationFHiCL()
        << "[ERROR]: RESTemplateReweight needs a RESTemplateReweight_input_manifest table.";
  }
  ParameterSet const manifest = cfg.get<ParameterSet>("RESTemplateReweight_input_manifest");
  SystMetaData smd;
  for (auto const &in : manifest.get<std::vector<ParameterSet>>("inputs")) {
    SystParamHeader phdr;
    std::string pname = in.get<std::string>("name");
    if (ParseFhiclToolConfigurationParameter(cfg, pname, phdr, id)) {
      phdr.systParamId = id++;
      smd.push_back(phdr);
    }
  }
  tool_options.put("RESTemplateReweight_input_manifest", manifest);
  tool_options.put("verbosity_level", cfg.get<int>("verbosity_level", 0));
  return smd;
}

bool RESTemplateReweight::SetupResponseCalculator(ParameterSet const &opts) {
  verbosity_level = opts.get<int>("verbosity_level", 0);
  ParameterSet const manifest = opts.get<ParameterSet>("RESTemplateReweight_input_manifest");
  TString fn(manifest.get<std::string>("input_file").c_str());
  gSystem->ExpandPathName(fn);
  std::unique_ptr<TFile> f(TFile::Open(fn, "READ"));
  if (!f || f->IsZombie()) {
    throw invalid_ToolConfigurationFHiCL() << "[ERROR]: RESTemplateReweight cannot open " << fn;
  }
  SystMetaData const &md = GetSystMetaData();
  for (auto const &in : manifest.get<std::vector<ParameterSet>>("inputs")) {
    std::string pname = in.get<std::string>("name");
    if (!HasParam(md, pname)) continue;
    std::string hn = in.get<std::string>("input_hist");
    TH3 *h = dynamic_cast<TH3 *>(f->Get(hn.c_str()));
    if (!h) throw invalid_ToolConfigurationFHiCL() << "[ERROR]: no TH3 " << hn << " in " << fn;
    Template t;
    t.name = pname;
    t.md_index = GetParamIndex(md, pname);
    t.nu_pdgs = in.get<std::vector<int>>("nu_pdgs", {14});
    t.hist.reset(static_cast<TH3 *>(h->Clone()));
    t.hist->SetDirectory(nullptr);
    fTemplates.push_back(std::move(t));
    if (verbosity_level > 0) std::cout << "[INFO]: RESTemplateReweight " << pname << " <- " << fn << ":" << hn << std::endl;
  }
  return true;
}

event_unit_response_t RESTemplateReweight::GetEventResponse(genie::EventRecord const &ev) {
  genie::Interaction const *in = ev.Summary();
  if (!in->ProcInfo().IsResonant() || !in->ProcInfo().IsWeakCC() || in->InitState().Tgt().Pdg() != 1000180400) {
    return GetDefaultEventResponse();
  }
  genie::GHepParticle const *nu = ev.Probe();
  genie::GHepParticle const *lep = ev.FinalStatePrimaryLepton();
  if (!nu || !lep) {
    throw incorrectly_generated() << "[ERROR]: no probe or final-state lepton in " << in->AsString();
  }
  TLorentzVector q = *nu->P4() - *lep->P4();
  double enu = nu->E(), q3 = q.Vect().Mag(), q0 = q.E();

  SystMetaData const &md = GetSystMetaData();
  event_unit_response_t resp;
  for (auto const &t : fTemplates) {
    SystParamHeader const &hdr = md[t.md_index];
    resp.push_back({hdr.systParamId, std::vector<double>(hdr.paramVariations.size(), 1.)});
    if (std::find(t.nu_pdgs.begin(), t.nu_pdgs.end(), nu->Pdg()) == t.nu_pdgs.end()) continue;
    // nearest bin, clamped to the histogram range on every axis
    TH3 const &h = *t.hist;
    int ix = std::clamp(h.GetXaxis()->FindFixBin(enu), 1, h.GetNbinsX());
    int iy = std::clamp(h.GetYaxis()->FindFixBin(q3), 1, h.GetNbinsY());
    int iz = std::clamp(h.GetZaxis()->FindFixBin(q0), 1, h.GetNbinsZ());
    double r = h.GetBinContent(ix, iy, iz);
    for (size_t i = 0; i < hdr.paramVariations.size(); ++i) {
      resp.back().responses[i] = std::max(0., 1 + hdr.paramVariations[i] * (r - 1));
    }
  }
  return resp;
}
