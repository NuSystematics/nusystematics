#pragma once

#include "nusystematics/interface/IGENIESystProvider_tool.hh"

#include "nusystematics/systproviders/BeRPAWeight_tool.hh"
#include "nusystematics/systproviders/EbLepMomShift_tool.hh"
#include "nusystematics/systproviders/FSILikeEAvailSmearing_tool.hh"
#include "nusystematics/systproviders/GENIEReWeight_tool.hh"
#include "nusystematics/systproviders/MINERvAE2p2h_tool.hh"
#include "nusystematics/systproviders/MINERvAq0q3Weighting_tool.hh"
#include "nusystematics/systproviders/MKSinglePiTemplate_tool.hh"
#include "nusystematics/systproviders/MiscInteractionSysts_tool.hh"
#include "nusystematics/systproviders/NOvAStyleNonResPionNorm_tool.hh"
#include "nusystematics/systproviders/SkeleWeighter_tool.hh"
#include "nusystematics/systproviders/ZExpPCAWeighter_tool.hh"
#include "nusystematics/systproviders/ResIso_tool.hh"
#include "nusystematics/systproviders/DIRT2_Emiss_tool.hh"
#include "nusystematics/systproviders/CCQERPAReweight_tool.hh"
#include "nusystematics/systproviders/CCQETemplateReweight_tool.hh"
#include "nusystematics/systproviders/QEInterference_tool.hh"
#include "nusystematics/systproviders/CCQEXSecCorr_tool.hh"
#include "nusystematics/systproviders/FSIReweight_tool.hh"
#include "nusystematics/systproviders/FSIReweightMult_tool.hh"
#include "nusystematics/systproviders/WSReweight_tool.hh"
#include "nusystematics/systproviders/PionAbsWeighter_tool.hh"
#include "nusystematics/systproviders/MECq0q3InterpWeighting_tool.hh"
#include "nusystematics/systproviders/ValenciaExc2p2hReweighter_tool.hh"
#include "nusystematics/systproviders/ArgonSFWeighter_tool.hh"
#include "nusystematics/systproviders/RESTemplateReweight_tool.hh"

#include "fhiclcpp/ParameterSet.h"

#include <memory>

namespace nusyst {

NEW_SYSTTOOLS_EXCEPT(unknown_nusyst_systprovider);

inline std::unique_ptr<IGENIESystProvider_tool>
make_instance(fhicl::ParameterSet const &paramset) {
  std::string tool_type = paramset.get<std::string>("tool_type");

  if (tool_type == "GENIEReWeight") {
    return std::make_unique<GENIEReWeight>(paramset);
  } else if (tool_type == "MKSinglePiTemplate") {
    return std::make_unique<MKSinglePiTemplate>(paramset);
  } else if (tool_type == "MINERvAq0q3Weighting") {
    return std::make_unique<MINERvAq0q3Weighting>(paramset);
  } else if (tool_type == "NOvAStyleNonResPionNorm") {
    return std::make_unique<NOvAStyleNonResPionNorm>(paramset);
  } else if (tool_type == "MiscInteractionSysts") {
    return std::make_unique<MiscInteractionSysts>(paramset);
  } else if (tool_type == "BeRPAWeight") {
    return std::make_unique<BeRPAWeight>(paramset);
  } else if (tool_type == "MINERvAE2p2h") {
    return std::make_unique<MINERvAE2p2h>(paramset);
  } else if (tool_type == "EbLepMomShift") {
    return std::make_unique<EbLepMomShift>(paramset);
  } else if (tool_type == "FSILikeEAvailSmearing") {
    return std::make_unique<FSILikeEAvailSmearing>(paramset);
  } else if (tool_type == "SkeleWeighter") {
    return std::make_unique<SkeleWeighter>(paramset);
  } else if (tool_type == "ZExpPCAWeighter") {
    return std::make_unique<ZExpPCAWeighter>(paramset);
  } else if (tool_type == "DIRT2_Emiss") {
    return std::make_unique<DIRT2_Emiss>(paramset);
  } else if (tool_type == "ResIso") {
    return std::make_unique<ResIso>(paramset);
  } else if (tool_type == "CCQERPAReweight"){
    return std::make_unique<CCQERPAReweight>(paramset);
  } else if (tool_type == "CCQETemplateReweight"){
    return std::make_unique<CCQETemplateReweight>(paramset);
  } else if (tool_type == "FSIReweight"){
    return std::make_unique<FSIReweight>(paramset);
  } else if (tool_type == "FSIReweightMult"){
    return std::make_unique<FSIReweightMult>(paramset);
  } else if (tool_type == "WSReweight") {
    return std::make_unique<WSReweight>(paramset);
  } else if (tool_type == "PionAbsWeighter"){
    return std::make_unique<PionAbsWeighter>(paramset);
  } else if (tool_type == "ArgonSFWeighter") {
    return std::make_unique<ArgonSFWeighter>(paramset);
  } else if (tool_type == "RESTemplateReweight") {
    return std::make_unique<RESTemplateReweight>(paramset);
  } else if (tool_type == "QEInterference") {
    return std::make_unique<QEInterference>(paramset);
  } else if (tool_type == "CCQEXSecCorr") {
    return std::make_unique<CCQEXSecCorr>(paramset);
  } else if (tool_type == "MECq0q3InterpWeighting") {
    return std::make_unique<MECq0q3InterpWeighting>(paramset);
  } else if (tool_type == "ValenciaExc2p2hReweighter") {
    return std::make_unique<ValenciaExc2p2hReweighter>(paramset);
  } else {
    throw unknown_nusyst_systprovider()
        << "[ERROR]: Unknown tool type: " << std::quoted(tool_type);
  }
}

} // namespace nusyst
