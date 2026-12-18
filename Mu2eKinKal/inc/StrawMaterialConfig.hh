#ifndef Mu2eKinKal_StrawMaterialConfig_hh
#define Mu2eKinKal_StrawMaterialConfig_hh
//
//  Configuration of the StrawMaterialUpdater (track-level straw material corrections, see StrawMaterialUpdater.hh).
//  It is added to a meta-iteration of the schedule by naming 'StrawMaterialUpdater' in that meta-iteration's updater list
//  (KinKalConfig MetaIterationSettings), taking the next StrawMaterialUpdaterSettings entry. makeTrackConfig then adds a
//  StrawMaterialUpdater with this configuration to that meta-iteration.
//
#include "KinKal/Fit/LamellarMaterialUpdaterConfig.hh"
#include <tuple>
#include <string>
namespace mu2e {
  struct StrawMaterialConfig {
    using SMUConfig = std::tuple<float,float,unsigned,int>;
    static std::string const& configDescription(); // description of the variables
    KinKal::LamellarMaterialUpdaterConfig config_;
    StrawMaterialConfig(SMUConfig const& smusetting);
    StrawMaterialConfig(){}
  };
}
#endif
