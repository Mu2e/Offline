#include "Offline/Mu2eKinKal/inc/StrawMaterialConfig.hh"
#include <iostream>
namespace mu2e {
  StrawMaterialConfig::StrawMaterialConfig(SMUConfig const& smusetting) {
    config_.kloc_ = std::get<0>(smusetting);
    config_.kwidth_ = std::get<1>(smusetting);
    config_.minxings_ = std::get<2>(smusetting);
    config_.diag_ = std::get<3>(smusetting);
    if(config_.diag_ > 0) std::cout << "StrawMaterialConfig ionization location " << config_.kloc_ << " width " << config_.kwidth_
      << " min N active " << config_.minxings_ << std::endl;
  }
  std::string const& StrawMaterialConfig::configDescription() {
    static std::string descrip("Ionization location (total loss WRT the total-thickness MPV, in units of xi_T; 0.62 = Landau core mean), "
        "Ionization width (total loss sigma in units of xi_T; 1.72 = Landau core sigma), Minimum number of active straw crossings to scale, Diag level");
    return descrip;
  }
}
