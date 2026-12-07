#include "Offline/Mu2eKinKal/inc/PanelDiagSHU.hh"
#include "cetlib_except/exception.h"

namespace mu2e {
  PanelDiagSHU::PanelDiagSHU(Config const& config) : diag_(std::get<1>(config)) {
    for(auto const& maskconfig : std::get<0>(config)){
      StrawIdMask mask(std::get<0>(maskconfig));
      if(mask.level() == StrawIdMask::none)
        throw cet::exception("CONFIG")<<"mu2e::PanelDiagSHU: invalid StrawIdMask level " << std::get<0>(maskconfig) << std::endl;
      masks_.emplace_back(mask,StrawId(std::get<1>(maskconfig)));
    }
    if(diag_ > 0){
      std::cout << "PanelDiagSHU excluding";
      for(auto const& mask : masks_) std::cout << " " << mask.first.levelName() << " " << mask.second;
      std::cout << std::endl;
    }
  }

  WireHitState PanelDiagSHU::wireHitState(WireHitState const& input, StrawId const& id) const {
    WireHitState whstate = input;
    // excluded is terminal: no updater (including this one) acts on non-usable hits after this
    if(input.usable()){
      for(auto const& mask : masks_){
        if(mask.first.equal(id,mask.second)){
          whstate.state_ = WireHitState::excluded;
          whstate.algo_ = StrawHitUpdaters::PanelDiag;
          whstate.frozen_ = true;
          if (diag_ > 1)std::cout << "PanelDiagSHU excluded hit " << id << std::endl;
          break;
        }
      }
    }
    return whstate;
  }

  std::string const& PanelDiagSHU::configDescription() {
    static std::string descrip( "List of (StrawIdMask level, StrawId) to exclude, ie [[\"uniquepanel\",\"12_3\"],[\"plane\",\"20\"]], diag level. Must include in every schedule that can add hits");
    return descrip;
  }

}
