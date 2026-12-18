#ifndef Mu2eKinKal_PanelDiagSHU_hh
#define Mu2eKinKal_PanelDiagSHU_hh
//
// Diagnostic updater of StrawHits that excludes hits on a list of tracker elements from the fit.  Excluded hits
// stay in the track (so their closest approach is updated and saved), but add no information to the fit.
// Note that this updater  must be included in every schedule that can add hits (extension etc.)
//
#include "Offline/Mu2eKinKal/inc/WireHitState.hh"
#include "Offline/Mu2eKinKal/inc/StrawHitUpdaters.hh"
#include "Offline/DataProducts/inc/StrawIdMask.hh"
#include "Offline/DataProducts/inc/StrawId.hh"
#include <tuple>
#include <utility>
#include <vector>
#include <string>
#include <iostream>

namespace mu2e {
  class PanelDiagSHU {
    public:
      using MaskConfig = std::tuple<std::string,std::string>; // (StrawIdMask level, StrawId)
      using Config = std::tuple<std::vector<MaskConfig>,int>;
      PanelDiagSHU(Config const& config);
      static std::string const& configDescription(); // description of the variables
      // set the state based on the straw: matching hits are excluded (permanently)
      WireHitState wireHitState(WireHitState const& input, StrawId const& id) const;
    private:
      std::vector<std::pair<StrawIdMask,StrawId>> masks_; // a hit is excluded if it matches any of these
      int diag_ =0; // diag print level
  };
}
#endif
