#ifndef CaloConditions_CalLaserMapMaker_hh
#define CaloConditions_CalLaserMapMaker_hh

//
// construct a CalLaserMap conditions entity
// from fcl or database
//

#include "Offline/CaloConditions/inc/CalLaserMap.hh"
#include "Offline/CaloConfig/inc/CalLaserMapConfig.hh"
#include "Offline/DbTables/inc/CalLaserBundles.hh"

namespace mu2e {

  class CalLaserMapMaker {
  typedef std::shared_ptr<CalLaserMap> ptr_t;

  public:
    CalLaserMapMaker(CalLaserMapConfig const& config):_config(config) {}
    ptr_t fromFcl();
    ptr_t fromDb(CalLaserBundles::cptr_t clb_p);

  private:

    // this object needs to be thread safe,
    // _config should only be initialized once
    const CalLaserMapConfig _config;

  };
}


#endif
