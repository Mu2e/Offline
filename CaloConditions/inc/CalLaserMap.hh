#ifndef CaloConditions_CalLaserMap_hh
#define CaloConditions_CalLaserMap_hh

//
// CalLaserMap links each crystal with its laser fiber bundle and the two pin-diodes
//

#include "Offline/Mu2eInterfaces/inc/ProditionsEntity.hh"
#include "Offline/DataProducts/inc/CaloConst.hh"
#include "Offline/DataProducts/inc/CrystalId.hh"
#include "Offline/DataProducts/inc/CaloSiPMId.hh"
#include <array>
#include <iostream>

namespace mu2e {

  class CalLaserMap : virtual public ProditionsEntity {
  public:

    typedef std::shared_ptr<CalLaserMap> ptr_t;
    typedef std::shared_ptr<const CalLaserMap> cptr_t;

    typedef std::array<uint16_t,CaloConst::_nCrystal> BundleArray;
    typedef std::array<CaloSiPMId,CaloConst::_nCrystal> PinArray;

    constexpr static const char* cxname = {"CalLaserMap"};

    CalLaserMap(const BundleArray& cry2Bundle, const PinArray& cry2Pin1, const PinArray& cry2Pin2) :
       ProditionsEntity(cxname),
       _cry2Bundle(cry2Bundle),
       _cry2Pin1(cry2Pin1),
       _cry2Pin2(cry2Pin2){};

    virtual ~CalLaserMap() = default;

    uint16_t bundleId(CrystalId cryId) const;
    CaloSiPMId pin1Id(CrystalId cryId) const;
    CaloSiPMId pin2Id(CrystalId cryId) const;

    uint16_t bundleId(CaloSiPMId offId) const;
    CaloSiPMId pin1Id(CaloSiPMId offId) const;
    CaloSiPMId pin2Id(CaloSiPMId offId) const;

    void print(std::ostream& os) const;

  private:

    BundleArray _cry2Bundle;
    PinArray _cry2Pin1;
    PinArray _cry2Pin2;

  };

}

#endif
