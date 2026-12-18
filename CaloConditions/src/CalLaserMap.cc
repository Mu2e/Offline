#include "Offline/CaloConditions/inc/CalLaserMap.hh"
#include "cetlib_except/exception.h"
#include <iomanip>

using namespace std;
namespace mu2e {


uint16_t CalLaserMap::bundleId(CrystalId cryId) const {
  if (!cryId.isValid()) {
    throw cet::exception("CALLASERMAP_RANGE")
        << "CalLaserMap::bundleId invalid input cryId" << cryId << std::endl;
  }
  return _cry2Bundle[cryId.id()];
}

CaloSiPMId CalLaserMap::pin1Id(CrystalId cryId) const {
  if (!cryId.isValid()) {
    throw cet::exception("CALLASERMAP_RANGE")
        << "CalLaserMap::pin1Id invalid input cryId" << cryId << std::endl;
  }
  return _cry2Pin1[cryId.id()];
}

CaloSiPMId CalLaserMap::pin2Id(CrystalId cryId) const {
  if (!cryId.isValid()) {
    throw cet::exception("CALLASERMAP_RANGE")
        << "CalLaserMap::pin2Id invalid input cryId" << cryId << std::endl;
  }
  return _cry2Pin2[cryId.id()];
}

uint16_t CalLaserMap::bundleId(CaloSiPMId offId) const {
  if (!offId.isCrystal()) {
    throw cet::exception("CALLASERMAP_RANGE")
        << "CalLaserMap::bundleId invalid input offId" << offId << std::endl;
  }
  return _cry2Bundle[offId.crystal().id()];
}

CaloSiPMId CalLaserMap::pin1Id(CaloSiPMId offId) const {
  if (!offId.isCrystal()) {
    throw cet::exception("CALLASERMAP_RANGE")
        << "CalLaserMap::pin1Id invalid input offId" << offId << std::endl;
  }
  return _cry2Pin1[offId.crystal().id()];
}

CaloSiPMId CalLaserMap::pin2Id(CaloSiPMId offId) const {
  if (!offId.isCrystal()) {
    throw cet::exception("CALLASERMAP_RANGE")
        << "CalLaserMap::pin2Id invalid input offId" << offId << std::endl;
  }
  return _cry2Pin2[offId.crystal().id()];
}


void CalLaserMap::print(std::ostream& os) const {
  os << endl;
  os << endl << "CalLaserMap : " << endl;
  os << endl << " crystal  bundle  pin1  pin2 " << endl;
  for (uint16_t i = 0; i < CaloConst::_nCrystal; i++) {
    os << setw(6) << i
       << setw(6) << _cry2Bundle[i]
       << setw(6) << _cry2Pin1[i].id()
       << setw(6) << _cry2Pin2[i].id() << endl;
  }
  os << endl;
}
} // namespace mu2e
