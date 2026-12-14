#ifndef CaloConditions_CalLaserMapCache_hh
#define CaloConditions_CalLaserMapCache_hh

#include "Offline/Mu2eInterfaces/inc/ProditionsCache.hh"
//#include "DbTables/inc/DbIoV.hh"
#include "Offline/DbService/inc/DbHandle.hh"

#include "Offline/CaloConditions/inc/CalLaserMapMaker.hh"


namespace mu2e {
  class CalLaserMapCache : public ProditionsCache {
  public:
    CalLaserMapCache(CalLaserMapConfig const& config):
    ProditionsCache(CalLaserMap::cxname,config.verbose()),
      _useDb(config.useDb()),_maker(config) {}

    void initialize() {
      if (_useDb) {
        _clb_p = std::make_unique<DbHandle<CalLaserBundles>>();
      }
    }

    set_t makeSet(art::EventID const& eid) {
      ProditionsEntity::set_t cids;
      if (_useDb) {
        _clb_p->get(eid);
        cids.insert(_clb_p->cid());
      }
     return cids;
    }

    DbIoV makeIov(art::EventID const& eid) {
      DbIoV iov;
      iov.setMax(); // start with full IOV range
      if (_useDb) {
        _clb_p->get(eid);
        iov.overlap(_clb_p->iov());
      }
      return iov;
    }

    ProditionsEntity::ptr makeEntity(art::EventID const& eid) {
      if (_useDb) {
        return _maker.fromDb(_clb_p->getPtr(eid));
      } else {
        return _maker.fromFcl();
      }
    }

  private:
    bool _useDb;
    CalLaserMapMaker _maker;

    // these handles are not default constructed
    // so the db can be completely turned off
    std::unique_ptr<DbHandle<CalLaserBundles>> _clb_p;

  };
}

#endif
