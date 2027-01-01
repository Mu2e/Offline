#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "cetlib_except/exception.h"
#include <limits>
#include <algorithm>
namespace mu2e {

  const double KalSeed::_regrowtol(1e-3); // 1 ps minimum for regrown segments

  KalSeed::LHPTPtr KalSeed::loopHelixFitTrajectory(PDGCode::type ptype) const {
    double mass = -1.0;
    if(ptype != PDGCode::unknown && ptype != _tpart){
      auto const& ptable = GlobalConstantsHandle<ParticleDataList>();
      mass = ptable->particle(ptype).mass();
    }

    if(loopHelixFit() && segments().size() > 0){
      // initialize the piecewise trajectory with the front segment
      LHPTPtr ptraj(new KalSeed::LHPT(segments().front().loopHelix(mass)));
      auto iseg = segments().begin(); ++iseg;
      while(iseg != segments().end()){
        if(iseg->timeRange().range() > _regrowtol ){
          auto trajptr = std::make_shared<KinKal::LoopHelix>(iseg->loopHelix(mass));
          ptraj->add(trajptr); // note this call resolves the phi0 ambiguity
        }
        ++iseg;
      }
      return ptraj;
    } else
      return LHPTPtr();
  }

  KalSeed::CHPTPtr KalSeed::centralHelixFitTrajectory(PDGCode::type ptype) const {
    double mass = -1.0;
    if(ptype != PDGCode::unknown && ptype != _tpart){
      auto const& ptable = GlobalConstantsHandle<ParticleDataList>();
      mass = ptable->particle(ptype).mass();
    }

    if(centralHelixFit() && segments().size() > 0){
      // initialize the piecewise trajectory with the front segment
      CHPTPtr ptraj(new KalSeed::CHPT(segments().front().centralHelix(mass)));
      auto iseg = segments().begin(); ++iseg;
      while(iseg != segments().end()){
        if(iseg->timeRange().range() > _regrowtol ){
          auto trajptr = std::make_shared<KinKal::CentralHelix>(iseg->centralHelix(mass));
          ptraj->add(trajptr);
        }
        ++iseg;
      }
      return ptraj;
    } else
      return CHPTPtr();
  }

  KalSeed::KLPTPtr KalSeed::kinematicLineFitTrajectory(PDGCode::type ptype) const {
    double mass = -1.0;
    if(ptype != PDGCode::unknown && ptype != _tpart){
      auto const& ptable = GlobalConstantsHandle<ParticleDataList>();
      mass = ptable->particle(ptype).mass();
    }

    if(kinematicLineFit() && segments().size() > 0){
      // initialize the piecewise trajectory with the front segment
      KLPTPtr ptraj(new KalSeed::KLPT(segments().front().kinematicLine(mass)));
      auto iseg = segments().begin(); ++iseg;
      while(iseg != segments().end()){
        if(iseg->timeRange().range() > _regrowtol ){
          auto trajptr = std::make_shared<KinKal::KinematicLine>(iseg->kinematicLine(mass));
          ptraj->add(trajptr);
        }
        ++iseg;
      }
      return ptraj;
    } else
      return KLPTPtr();
  }

  unsigned KalSeed::nHits(bool active) const {
    if(!active) return _hits.size();
    unsigned nactive(0);
    for(auto const& hit : hits())
      if(hit.flag().hasAllProperties(StrawHitFlag::active))++nactive;
    return nactive;
  }

  KalSeed::InterIterCol KalSeed::intersections(SurfaceId const& surfid) const{
    KalSeed::InterIterCol retval;
    for(auto iinter = _inters.begin(); iinter != _inters.end(); ++iinter) {
      if(iinter->surfid_ == surfid) retval.push_back(iinter);
    }
    return retval;
  }

  std::vector<KalSegment>::const_iterator KalSeed::nearestSegment(double time)  const {
    auto retval = segments().end();
    float tdiff(std::numeric_limits<float>::max());
    for(auto ikseg = segments().begin(); ikseg !=segments().end(); ikseg++) {
      float timeto = ikseg->timeRange().minTimeTo(time);
      if(timeto < tdiff){
        tdiff = timeto;
        retval = ikseg;
        if(timeto <= 0.0)break;
      }
    }
    return retval;
  }

  std::vector<KalSegment>::const_iterator KalSeed::nearestSegmentFlt(float fltlen)  const {
    auto retval = segments().end();
    float dmin(std::numeric_limits<float>::max());
    for(auto ikseg = segments().begin(); ikseg !=segments().end(); ikseg++) {
      // limits are kept in LOCAL flight legnth
      float lflt = ikseg->localFlt(fltlen);
      if(ikseg->fmin() < lflt && ikseg->fmax() > lflt) {
        retval = ikseg;
        break;
      }
      float dist = std::min(fabs(ikseg->fmin()-lflt),fabs(ikseg->fmax()-lflt));
      if(dist < dmin){
        dmin = dist;
        retval = ikseg;
      }
    }
    return retval;
  }
  std::vector<KalSegment>::const_iterator KalSeed::nearestSegment(const XYZVectorF& pos)  const {
    auto retval = segments().end();
    double dmin(std::numeric_limits<float>::max());
    for(auto ikseg = segments().begin(); ikseg !=segments().end(); ikseg++) {
      double dist = fabs(ikseg->position3().Z()-pos.Z());
      if(dist < dmin){
        dmin = dist;
        retval = ikseg;
      }
    }
    return retval;
  }

  KinKal::TimeRange KalSeed::hitRange(bool active) const {
    if(hits().size() == 0)return timeRange();
    float tmin = std::numeric_limits<float>::max();
    float tmax = -tmin;
    for(auto const& hit : hits()){
      if((!active) || hit.flag().hasAnyProperty(StrawHitFlag::active)){
        tmin = std::min(tmin,hit.particleToca());
        tmax = std::max(tmax,hit.particleToca());
      }
    }

    if(tmin <= tmax){ // a single hit gives a zero-width range
      return KinKal::TimeRange(tmin,tmax);
    } else if(active){ // no active hits: use all of them
      return hitRange(false);
    } else
      throw cet::exception("RECO")<<"mu2e::KalSeed: invalid hit range" << std::endl;
  }

  std::vector<KalSegment>::const_iterator KalSeed::t0Segment(double& t0) const {
    if(segments().size() == 0) throw cet::exception("RECO")<<"mu2e::KalSeed: no segments" << std::endl;
    auto t0seg = segments().end();
    double tdiff(std::numeric_limits<double>::max());
    // test a segment, and keep it if its t0 is closer to its own time range than the current best. Returns true if t0 is inside the range
    auto testSegment = [&](auto const& iseg) {
      double t0test = iseg->t0Val(_status);
      double dt = iseg->timeRange().minTimeTo(t0test);
      if(dt < tdiff){
        t0 = t0test;
        t0seg = iseg;
        tdiff = dt;
      }
      return dt <= 0.0;
    };
    // search for an exact match within the active hit time range
    auto hitrange = hitRange(true);
    auto const eseg = std::next(nearestSegment(hitrange.end()));
    for(auto iseg = nearestSegment(hitrange.begin()); iseg < eseg; ++iseg){
      if(testSegment(iseg)) return t0seg;
    }
    if(t0seg == segments().end()){
      // degenerate case; return the segment closest to the middle of the hit range
      t0seg = nearestSegment(hitrange.mid());
      t0 = t0seg->t0Val(_status);
    } else if(t0 < hitrange.begin()){
      // the best t0 is before the hits: search earlier segments
      for(auto iseg = t0seg; iseg != segments().begin(); ){
        if(testSegment(--iseg)) break;
      }
    } else if(t0 >= hitrange.end()){
      // the best t0 is after the hits: search later segments
      for(auto iseg = std::next(t0seg); iseg != segments().end(); ++iseg){
        if(testSegment(iseg)) break;
      }
    }
    return t0seg;
  }

  double KalSeed::t0Val() const {
    double t0;
    t0Segment(t0);
    return t0;
  }

  double KalSeed::t0Var() const {
    double t0;
    auto segiter = t0Segment(t0);
    return segiter->t0Var(_status);
  }


  // deprecated legacy functions

  HitT0 KalSeed::t0() const {
    double t0;
    t0Segment(t0);
    return HitT0(t0,-1.0);
  }
}

