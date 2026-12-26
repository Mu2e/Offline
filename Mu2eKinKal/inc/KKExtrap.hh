#ifndef Mu2eKinKal_KKExtrap_hh
#define Mu2eKinKal_KKExtrap_hh
// Helper class for time-ordered extrapolation through requested materials and surfaces.
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "Offline/KinKalGeom/inc/KinKalGeom.hh"
#include "Offline/KinKalGeom/inc/Tracker.hh"
#include "Offline/Mu2eKinKal/inc/KKTrack.hh"
#include "Offline/Mu2eKinKal/inc/ExtrapolateSweep.hh"
#include "Offline/Mu2eKinKal/inc/CaloMaterialLayers.hh"
#include "Offline/Mu2eKinKal/inc/KKShellXing.hh"
#include "Offline/Mu2eKinKal/inc/KKVolumeXing.hh"
#include "Offline/KinKalGeom/inc/KKMaterial.hh"
#include "KinKal/Geometry/ParticleTrajectoryIntersect.hh"
#include "cetlib_except/exception.h"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include <utility>
#include <algorithm>
#include <atomic>
#include <limits>
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <new>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
namespace mu2e {
  using KinKal::VEC3;
  using KinKal::TimeDir;
  using Mu2eKinKal::KKExtrapConfig;

  class KKExtrap {
    public:
      explicit KKExtrap(KKExtrapConfig const& exconfig);
      // throw at configuration if the fit config's minimum domain step can't fit this extrapolation's maximum step
      void checkConfig(KinKal::Config const& config) const;
      bool localReference() const { return localref_; }
      // extrapolate the fit in both time directions through every requested surface
      template <class KTRAJ> void extrapolate(KKTrack<KTRAJ>& ktrk) const;
      // the surfaces requested in one time direction; updir is the direction that leaves the tracker upstream
      // To add passive material: give it a SurfaceId and a KinKalGeom surface, add a SweepTarget here (effect_, surf_ and the typed surface, mat_, thick_, reach_, mincos_),
      // and, for a new Effect, a case in addCrossing that builds its KinKal material xing; a surface that is neither a Plane nor a Cylinder is searched with KinKal::intersect
      // and is never cut by withinReach; add a case to ExtrapolateSweepTest and, if optional, a KKExtrapConfig switch.
      SweepTargetCollection targets(bool updir) const;
      // whether tracks are extrapolated upstream, through the IPA and the ST foils
      bool upstream() const { return upstream_; }
      // end of job: how many tracks ranged out, and in how many KinKal refused to truncate the trajectory at the stop
      void printSummary(std::string const& label) const;
    private:
      // where a track entered a calorimeter crystal case inner support: the material still to cross at the carbon fiber ring inner radius
      struct SupportEntry { double path_ = 0.0; KKGeom::CaloInnerSupport::Crossing xing_ = KKGeom::CaloInnerSupport::cfRing; double time_ = 0.0; };
      using SupportEntries = std::map<KKGeom::CaloInnerSupport const*,SupportEntry>;
      // whether the track is inside a passive material volume, when it entered, and when it last left
      struct VolumeState { bool inside_ = false; double entry_ = 0.0; double exit_ = std::numeric_limits<double>::quiet_NaN();
        double stop_ = std::numeric_limits<double>::quiet_NaN(); SweepTarget const* tg_ = nullptr; }; // stop_: where a particle entering forwards stops if it doesn't leave first
      using VolumeStates = std::map<KKGeom::PassiveMaterialVolume const*,VolumeState>;
      template <class KTRAJ> void sweep(KKTrack<KTRAJ>& ktrk, SweepTargetCollection const& tgts, TimeDir tdir, double t0, bool updir) const;
      template <class KTRAJ> void addFailure(KKTrack<KTRAJ>& ktrk, TimeDir tdir, std::string const& reason) const;
      template <class KTRAJ> bool rangeOut(KKTrack<KTRAJ>& ktrk, SweepTarget const& tg, KinKal::Intersection const& inter) const;
      template <class KTRAJ> bool addCrossing(KKTrack<KTRAJ>& ktrk, SweepTarget const& tg, KinKal::Intersection const& inter, TimeDir tdir) const;
      template <class KTRAJ> bool supportCrossing(KKTrack<KTRAJ>& ktrk, ExtrapolateSweep& xs, size_t itg, KinKal::Intersection const& inter,
          TimeDir tdir, SupportEntries& entries) const;
      template <class KTRAJ> bool volumeCrossing(KKTrack<KTRAJ>& ktrk, SweepTarget const& tg, KinKal::Intersection const& inter, TimeDir tdir, VolumeStates& volumes) const;
      template <class KTRAJ> bool volumeStop(KKTrack<KTRAJ>& ktrk, VolumeStates& volumes, double time) const;
      // a time interval the trajectory spends inside tracker support ring ring_
      struct RingInterval { double begin_ = 0.0, end_ = 0.0; int ring_ = -1; };
      template <class KTRAJ> std::vector<RingInterval> ringIntervals(KTRAJ const& traj, KKGeom::TrackerSupport const& sup, double time) const;
      // material can only be added on the end piece; false (and the direction ends) if the crossing at 'time' isn't owned by it
      template <class KTRAJ> bool endPieceOwns(KKTrack<KTRAJ>& ktrk, SurfaceId const& sid, double time, TimeDir tdir) const;
      template <class KTRAJ> bool reflect(ExtrapolateSweep& xs, KinKal::ParticleTrajectory<KTRAJ> const& ftraj, TimeDir tdir) const;
      int debug_;
      mutable std::atomic<unsigned> nRangedOut_{0}, nNotTruncated_{0}; // counted in rangeOut, reported by printSummary
      mutable std::atomic<bool> warnedNoSupport_{false}; // ToTrackerSupport on a geometry without a tracker support model is reported once
      double btol_, intertol_, maxdt_, maxdtstep_, minv_;
      double nearfrac_, crvnearfrac_; // near-miss bounds fractions for material targets (see ExtrapolateSweep), 0 to disable
      double stcovmincos_; // minimum |cos| for the ST foil covariance projection (see SweepTarget::covmincos_)
      bool backToTracker_, extrapolateOPA_, toTrackerPerimeter_, upstream_, toCRV_, toTrackerSupport_;
      bool toCaloD0_, toCaloD1_, toCaloMaterial_;
      bool localref_; // upstream extrapolated LoopHelix pieces reference t0 and phi0 to their own z (ExtrapolateSweep::setLocalReference)
      // nominal literal like the hard-coded KinKalGeom IPA surface (KinKalGeomMaker::makeDS); TODO: take it from the geometry service.
      // The ST foil thicknesses come from the geometry service (KKGeom::StoppingTarget::foilThickness)
      double ipathick_ = 0.511; // ipa thickness (mm)
      static constexpr unsigned maxCrossings_ = 1000; // per sweep, against endless reflection loops
      static constexpr double dsShellMinCos_ = 0.1; // thin-shell approximation: skip near-tangent DS shell crossings
      static constexpr double supportMinCos_ = 0.1; // as the DS shells; a fitted track crosses the support shell with |cos| above ~0.3
      static constexpr double ipaMinCos_ = 0.1; // as the DS shells; no truth IPA crossing on CE has |cos| < 0.2
      static constexpr double stFoilMinCos_ = 0.02; // no truth foil crossing on CE has |cos| < 0.02; the thin-foil path is then 50x the thickness
  };

  KKExtrap::KKExtrap(KKExtrapConfig const& extrapconfig) :
    debug_(extrapconfig.Debug()),
    btol_(extrapconfig.btol()),
    intertol_(extrapconfig.interTol()),
    maxdt_(extrapconfig.MaxDt()),
    maxdtstep_(extrapconfig.MaxDtStep()),
    minv_(extrapconfig.MinV()),
    nearfrac_(extrapconfig.NearMissFraction()),
    crvnearfrac_(extrapconfig.CRVNearMissFraction()),
    stcovmincos_(extrapconfig.STCovMinCos()),
    backToTracker_(extrapconfig.BackToTracker()),
    extrapolateOPA_(extrapconfig.ToOPA()),
    toTrackerPerimeter_(extrapconfig.ToTrackerPerimeter()),
    upstream_(extrapconfig.Upstream()),
    toCRV_(extrapconfig.ToCRV()),
    toTrackerSupport_(extrapconfig.ToTrackerSupport()),
    toCaloD0_(extrapconfig.ToCaloD0()),
    toCaloD1_(extrapconfig.ToCaloD1()),
    toCaloMaterial_(extrapconfig.ToCaloMaterial()),
    localref_(extrapconfig.LocalReference())
  {}

  inline void KKExtrap::checkConfig(KinKal::Config const& config) const {
    if(config.bfcorr_ && config.mindtstep_ > maxdtstep_)
      throw cet::exception("RECO") << "mu2e::KKExtrap: MinDomainTimeStep " << config.mindtstep_
        << " ns exceeds ExtrapolationSettings.MaxDtStep " << maxdtstep_ << " ns" << std::endl;
  }

  template <class KTRAJ> void KKExtrap::extrapolate(KKTrack<KTRAJ>& ktrk) const {
    auto const& ftraj = ktrk.fitTraj();
    if(ftraj.range().null()) return;
    // Clamp the anchor because the helix time at z=0 need not lie inside the fitted range.
    double t0 = ftraj.t0();
    ftraj.range().forceRange(t0);
    TimeDir updir = (ftraj.direction(t0).Z() > 0) ? TimeDir::backwards : TimeDir::forwards;
    if(toTrackerPerimeter_){
      GeomHandle<mu2e::KinKalGeom> kkg_h;
      static const SurfaceId tt_mid("TT_Mid");
      auto midinter = KinKal::intersect(ftraj,kkg_h->tracker()->middle(),ftraj.range(),intertol_);
      if(midinter.good()) ktrk.addIntersection(tt_mid,midinter);
    }
    // The two directions extend opposite ends of the fit and don't interact, so the order doesn't matter. Extrapolation follows the
    // fit and doesn't refit (in-fit calorimeter material is added by KKFit AddCaloMaterial), so local-reference pieces (see LocalReference)
    // never enter a fit
    TimeDir downdir = updir == TimeDir::forwards ? TimeDir::backwards : TimeDir::forwards;
    for(auto tdir : {downdir, updir}){
      auto tgts = targets(updir == tdir); // geometry or service failures stop the job
      try {
        sweep(ktrk,tgts,tdir,t0,updir == tdir);
      } catch(std::bad_alloc const&) {
        throw;
      } catch(std::exception const& error) {
        // a problem with this track ends this direction only; the crossings already added are kept
        addFailure(ktrk,tdir,error.what());
      }
    }
  }

  template <class KTRAJ> void KKExtrap::addFailure(KKTrack<KTRAJ>& ktrk, TimeDir tdir, std::string const& reason) const {
    std::string failure = std::string(tdir == TimeDir::forwards ? "forwards: " : "backwards: ") + reason;
    if(debug_ > 0) std::cout << "KKExtrap: extrapolation failed " << failure << std::endl;
    ktrk.addExtrapolationFailure(failure);
  }

  // The particle stops in this material: the forwards direction and the trajectory end at the crossing, keeping the crossings already added.
  template <class KTRAJ> bool KKExtrap::rangeOut(KKTrack<KTRAJ>& ktrk, SweepTarget const& tg, KinKal::Intersection const& inter) const {
    if(debug_ > 0) std::cout << "KKExtrap: ranged out in " << tg.sid_ << " at " << inter.time_ << std::endl;
    ktrk.setRangedOut();
    ++nRangedOut_;
    // the extension can run domains past the crossing; KinKal removes them, and refuses the cut if an active hit or material lies beyond it.
    // A refused cut keeps the trajectory past the stop, so it is counted and reported at the end of the job (printSummary).
    // KinKal currently also refuses for material sites the fit never processed (KFTrack/KinKal#234 review): if a later KinKal
    // release stops doing that, the refused count should fall to zero and this check can be revisited
    if(!ktrk.truncate(TimeDir::forwards,inter.time_)){
      ++nNotTruncated_;
      if(debug_ > 0) std::cout << "KKExtrap: trajectory not truncated at " << inter.time_ << std::endl;
    }
    return false;
  }

  inline void KKExtrap::printSummary(std::string const& label) const {
    if(nRangedOut_ > 0) std::cout << "KKExtrap " << label << ": " << nRangedOut_ << " tracks ranged out, " << nNotTruncated_
      << " of them not truncated at the stop (KinKal refused the cut)" << std::endl;
  }

  inline SweepTargetCollection KKExtrap::targets(bool updir) const {
    GeomHandle<mu2e::KinKalGeom> kkg_h;
    GeomHandle<mu2e::KKMaterial> kkmat_h;
    SweepTargetCollection tgts;
    auto const& ds = *kkg_h->DS();
    double const bore = ds.inner().radius(); // surfaces inside the DS bore cannot be reached once a track leaves it
    auto zrange = [](KinKal::Cylinder const& cyl, double& zlo, double& zhi){
      double z0 = (cyl.center() - cyl.axis()*cyl.halfLength()).Z();
      double z1 = (cyl.center() + cyl.axis()*cyl.halfLength()).Z();
      zlo = std::min(z0,z1); zhi = std::max(z0,z1);
    };
    // tracker perimeter: the first face crossed, in each direction
    if(toTrackerPerimeter_){
      auto const& trk = *kkg_h->tracker();
      auto face = [&](char const* name, KinKal::Surface const* surf){
        SweepTarget tg;
        tg.sid_ = SurfaceId(name);
        tg.surf_ = surf;
        tg.reach_ = SweepTarget::inside;
        tg.group_ = 0;
        tg.rreg_ = trk.outer().radius();
        tg.zreglo_ = std::min(trk.front().center().Z(),trk.back().center().Z());
        tg.zreghi_ = std::max(trk.front().center().Z(),trk.back().center().Z());
        return tg;
      };
      auto outer = face("TT_Outer",trk.outerPtr().get());
      tgts.push_back(outer);
      auto front = face("TT_Front",trk.frontPtr().get());
      tgts.push_back(front);
      auto back = face("TT_Back",trk.backPtr().get());
      tgts.push_back(back);
    }
    // passive tracker support outside the straws, both directions: the fit ends at the last straw, inside it. The rings and the rest
    // of the support are crossed on separate cylinders, so that each material crossing starts its own trajectory piece
    if(toTrackerSupport_ && !kkg_h->tracker()->support() && !warnedNoSupport_.exchange(true))
      std::cout << "mu2e::KKExtrap WARNING: ToTrackerSupport is set, but KinKalGeom has no tracker support model for this geometry; the support is skipped" << std::endl;
    if(toTrackerSupport_ && kkg_h->tracker()->support()){
      auto const& sup = *kkg_h->tracker()->support();
      for(auto const& cyl : {sup.ringSurface_,sup.surface_}){
        SweepTarget tg;
        tg.effect_ = cyl == sup.ringSurface_ ? SweepTarget::trksupport : SweepTarget::cylshell;
        tg.reach_ = SweepTarget::radial;
        tg.sid_ = sup.sid_;
        tg.surf_ = cyl.get();
        tg.cyl_ = cyl;
        tg.mat_ = &*kkmat_h->material(sup.material_);
        tg.thick_ = sup.thickness_;
        tg.elossrms_ = sup.elossRms_;
        tg.trksupport_ = &sup;
        tg.ringmat_ = &*kkmat_h->material(sup.ringMaterial_);
        tg.mincos_ = std::max(minv_,supportMinCos_);
        tg.rmax_ = sup.surface_->radius() + 0.5*sup.thickness_;
        tg.nearfrac_ = nearfrac_;
        tgts.push_back(tg);
      }
    }
    // upstream: IPA, ST foils, TSDA (ends the sweep), OPA, and optionally the tracker entrance after a reflection
    if(updir && upstream_){
      auto const& ipa = ds.innerProtonAbsorberPtr();
      SweepTarget ipatg;
      ipatg.effect_ = SweepTarget::ipashell;
      ipatg.reach_ = SweepTarget::zrange;
      ipatg.sid_ = SurfaceId("IPA");
      ipatg.surf_ = ipa.get();
      ipatg.cyl_ = ipa;
      ipatg.mat_ = &*kkmat_h->IPAMaterial();
      ipatg.thick_ = ipathick_;
      ipatg.maxcross_ = 0;
      ipatg.mincos_ = std::max(minv_,ipaMinCos_);
      ipatg.nearfrac_ = nearfrac_;
      zrange(*ipa,ipatg.zreglo_,ipatg.zreghi_);
      tgts.push_back(ipatg);
      auto const& st = *kkg_h->ST();
      double stzlo, stzhi;
      zrange(st.outer(),stzlo,stzhi);
      for(size_t ifoil = 0; ifoil < st.foils().size(); ++ifoil){
        auto const& foil = st.foils()[ifoil];
        SweepTarget tg;
        tg.effect_ = SweepTarget::stfoil;
        tg.reach_ = SweepTarget::zrange;
        tg.sid_ = SurfaceId(SurfaceIdEnum::ST_Foils,ifoil);
        tg.surf_ = foil.get();
        tg.pl_ = foil.get(); // a grazing foil is crossed again only after the track leaves its tolerance
        tg.ann_ = foil;
        tg.mat_ = &*kkmat_h->STMaterial();
        tg.thick_ = st.foilThickness(ifoil);
        tg.maxcross_ = 0;
        tg.mincos_ = std::max(minv_,stFoilMinCos_);
        tg.covmincos_ = stcovmincos_;
        tg.nearfrac_ = nearfrac_;
        tg.zreglo_ = stzlo; tg.zreghi_ = stzhi;
        tgts.push_back(tg);
      }
      SweepTarget tsda;
      tsda.reach_ = SweepTarget::zplane;
      tsda.sid_ = SurfaceId("TSDA");
      tsda.surf_ = ds.upstreamAbsorberPtr().get();
      tsda.zval_ = ds.upstreamAbsorber().center().Z();
      tsda.terminal_ = true;
      tsda.inbounds_ = false;
      tgts.push_back(tsda);
      if(extrapolateOPA_){
        SweepTarget opa;
        opa.sid_ = SurfaceId("OPA");
        opa.surf_ = ds.outerProtonAbsorberPtr().get();
        opa.drives_ = false;
        tgts.push_back(opa);
      }
      if(backToTracker_){
        auto const& trk = *kkg_h->tracker();
        SweepTarget entr;
        entr.reach_ = SweepTarget::zplane;
        entr.sid_ = SurfaceId("TT_Front");
        entr.surf_ = trk.frontPtr().get();
        entr.zval_ = trk.front().center().Z();
        entr.terminal_ = true;
        entr.inbounds_ = false;
        entr.active_ = false;
        tgts.push_back(entr);
      }
    }
    // DS material shells, passive planes (DS end walls, CRV strongbacks), concrete slabs and CRV sectors, both directions
    if(toCRV_){
      for(auto const& cyl : ds.materialCylinders()){
        SweepTarget tg;
        tg.effect_ = SweepTarget::cylshell;
        tg.reach_ = SweepTarget::radial;
        tg.sid_ = cyl.sid_;
        tg.surf_ = cyl.surface_.get();
        tg.cyl_ = cyl.surface_;
        tg.mat_ = &*kkmat_h->material(cyl.material_);
        tg.thick_ = cyl.thickness_;
        tg.mincos_ = std::max(minv_,dsShellMinCos_);
        tg.rmax_ = cyl.surface_->radius() + 0.5*cyl.thickness_;
        tg.nearfrac_ = nearfrac_;
        tgts.push_back(tg);
      }
      auto plane = [&](SweepTarget& tg, KinKal::Plane const& pl){
        tg.reach_ = SweepTarget::plane;
        tg.pl_ = &pl;
      };
      for(auto const& pmp : kkg_h->passiveMaterialPlanes()){
        SweepTarget tg;
        tg.effect_ = SweepTarget::planeshell;
        tg.sid_ = pmp.sid_;
        tg.surf_ = pmp.surface_.get();
        tg.plane_ = pmp.surface_;
        tg.mat_ = &*kkmat_h->material(pmp.material_);
        tg.thick_ = pmp.thickness_;
        tg.nearfrac_ = nearfrac_;
        plane(tg,*pmp.surface_);
        tgts.push_back(tg);
      }
      // the faces of each volume find where the track enters and leaves it (see volumeCrossing)
      auto const& volumes = kkg_h->passiveMaterialVolumes();
      for(size_t ivol = 0; ivol < volumes.size(); ++ivol){
        for(auto const& face : volumes[ivol].faces_){
          SweepTarget tg;
          tg.effect_ = SweepTarget::volumeface;
          tg.sid_ = volumes[ivol].sid_;
          tg.surf_ = face.get();
          tg.rect_ = face;
          tg.mat_ = &*kkmat_h->material(volumes[ivol].material_);
          tg.volume_ = &volumes[ivol];
          tg.maxcross_ = 0;
          plane(tg,*face);
          tgts.push_back(tg);
        }
      }
      if(kkg_h->CRV()){
        for(auto const& sector : kkg_h->CRV()->sectors()){
          SweepTarget tg;
          tg.effect_ = SweepTarget::crvsector;
          tg.sid_ = SurfaceId(sector.sname_);
          tg.surf_ = sector.sector_.get();
          tg.rect_ = sector.sector_;
          tg.mat_ = &*kkmat_h->CRVMaterial();
          tg.thick_ = 2*sector.whw_;
          tg.crvsector_ = &sector;
          tg.nearfrac_ = crvnearfrac_;
          plane(tg,*sector.sector_);
          tgts.push_back(tg);
        }
      }
    }
    // calorimeter material, downstream only: front panel layers and cooling pipes, and the crystal case inner supports
    if(!updir && toCaloMaterial_){
      for(auto const& layer : caloMaterialLayers(*kkg_h)){
        SweepTarget tg;
        tg.effect_ = SweepTarget::calopanel;
        tg.reach_ = SweepTarget::plane;
        tg.sid_ = layer.sid_;
        tg.surf_ = layer.surface_.get();
        tg.pl_ = layer.surface_.get();
        tg.plane_ = layer.surface_;
        tg.mat_ = &*kkmat_h->material(*layer.material_);
        tg.thick_ = layer.thickness_;
        tg.pipes_ = layer.pipes_;
        tg.nearfrac_ = nearfrac_;
        tg.rmax_ = bore;
        tgts.push_back(tg);
      }
      // the case front finds where the case is entered; the hole and carbon fiber ring parts are switched on by supportCrossing
      for(auto const& support : kkg_h->caloInnerSupports()){
        double zback = support.front()->center().Z() + 2.0*support.inner()->halfLength();
        for(auto part : {SweepTarget::casefront, SweepTarget::casehole, SweepTarget::cfring}){
          SweepTarget tg;
          tg.effect_ = SweepTarget::calosupport;
          tg.support_ = &support;
          tg.part_ = part;
          tg.sid_ = support.surfaceId(KKGeom::CaloInnerSupport::alFront);
          tg.rmax_ = bore;
          if(part == SweepTarget::casefront){
            tg.reach_ = SweepTarget::plane;
            tg.surf_ = support.frontPlane().get();
            tg.pl_ = support.frontPlane().get();
          } else {
            tg.reach_ = SweepTarget::zplane;
            tg.zval_ = zback;
            tg.surf_ = part == SweepTarget::casehole ? support.inner().get() : support.cfInner().get();
            tg.active_ = false;
          }
          tgts.push_back(tg);
        }
      }
    }
    // calorimeter disks, downstream only: faces and edges, extending to the back face while the track is in the bore
    if(!updir && kkg_h->calo()){
      auto const& calo = *kkg_h->calo();
      for(int idisk = 0; idisk < 2; ++idisk){
        if(!(idisk == 0 ? toCaloD0_ : toCaloD1_)) continue;
        bool d0 = idisk == 0;
        auto const& front = d0 ? calo.EMC_Disk_0_FrontPtr() : calo.EMC_Disk_1_FrontPtr();
        auto const& back = d0 ? calo.EMC_Disk_0_BackPtr() : calo.EMC_Disk_1_BackPtr();
        auto const& inner = d0 ? calo.EMC_Disk_0_InnerPtr() : calo.EMC_Disk_1_InnerPtr();
        auto const& outer = d0 ? calo.EMC_Disk_0_OuterPtr() : calo.EMC_Disk_1_OuterPtr();
        auto face = [&](char const* name, KinKal::Surface const* surf){
          SweepTarget tg;
          tg.sid_ = SurfaceId(name);
          tg.surf_ = surf;
          tg.drives_ = false;
          tg.rmax_ = bore;
          return tg;
        };
        auto ftg = face(d0 ? "EMC_Disk_0_Front" : "EMC_Disk_1_Front",front.get());
        tgts.push_back(ftg);
        auto btg = face(d0 ? "EMC_Disk_0_Back" : "EMC_Disk_1_Back",back.get());
        btg.drives_ = true;
        btg.reach_ = SweepTarget::zplane;
        btg.zval_ = back->center().Z();
        tgts.push_back(btg);
        for(auto const& [name,cyl] : {std::make_pair(d0 ? "EMC_Disk_0_Inner" : "EMC_Disk_1_Inner",inner),
            std::make_pair(d0 ? "EMC_Disk_0_Outer" : "EMC_Disk_1_Outer",outer)}){
          auto ctg = face(name,cyl.get());
          tgts.push_back(ctg);
        }
      }
    }
    return tgts;
  }

  template <class KTRAJ> void KKExtrap::sweep(KKTrack<KTRAJ>& ktrk, SweepTargetCollection const& tgts, TimeDir tdir, double t0, bool updir) const {
    if(tgts.empty() || !ktrk.fitStatus().usable()) return;
    auto const& ftraj = ktrk.fitTraj();
    ExtrapolateSweep xs(tgts,tdir,maxdt_,maxdtstep_,btol_,intertol_,minv_,debug_);
    xs.setLocalReference(updir && localref_);
    // material can only be added on the end piece: the sweep starts there, never before t0
    double tend = tdir == TimeDir::forwards ? ftraj.back().range().begin() : ftraj.front().range().end();
    double tstart = tdir == TimeDir::forwards ? std::max(t0,tend) : std::min(t0,tend);
    // calorimeter material starts at the last measurement (the fit can extend past it into the front panel) and is not
    // added again where the fit has it (KKFit AddCaloMaterial); the inner support is only entered forwards in time
    double tmeas = !updir && toCaloMaterial_ ? std::clamp(tdir == TimeDir::forwards ? ktrk.activeRange().end() : ktrk.activeRange().begin(),
        ftraj.range().begin(),ftraj.range().end()) : tstart;
    for(size_t itg = 0; itg < tgts.size(); ++itg){
      auto const& tg = tgts[itg];
      if(tg.effect_ != SweepTarget::calopanel && tg.effect_ != SweepTarget::calosupport) continue;
      xs.notBefore(itg,tmeas);
      bool skip = tg.effect_ == SweepTarget::calosupport && tdir == TimeDir::backwards;
      for(auto const& matxing : ktrk.caloMaterialPlaneXings())
        skip |= tg.effect_ == SweepTarget::calopanel ? matxing->surfaceId() == tg.sid_ : matxing->surfaceId().id() == tg.sid_.id();
      if(tg.effect_ == SweepTarget::calosupport)
        for(auto const& matxing : ktrk.caloMaterialCylXings()) skip |= matxing->surfaceId().id() == tg.sid_.id();
      if(skip) xs.setActive(itg,false);
    }
    SupportEntries entries;
    VolumeStates volumes;
    // record-only surfaces the fitted trajectory already crosses between t0 and the sweep start
    xs.start(t0);
    xs.limit(tstart,true);
    while(!xs.needsExtrapolation(ftraj,tdir) && xs.hasCrossing()){
      addCrossing(ktrk,xs.targets()[xs.crossing().itarget_],xs.crossing().inter_,tdir);
      xs.accept();
    }
    if(xs.failed()){
      addFailure(ktrk,tdir,xs.error());
      return;
    }
    // then extend the end piece from the sweep start, one crossing at a time
    xs.unlimit();
    xs.start(tstart);
    if(updir && upstream_){
      auto const& ktraj = tdir == TimeDir::forwards ? ftraj.back() : ftraj.front();
      if(ktraj.bnom().R() > 0.0){
        double vb = ktraj.velocity(tstart).Dot(ktraj.bnom().Unit())*KinKal::timeDirSign(tdir);
        xs.watchReflection(vb > 0.0 ? 1.0 : -1.0);
      }
    }
    unsigned ncross(0);
    while(ncross < maxCrossings_){
      bool extended = !xs.needsExtrapolation(ftraj,tdir) || ktrk.extrapolate(tdir,xs);
      if(xs.failed()){
        addFailure(ktrk,tdir,xs.error()); // the search failed, before or during KinKal's walk; the fit stays usable
        break;
      }
      if(!extended){
        addFailure(ktrk,tdir,ktrk.fitStatus().comment_); // KinKal marked the fit unusable while extending it
        break;
      }
      if(xs.hasCrossing()){
        if(volumeStop(ktrk,volumes,xs.crossing().inter_.time_)) break;
        size_t itg = xs.crossing().itarget_;
        auto const& tg = xs.targets()[itg];
        bool added = tg.effect_ == SweepTarget::calosupport ? supportCrossing(ktrk,xs,itg,xs.crossing().inter_,tdir,entries)
          : tg.effect_ == SweepTarget::volumeface ? volumeCrossing(ktrk,tg,xs.crossing().inter_,tdir,volumes)
          : addCrossing(ktrk,tg,xs.crossing().inter_,tdir);
        if(!added) break;
        xs.accept();
        ++ncross;
        if(tg.terminal_ || !ktrk.fitStatus().usable()) break;
      } else if(xs.reflected()) {
        if(volumeStop(ktrk,volumes,tdir == TimeDir::forwards ? ftraj.range().end() : ftraj.range().begin())) break;
        if(!reflect(xs,ftraj,tdir)) break;
      } else {
        volumeStop(ktrk,volumes,tdir == TimeDir::forwards ? ftraj.range().end() : ftraj.range().begin());
        break; // nothing left to reach, or MaxDt since the last crossing
      }
    }
    if(ncross >= maxCrossings_) addFailure(ktrk,tdir,"sweep exceeded " + std::to_string(maxCrossings_) + " crossings");
  }

  // A reflected track returns to the tracker or finishes crossing its reflecting element.
  template <class KTRAJ> bool KKExtrap::reflect(ExtrapolateSweep& xs, KinKal::ParticleTrajectory<KTRAJ> const& ftraj, TimeDir tdir) const {
    xs.watchReflection(0.0);
    auto const& tgts = xs.targets();
    if(backToTracker_){
      for(size_t itg = 0; itg < tgts.size(); ++itg){
        if(tgts[itg].sid_ == SurfaceId("TSDA")) xs.setActive(itg,false);
        if(tgts[itg].terminal_ && tgts[itg].sid_ == SurfaceId("TT_Front")) xs.setActive(itg,true);
      }
      return true;
    }
    double z = ftraj.position3(tdir == TimeDir::forwards ? ftraj.range().end() : ftraj.range().begin()).Z();
    SweepTarget::Effect keep(SweepTarget::record);
    for(auto const& tg : tgts){
      if(tg.effect_ == SweepTarget::ipashell && z > tg.zreglo_ && z < tg.zreghi_) keep = SweepTarget::ipashell;
      if(tg.effect_ == SweepTarget::stfoil && z < tg.zreghi_) keep = SweepTarget::stfoil;
    }
    if(keep == SweepTarget::record) return false;
    for(size_t itg = 0; itg < tgts.size(); ++itg)
      if(tgts[itg].drives_ && tgts[itg].effect_ != keep) xs.setActive(itg,false);
    return true;
  }

  template <class KTRAJ> bool KKExtrap::addCrossing(KKTrack<KTRAJ>& ktrk, SweepTarget const& tg, KinKal::Intersection const& inter, TimeDir tdir) const {
    if(debug_ > 0) std::cout << "KKExtrap: " << (tdir == TimeDir::forwards ? "forwards " : "backwards ") << tg.sid_ << " " << inter << std::endl;
    if(tg.effect_ == SweepTarget::record){
      ktrk.addIntersection(tg.sid_,inter);
      return true;
    }
    // a near miss (out of bounds, see ExtrapolateSweep) is added as an inactive xing: it records the material, but has no effect on the fit
    bool near = ExtrapolateSweep::nearMiss(tg,inter);
    double thick = tg.pipes_ ? tg.pipes_->wallDepth(inter.pos_) : tg.thick_;
    if(tg.crvsector_){
      // near a seam, the staggered layers are shared with the next sector. A near miss uses the closest point on the sector edge
      auto lpos = inter.pos_;
      if(near){
        auto const& rect = *tg.crvsector_->sector_;
        auto rel = lpos - rect.center();
        double u = std::clamp(rel.Dot(rect.uDirection()),-rect.uHalfLength(),rect.uHalfLength());
        double v = std::clamp(rel.Dot(rect.vDirection()),-rect.vHalfLength(),rect.vHalfLength());
        lpos = rect.center() + u*rect.uDirection() + v*rect.vDirection() + rel.Dot(rect.normal())*rect.normal();
      }
      thick *= tg.crvsector_->layerFraction(lpos,inter.pdir_);
    }
    if(tg.effect_ == SweepTarget::calopanel && thick <= 0.0) return true; // the pipe plane between the pipes
    if(tg.effect_ == SweepTarget::crvsector && thick <= 0.0){ ktrk.addIntersection(tg.sid_,inter); return true; } // inside the envelope but between layers
    if(!endPieceOwns(ktrk,tg.sid_,inter.time_,tdir)) return false;
    auto const& reftrajptr = tdir == TimeDir::backwards ? ktrk.fitTraj().frontPtr() : ktrk.fitTraj().backPtr();
    switch(tg.effect_) {
      case SweepTarget::cylshell:
      case SweepTarget::ipashell: {
        auto shell = std::make_shared<KKShellXing<KTRAJ,KinKal::Cylinder>>(tg.cyl_,tg.sid_,*tg.mat_,inter,reftrajptr,tg.thick_,intertol_,tg.elossrms_);
        if(!near && rangesOut(*shell,tdir)) return rangeOut(ktrk,tg,inter);
        if(tg.effect_ == SweepTarget::cylshell) ktrk.addMaterialCylXing(shell,tdir);
        else ktrk.addIPAXing(shell,tdir);
        return true;
      }
      case SweepTarget::stfoil: {
        auto shell = std::make_shared<KKShellXing<KTRAJ,KinKal::Annulus>>(tg.ann_,tg.sid_,*tg.mat_,inter,reftrajptr,tg.thick_,intertol_);
        if(!near && rangesOut(*shell,tdir)) return rangeOut(ktrk,tg,inter);
        ktrk.addSTXing(shell,tdir);
        return true;
      }
      case SweepTarget::planeshell:
      case SweepTarget::calopanel: {
        auto shell = std::make_shared<KKShellXing<KTRAJ,KinKal::Plane>>(tg.plane_,tg.sid_,*tg.mat_,inter,reftrajptr,thick,intertol_);
        if(!near && rangesOut(*shell,tdir)) return rangeOut(ktrk,tg,inter);
        ktrk.addMaterialPlaneXing(shell,tdir);
        return true;
      }
      case SweepTarget::crvsector: {
        auto shell = std::make_shared<KKShellXing<KTRAJ,KinKal::Rectangle>>(tg.rect_,tg.sid_,*tg.mat_,inter,reftrajptr,thick,intertol_);
        if(!near && rangesOut(*shell,tdir)) return rangeOut(ktrk,tg,inter);
        ktrk.addCRVXing(shell,tdir);
        return true;
      }
      case SweepTarget::trksupport: {
        // the rings the trajectory passes through around this crossing (ringIntervals), as one volume crossing with their summed path, placed here
        if(near) return true;
        auto const segs = ringIntervals(*reftrajptr,*tg.trksupport_,inter.time_);
        double const speed = reftrajptr->speed(inter.time_);
        double path(0.0);
        for(auto const& seg : segs) path += (seg.end_ - seg.begin_)*speed;
        if(path <= intertol_) return true;
        int const first = tdir == TimeDir::forwards ? segs.front().ring_ : segs.back().ring_;
        auto xing = std::make_shared<KKVolumeXing<KTRAJ>>(SurfaceId(SurfaceIdEnum::TT_Support,first+1),*tg.ringmat_,inter,reftrajptr,path,tdir);
        auto const veff = xing->volumeEffects();
        if(tdir == TimeDir::forwards && veff.range >= 0.0){
          // where the path in the rings, in time order, reaches the range
          double left = veff.range/speed, tstop = segs.back().end_;
          for(auto const& seg : segs){
            if(seg.end_ - seg.begin_ >= left){ tstop = seg.begin_ + left; break; }
            left -= seg.end_ - seg.begin_;
          }
          auto const& ftraj = ktrk.fitTraj();
          KinKal::Intersection stop(inter);
          stop.time_ = std::clamp(tstop,ftraj.range().begin(),ftraj.range().end());
          stop.pos_ = ftraj.position3(stop.time_);
          stop.pdir_ = ftraj.direction(stop.time_);
          return rangeOut(ktrk,tg,stop);
        }
        ktrk.addMaterialVolumeXing(xing,tdir);
        return true;
      }
      case SweepTarget::record:
        return true;
      case SweepTarget::calosupport:
      case SweepTarget::volumeface:
        break; // supportCrossing and volumeCrossing place their material
    }
    throw cet::exception("RECO") << "mu2e::KKExtrap: unexpected sweep effect for " << tg.sid_;
  }

  template <class KTRAJ> bool KKExtrap::endPieceOwns(KKTrack<KTRAJ>& ktrk, SurfaceId const& sid, double time, TimeDir tdir) const {
    // KinKal records why a fit became unusable (e.g. a failed domain walk); the direction just ends
    if(!ktrk.fitStatus().usable()) return false;
    auto const& ftraj = ktrk.fitTraj();
    auto const& endpiece = tdir == TimeDir::forwards ? ftraj.back() : ftraj.front();
    auto const& reftrajptr = tdir == TimeDir::backwards ? ftraj.frontPtr() : ftraj.backPtr();
    // the xing must reference that same piece
    if(!endpiece.range().inRange(time) || ftraj.nearestTraj(time) != reftrajptr){
      std::ostringstream reason;
      reason << "material crossing " << sid << " at " << time << " is not owned by the end piece " << endpiece.range();
      addFailure(ktrk,tdir,reason.str());
      return false;
    }
    return true;
  }

  // A track crossing a face of a passive material volume enters or leaves it. Where it leaves, the material along its path from where it entered
  // is added as one volume crossing, with the path length measured along the trajectory. A track leaving without a recorded entry (it entered
  // at an edge, within the intersection tolerance) is given the straight path back through the volume. A particle stopping inside ends the
  // forwards direction where it stops.
  template <class KTRAJ> bool KKExtrap::volumeCrossing(KKTrack<KTRAJ>& ktrk, SweepTarget const& tg, KinKal::Intersection const& inter,
      TimeDir tdir, VolumeStates& volumes) const {
    auto const& volume = *tg.volume_;
    if(debug_ > 0) std::cout << "KKExtrap: " << (tdir == TimeDir::forwards ? "forwards " : "backwards ") << tg.sid_ << " face " << inter << std::endl;
    double const sgn = KinKal::timeDirSign(tdir);
    VEC3 const dir = sgn*inter.pdir_; // direction of motion in the sweep
    auto& state = volumes[tg.volume_];
    double const speed = ktrk.fitTraj().nearestPiece(inter.time_).speed(inter.time_);
    if(dir.Dot(inter.norm_) < 0.0){
      // entering through this face (the face normals point out); a second face at a corner doesn't move the entry
      if(!state.inside_){
        state.inside_ = true;
        state.entry_ = inter.time_;
        state.tg_ = &tg;
        state.stop_ = std::numeric_limits<double>::quiet_NaN();
        if(tdir == TimeDir::forwards){
          // a path through the volume is at most its diagonal, unless the trajectory curls inside it
          auto const& reftrajptr = ktrk.fitTraj().backPtr();
          double const diag = (volume.box_.high()-volume.box_.low()).R();
          // above the Bethe-Bloch minimum the loss rate falls as the particle slows, so one still above it after losing the entry rate along
          // the diagonal can't stop in the volume
          static constexpr double minIonBetaGamma = 4.0; // above the minimum ionization at beta gamma ~3.5
          double const mass = reftrajptr->mass(), mom = reftrajptr->momentum();
          double const dedx = -(tg.mat_->ionizationEnergyLossBetheMean(mom,1.0,mass) + tg.mat_->radiationEnergyLoss(mom,1.0,mass));
          if(reftrajptr->energy() - diag*dedx < mass*std::sqrt(1.0 + minIonBetaGamma*minIonBetaGamma)){
            KKVolumeXing<KTRAJ> probe(tg.sid_,*tg.mat_,inter,reftrajptr,diag,tdir);
            double range = probe.volumeEffects().range;
            if(range >= 0.0) state.stop_ = inter.time_ + range/speed;
          }
        }
      }
      return true;
    }
    // leaving; a second face at a corner adds nothing
    double path(0.0);
    if(state.inside_){
      path = std::fabs(inter.time_-state.entry_)*speed;
      state.inside_ = false;
    } else {
      double chord = volume.chord(inter.pos_,-dir);
      if(!std::isfinite(state.exit_) || std::fabs(inter.time_-state.exit_)*speed >= chord) path = chord;
    }
    state.exit_ = inter.time_;
    state.stop_ = std::numeric_limits<double>::quiet_NaN();
    if(path <= intertol_) return true;
    if(!endPieceOwns(ktrk,tg.sid_,inter.time_,tdir)) return false;
    auto const& ftraj = ktrk.fitTraj();
    auto const& reftrajptr = tdir == TimeDir::backwards ? ftraj.frontPtr() : ftraj.backPtr();
    auto xing = std::make_shared<KKVolumeXing<KTRAJ>>(tg.sid_,*tg.mat_,inter,reftrajptr,path,tdir);
    auto const veff = xing->volumeEffects();
    if(veff.range >= 0.0){
      KinKal::Intersection stop(inter);
      stop.time_ = inter.time_ + (veff.range - path)/speed; // forwards in time from the entry
      stop.pos_ = ftraj.position3(stop.time_);
      return rangeOut(ktrk,tg,stop);
    }
    ktrk.addMaterialVolumeXing(xing,tdir);
    return true;
  }

  // The passage through the support rings of a trajectory crossing the ring cylinder at 'time': from where it entered the radial span of the
  // rings to where it leaves it, or to midway to a neighbouring crossing of the cylinder, which owns the rest. Walked along the trajectory in
  // steps well below the ring width, each ring boundary found by bisection. Returns the intervals inside a ring, in time order.
  template <class KTRAJ> std::vector<KKExtrap::RingInterval> KKExtrap::ringIntervals(KTRAJ const& traj, KKGeom::TrackerSupport const& sup, double time) const {
    static constexpr double step = 2.0; // mm
    static constexpr double maxPath = 3000.0; // mm along the trajectory in each direction; only a looper inside the span goes further
    static constexpr int nBisect = 30;
    double const dt = step/traj.speed(time);
    double const rcyl = sup.ringSurface_->radius();
    auto rho = [&traj](double t){ return traj.position3(t).Rho(); };
    auto ringAt = [&traj,&sup](double t){ return sup.ringAt(traj.position3(t)); };
    // the time between ta and tb where pred changes, pred(ta) != pred(tb)
    auto bisect = [](double ta, double tb, auto const& pred){
      bool const pa = pred(ta);
      for(int i = 0; i < nBisect; ++i){
        double const tm = 0.5*(ta + tb);
        if(pred(tm) == pa) ta = tm; else tb = tm;
      }
      return 0.5*(ta + tb);
    };
    double lim[2] = {time,time};
    for(int idir = 0; idir < 2; ++idir){
      double const sgn = idir == 0 ? -1.0 : 1.0;
      bool const outside = rho(time + 0.5*sgn*dt) > rcyl; // the side of the cylinder the trajectory is on, leaving the crossing this way
      double t = time;
      for(int istep = 0; istep*step < maxPath; ++istep){
        double const tn = t + sgn*dt;
        double const r = rho(tn);
        lim[idir] = tn;
        if(r <= sup.rmin_ || r >= sup.rmax_) break;
        if((r > rcyl) != outside){
          lim[idir] = 0.5*(time + bisect(t,tn,[&rho,rcyl](double tt){ return rho(tt) > rcyl; }));
          break;
        }
        t = tn;
      }
    }
    std::vector<RingInterval> segs;
    int const nstep = std::max(1,static_cast<int>(std::ceil((lim[1] - lim[0])/dt)));
    double const h = (lim[1] - lim[0])/nstep;
    double ta = lim[0];
    int ra = ringAt(ta);
    if(ra >= 0) segs.push_back({ta,ta,ra});
    for(int istep = 1; istep <= nstep; ++istep){
      double const tb = lim[0] + istep*h;
      int const rb = ringAt(tb);
      if((ra >= 0) != (rb >= 0)){
        double const tx = bisect(ta,tb,[&ringAt](double tt){ return ringAt(tt) >= 0; });
        if(rb >= 0) segs.push_back({tx,tx,rb});
        else segs.back().end_ = tx;
      }
      ta = tb; ra = rb;
    }
    if(ra >= 0) segs.back().end_ = lim[1];
    return segs;
  }

  // A particle that entered a volume forwards and stops before the next crossing (or before the sweep ends at time) ranges out where it stops.
  template <class KTRAJ> bool KKExtrap::volumeStop(KKTrack<KTRAJ>& ktrk, VolumeStates& volumes, double time) const {
    for(auto& [volume,state] : volumes){
      if(!state.inside_ || !std::isfinite(state.stop_) || state.stop_ >= time) continue;
      auto const& ftraj = ktrk.fitTraj();
      KinKal::Intersection stop;
      stop.time_ = std::clamp(state.stop_,ftraj.range().begin(),ftraj.range().end());
      stop.pos_ = ftraj.position3(stop.time_);
      stop.pdir_ = ftraj.direction(stop.time_);
      state.inside_ = false;
      rangeOut(ktrk,*state.tg_,stop);
      return true;
    }
    return false;
  }

  // A track moving downstream onto a crystal case front enters the case there, or, from the disk hole, through the case
  // inner cylinder (see caloSupportXings). The first material is added at the entry and the other where the track then
  // reaches the carbon fiber ring inner radius, each as a thin shell with the straight-line path through it from the entry.
  template <class KTRAJ> bool KKExtrap::supportCrossing(KKTrack<KTRAJ>& ktrk, ExtrapolateSweep& xs, size_t itg,
      KinKal::Intersection const& inter, TimeDir tdir, SupportEntries& entries) const {
    using Support = KKGeom::CaloInnerSupport;
    auto const& tgts = xs.targets();
    auto const& tg = tgts[itg];
    auto const& support = *tg.support_;
    auto part = [&](SweepTarget::SupportPart sp){
      for(size_t jtg = 0; jtg < tgts.size(); ++jtg)
        if(tgts[jtg].support_ == tg.support_ && tgts[jtg].part_ == sp) return jtg;
      throw cet::exception("RECO") << "mu2e::KKExtrap: missing calorimeter support target for " << tg.sid_;
    };
    if(debug_ > 0) std::cout << "KKExtrap: calo support " << tg.sid_ << " part " << tg.part_ << " " << inter << std::endl;
    auto shell = [&](Support::Crossing xing, double path){
      GeomHandle<mu2e::KKMaterial> kkmat_h;
      SweepTarget mt;
      mt.sid_ = support.surfaceId(xing);
      mt.mat_ = &*kkmat_h->material(support.materialName(Support::material(xing)));
      mt.thick_ = path*std::fabs(inter.norm_.Dot(inter.pdir_));
      if(xing == Support::alFront || xing == Support::cfFront){
        mt.effect_ = SweepTarget::planeshell;
        mt.plane_ = support.front();
      } else {
        mt.effect_ = SweepTarget::cylshell;
        mt.cyl_ = xing == Support::alHole ? support.inner() : support.cfInner();
      }
      return addCrossing(ktrk,mt,inter,tdir);
    };
    auto enter = [&](Support::Crossing first, Support::Crossing second){
      auto paths = support.pathLengths(inter.pos_,inter.pdir_);
      if(paths[Support::material(first)] > 0.0 && !shell(first,paths[Support::material(first)])) return false;
      if(paths[Support::material(second)] > 0.0){
        entries[tg.support_] = SupportEntry{paths[Support::material(second)],second,inter.time_};
        xs.setActive(part(SweepTarget::cfring),true);
      }
      return true;
    };
    switch(tg.part_){
      case SweepTarget::casefront: {
        double rho = support.transverseRadius(inter.pos_);
        if(inter.pdir_.Z() <= 0.0 || rho >= support.rcrystal()) return true; // moving upstream, or onto the crystals, where it showers
        if(rho < support.rin()){
          xs.setActive(part(SweepTarget::casehole),true); // in the disk hole: the case is entered through its inner cylinder
          return true;
        }
        bool oncf = rho >= support.rcf();
        return enter(oncf ? Support::cfFront : Support::alFront, oncf ? Support::alRing : Support::cfRing);
      }
      case SweepTarget::casehole:
        return enter(Support::alHole,Support::cfRing);
      case SweepTarget::cfring: {
        auto const& entry = entries.at(tg.support_);
        if(inter.time_ == entry.time_) return true;
        return shell(entry.xing_,entry.path_);
      }
    }
    return true;
  }
}
#endif
