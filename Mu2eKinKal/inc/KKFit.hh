#ifndef Mu2eKinKal_KKFit_hh
#define Mu2eKinKal_KKFit_hh
//
// helper class for constructing KinKal Fits using Mu2e data
//
#include "Offline/Mu2eKinKal/inc/KKStrawHit.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHitCluster.hh"
#include "Offline/Mu2eKinKal/inc/KKTrack.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawXing.hh"
#include "Offline/KinKalGeom/inc/KKMaterial.hh"
#include "Offline/Mu2eKinKal/inc/KKCaloHit.hh"
#include "Offline/Mu2eKinKal/inc/KKFitUtilities.hh"
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include "Offline/Mu2eKinKal/inc/WireHitState.hh"
// art includes
#include "canvas/Persistency/Common/Ptr.h"
#include "art/Framework/Principal/Handle.h"
// mu2e Includes
#include "Offline/TrackerConditions/inc/StrawResponse.hh"
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/DataProducts/inc/StrawIdMask.hh"
#include "Offline/DataProducts/inc/IndexMap.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/StrawFlag.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/StrawHitIndex.hh"
#include "Offline/RecoDataProducts/inc/KalSeedAssns.hh"
#include "Offline/RecoDataProducts/inc/KalIntersection.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "Offline/KinKalGeom/inc/KinKalGeom.hh"
#include "Offline/Mu2eKinKal/inc/CaloMaterialLayers.hh"
#include "Offline/Mu2eKinKal/inc/KKShellXing.hh"
// geometry
#include "Offline/KinKalGeom/inc/Tracker.hh"
// KinKal includes
#include "KinKal/Fit/Status.hh"
#include "KinKal/Fit/Config.hh"
#include "KinKal/Fit/Domain.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/Trajectory/PiecewiseClosestApproach.hh"
#include "KinKal/Trajectory/SensorLine.hh"
// Other
#include "cetlib_except/exception.h"
#include <memory>
#include <cmath>
#include <limits>
#include <algorithm>

using std::endl;

namespace mu2e {
  using KinKal::SensorLine;
  using KinKal::TimeRange;
  using KinKal::Status;
  using KinKal::BFieldMap;
  using StrawHitIndexCollection = std::vector<StrawHitIndex>;
  using Mu2eKinKal::KKFitConfig;
  using CCHandle = art::Handle<CaloClusterCollection>;
  template <class KTRAJ> class KKFit {
    public:
      // fit configuration
      using KKTRK = KKTrack<KTRAJ>;
      using KKTRKPTR = std::unique_ptr<KKTRK>;
      using PTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
      using PTRAJPTR = std::unique_ptr<PTRAJ>;
      using PCA = KinKal::PiecewiseClosestApproach<KTRAJ,SensorLine>;
      using CA = KinKal::ClosestApproach<KTRAJ,SensorLine>;
      using KKHIT = KinKal::Measurement<KTRAJ>;
      using KKMAT = KinKal::Material<KTRAJ>;
      using KKSTRAWHIT = KKStrawHit<KTRAJ>;
      using KKSTRAWHITPTR = std::shared_ptr<KKSTRAWHIT>;
      using KKSTRAWHITCOL = std::vector<KKSTRAWHITPTR>;
      using KKSTRAWHITCLUSTER = KKStrawHitCluster<KTRAJ>;
      using KKSTRAWHITCLUSTERPTR = std::shared_ptr<KKSTRAWHITCLUSTER>;
      using KKSTRAWHITCLUSTERCOL = std::vector<KKSTRAWHITCLUSTERPTR>;
      using KKSTRAWHITCLUSTERER = KKStrawHitClusterer<KTRAJ>;
      using KKSTRAWXING = KKStrawXing<KTRAJ>;
      using KKSTRAWXINGPTR = std::shared_ptr<KKSTRAWXING>;
      using KKSTRAWXINGCOL = std::vector<KKSTRAWXINGPTR>;
      using KKCALOHIT = KKCaloHit<KTRAJ>;
      using KKCALOHITPTR = std::shared_ptr<KKCALOHIT>;
      using KKCALOHITCOL = std::vector<KKCALOHITPTR>;
      using PARAMHIT = KinKal::ParameterHit<KTRAJ>;
      using PARAMHITPTR = std::shared_ptr<PARAMHIT>;
      using PARAMHITCOL = std::vector<PARAMHITPTR>;
      //      using KKPANELHIT = KKPanelHit<KTRAJ>;
      using MEAS = KinKal::Hit<KTRAJ>;
      using MEASPTR = std::shared_ptr<MEAS>;
      using MEASCOL = std::vector<MEASPTR>;
      using EXING = KinKal::ElementXing<KTRAJ>;
      using EXINGPTR = std::shared_ptr<EXING>;
      using EXINGCOL = std::vector<EXINGPTR>;
      using DOMAINPTR = std::shared_ptr<KinKal::Domain>;
      using DOMAINCOL = std::set<DOMAINPTR>;
      enum SaveTraj {none=0, full, detector, t0seg};
      // construct from fit configuration objects
      explicit KKFit(KKFitConfig const& fitconfig);
      // helper functions used to create components of the fit
      // Make KKStrawHits from ComboHits
      bool makeStrawHits(Tracker const& tracker,StrawResponse const& strawresponse, BFieldMap const& kkbf,
          PTRAJ const& ptraj, ComboHitCollection const& chcol, StrawHitIndexCollection const& strawHitIdxs,
          KKSTRAWHITCOL& hits, KKSTRAWXINGCOL& exings) const;
      void makeSeedParamHit(KTRAJ const& seedtraj, std::vector<double> const& paramconstraints, PARAMHITCOL& paramhits) const;
      // regrow KKTrack components from a KalSeed
      bool regrowComponents(KalSeed const& kseed, ComboHitCollection const& chcol, mu2e::IndexMap const& strawindexmap,
          Tracker const& tracker,Calorimeter const& calo, StrawResponse const& strawresponse,BFieldMap const& kkbf,
          PTRAJPTR& ptraj, KKSTRAWHITCOL& strawhits, KKCALOHITCOL& calohits, PARAMHITCOL& paramhits,
          KKSTRAWXINGCOL& exings, DOMAINCOL& domains) const;
      std::shared_ptr<SensorLine> caloAxis(CaloCluster const& cluster, Calorimeter const& calo) const; // should come from CaloCluster TODO
      bool makeCaloHit(CCPtr const& cluster, Calorimeter const& calo, PTRAJ const& pktraj, KKCALOHITCOL& hits) const;
      // extend a track with a new configuration, optionally searching for and adding hits and straw material
      void extendTrack(Config const& config, BFieldMap const& kkbf, Tracker const& tracker,
          StrawResponse const& strawresponse, ComboHitCollection const& chcol,
          Calorimeter const& calo, CCHandle const& cchandle,
          KKTRK& kktrk) const;
      // sample the fit at the specificed surfaces
      void sampleFit(KKTRK& kktrk) const;
      // compute metaunbiased straw hit information by refitting with each hit excluded
      void metaUnbiasStrawHits(Config const& muconfig, KKTRK& kktrk) const;
      // save the complete fit trajectory as a seed
      KalSeed createSeed(KKTRK const& kktrk, TrkFitFlag const& seedflag, Calorimeter const& calo, Tracker const& nominalTracker, TrackerStatus const& trackerStatus) const;
      TimeRange range(KKSTRAWHITCOL const& strawhits, KKCALOHITCOL const& calohits, KKSTRAWXINGCOL const& strawxings) const; // time range from a set of hits and element Xings
      bool useCalo() const { return usecalo_; }
      bool correctMaterial() const { return matcorr_; }
      bool addMaterial() const { return addmat_; }
      bool addHits() const { return addhits_; }
      auto const& strawHitClusterer() const { return shclusterer_; }
    private:
      void fillTrackerInfo(Tracker const& tracker) const;
      void addStrawHits(Tracker const& tracker,StrawResponse const& strawresponse, BFieldMap const& kkbf,
          KKTRK const& kktrk, ComboHitCollection const& chcol, KKSTRAWHITCOL& hits,KKSTRAWXINGCOL& addexings) const;
      void addStraws(Tracker const& tracker, KKTRK const& kktrk, KKSTRAWXINGCOL& addexings) const;
      void addCaloHit(Calorimeter const& calo, KKTRK& kktrk, CCHandle cchandle, KKCALOHITCOL& hits) const;
      void addCaloMaterial(KKTRK& kktrk) const;
      void sampleFit(KKTRK const& kktrk,KalIntersectionCollection& inters) const; // sample fit at the surfaces specified in the config
      int print_;
      unsigned minNStrawHits_;
      bool matcorr_, addhits_, addmat_, usecalo_, addcalomat_; // flags
      KKSTRAWHITCLUSTERER shclusterer_; // functor to cluster KKStrawHits
      // CaloHit configuration
      double caloDt_; // calo time offset; should come from proditions TODO!
      double caloPosRes_; // calo cluster transverse position resolution; should come from proditions or CaloCluster TODO!
      double caloTimeRes_; // calo cluster time resolution; should come from proditions or CaloCluster TODO!
      double caloPropSpeed_; // effective light propagation speed in a crystal (including reflections).  Should come from prodtions TODO
      double minCaloEnergy_; // minimum CaloCluster energy
      double maxCaloDt_; // maximum track-calo time difference
      double maxCaloDoca_; // maximum track-calo DOCA
      // straw hit creation and processing
      double tprec_; // TPOCA calculation nominal precision
      StrawHitFlag addsel_, addrej_; // selection and rejection flags when adding hits
      // parameters controlling adding hits
      float maxStrawHitDoca_, maxStrawHitDt_, maxSeedStrawHitDt_, maxStrawDoca_, maxStrawDocaCon_, maxStrawUposBuff_;
      int maxDStraw_; // maximum distance from the track a strawhit can be to consider it for adding.
      // cached info computed from the tracker, used in hit adding; these must be lazy-evaluated as the tracker doesn't exist on construction
      mutable double strawradius_ = 0;
      mutable double ymin_ = 0, ymax_ = 0, umax_ = 0; // panel-level info
      mutable double rmin_ = 0, rmax_ = 0; // plane-level info
      mutable double spitch_ = 0;
      mutable bool needstrackerinfo_ = true;
      double intertol_; // surface intersection tolerance (mm)
      bool sampleinrange_, sampleinbounds_; // require samples to be in range or on surface
      SaveTraj savetraj_; // trajectory saving option
      bool savedomains_; // save domain bounds
      bool skipStrawCheck_;
      double addStrawMinDz_;
      int strawNBuffer_;
      bool saveHitCalib_;
      bool savematxings_; // save generic (post-extrapolation) passive material Xings in the KalSeed
      SurfaceIdCollection ssids_;
  };

  template <class KTRAJ> KKFit<KTRAJ>::KKFit(KKFitConfig const& fitconfig) :
    print_(fitconfig.printLevel()),
    minNStrawHits_(fitconfig.minNStrawHits()),
    matcorr_(fitconfig.matCorr()),
    addhits_(fitconfig.addHits()),
    addmat_(fitconfig.addMaterial()),
    usecalo_(fitconfig.useCaloCluster()),
    addcalomat_(fitconfig.addCaloMaterial()),
    shclusterer_(StrawIdMask(fitconfig.strawHitClusterLevel()),fitconfig.strawHitClusterDeltaStraw(),fitconfig.strawHitClusterDeltaT()),
    caloDt_(fitconfig.caloDt()),
    caloPosRes_(fitconfig.caloPosRes()),
    caloTimeRes_(fitconfig.caloTimeRes()),
    caloPropSpeed_(fitconfig.caloPropSpeed()),
    minCaloEnergy_(fitconfig.minCaloEnergy()),
    maxCaloDt_(fitconfig.maxCaloDt()),
    maxCaloDoca_(fitconfig.maxCaloDoca()),
    tprec_(fitconfig.tpocaPrec()),
    addsel_(fitconfig.addHitSelect()),
    addrej_(fitconfig.addHitReject()),
    maxStrawHitDoca_(fitconfig.maxStrawHitDOCA()),
    maxStrawHitDt_(fitconfig.maxStrawHitDt()),
    maxSeedStrawHitDt_(fitconfig.maxSeedStrawHitDt()),
    maxStrawDoca_(fitconfig.maxStrawDOCA()),
    maxStrawDocaCon_(fitconfig.maxStrawDOCAConsistency()),
    maxStrawUposBuff_(fitconfig.maxStrawUposBuff()),
    maxDStraw_(fitconfig.maxDStraw()),
    intertol_(fitconfig.interTol()),
    sampleinrange_(fitconfig.sampleInRange()),
    sampleinbounds_(fitconfig.sampleInBounds()),
    savedomains_(fitconfig.saveDomains()),
    skipStrawCheck_(fitconfig.skipStrawCheck()),
    addStrawMinDz_(fitconfig.addStrawMinDz()),
    strawNBuffer_(fitconfig.strawNBuffer()),
    saveHitCalib_(fitconfig.saveHitCalib()),
    savematxings_(fitconfig.saveMatXings())
  {
    if (fitconfig.saveTraj() == "T0") {
      savetraj_ = t0seg;
    } else if (fitconfig.saveTraj() == "Full") {
      savetraj_ = full;
    } else if (fitconfig.saveTraj() == "Detector") {
      savetraj_ = detector;
    } else if (fitconfig.saveTraj() == "None") {
      savetraj_ = none;
    } else {
      throw cet::exception("RECO")<<"mu2e::KKFit: unknown trajectory option "<< fitconfig.saveTraj() << endl;
    }
    // surfaces to sample; this interface is deprecatecd and should be replaced with extrapolation TODO
    for(auto const& sidname : fitconfig.sampleSurfaces()){
      ssids_.push_back(SurfaceId(sidname,SurfaceId::allIndices_)); // match all elements
    }
  }

  template <class KTRAJ> bool KKFit<KTRAJ>::makeStrawHits(Tracker const& tracker,StrawResponse const& strawresponse,BFieldMap const& kkbf,
      PTRAJ const& ptraj, ComboHitCollection const& chcol, StrawHitIndexCollection const& strawHitIdxs,
      KKSTRAWHITCOL& hits, KKSTRAWXINGCOL& exings) const {
    unsigned ngood(0);
    GeomHandle<mu2e::KKMaterial> kkmat_h;
    auto const& smat = kkmat_h->strawMaterial();
    // loop over the individual straw combo hits
    for(auto strawidx : strawHitIdxs) {
      const ComboHit& combohit(chcol.at(strawidx));
      if(combohit.mask().level() != StrawIdMask::uniquestraw){
        throw cet::exception("RECO")<<"mu2e::KKFit: ComboHit error"<< endl;
      }
      const Straw& straw = tracker.getStraw(combohit.strawId());
      auto wline = Mu2eKinKal::hitLine(combohit,straw,strawresponse); // points from the signal to the straw center
      double htime = combohit.correctedTime();
      // use the hit z position to estimate the particle time.
      auto hpos = wline->position3(htime);
      auto ppos = ptraj.position3(htime);
      auto vel = ptraj.velocity(htime);
      double ptime = htime;
      if (vel.Z() != 0)
        ptime += (hpos.Z()-ppos.Z())/vel.Z();
      CAHint hint(ptime,htime);
      // compute PCA between the seed trajectory and this straw
      PCA pca(ptraj, wline, hint, tprec_ );
      // a TOCA far from the measured time is on the wrong turn of the seed; such a hit would stretch the fit time range
      if(maxSeedStrawHitDt_ > 0.0 && fabs(pca.particleToca() - htime) > maxSeedStrawHitDt_) continue;
      // create the hit.  Note these may initially be unusable
      hits.push_back(std::make_shared<KKSTRAWHIT>(kkbf, pca, combohit, straw, strawidx, strawresponse));
      // create the material crossing, including this reference
      if(matcorr_){
        auto sline = Mu2eKinKal::strawLine(straw,pca.particleToca()); // line down the straw axis center
        CAHint hint(pca.particleToca(),pca.sensorToca());
        PCA spca(ptraj, sline, hint, tprec_ );
        exings.push_back(std::make_shared<KKSTRAWXING>(hits.back(),static_cast<CA const&>(spca),smat,straw));
      }
      if(hits.back()->hitState().usable())ngood++;
    }
    return ngood >= minNStrawHits_;
  }

  template <class KTRAJ> void KKFit<KTRAJ>::makeSeedParamHit(KTRAJ const& seedtraj, std::vector<double> const& paramconstraints, PARAMHITCOL& paramhits) const {
    std::array<bool,KinKal::NParams()> mask = {false};
    KinKal::Parameters cparams = seedtraj.params();
    for (size_t ipar=0;ipar<KinKal::NParams();ipar++){
      for (size_t jpar=0;jpar<KinKal::NParams();jpar++){
        cparams.covariance()[ipar][jpar] = 0.0;
      }
      if (paramconstraints[ipar] > 0){
        mask[ipar] = true;
        cparams.covariance()[ipar][ipar] = paramconstraints[ipar]*paramconstraints[ipar];
      }else{
        cparams.covariance()[ipar][ipar] = 1.0; // otherwise inversion fails
      }
    }
    paramhits.push_back(std::make_shared<PARAMHIT>(seedtraj.range().mid(),seedtraj,cparams,mask));
  }

  template <class KTRAJ> bool KKFit<KTRAJ>::regrowComponents(KalSeed const& kseed, // primary event input
      ComboHitCollection const& chcol, mu2e::IndexMap const& strawindexmap, // ancillary event input
      Tracker const& tracker,Calorimeter const& calo, // geometries
      StrawResponse const& strawresponse,BFieldMap const& kkbf, // other conditions
      PTRAJPTR& ptraj, KKSTRAWHITCOL& strawhits, KKCALOHITCOL& calohits, PARAMHITCOL& paramhits,
      KKSTRAWXINGCOL& exings, DOMAINCOL& domains) const { // return values
    GeomHandle<mu2e::KKMaterial> kkmat_h;
    auto const& smat = kkmat_h->strawMaterial();
    unsigned ngood(0), nactive(0), nsactive(0);
    // loop over the TrkStrawHitSeeds in this KalSeed
    for(auto const& tshs : kseed.hits()) {
      const Straw& straw = tracker.getStraw(tshs.strawId());
      // find the corresponding ComboHit using the index map ( the tshs index is WRT the original ComboHit collection)
      auto ifind = strawindexmap.map().find(tshs.index());
      if(ifind == strawindexmap.map().end())throw cet::exception("RECO")<<"mu2e::KKFit: map index not found"<< tshs.index() << endl;
      auto chindex = ifind->second;
      auto const& combohit = chcol.at(chindex);
      auto wline = Mu2eKinKal::hitLine(combohit,straw,strawresponse); // points from the signal to the straw center
      // use the recorded TOCA to initialize the POCA
      CAHint hint(tshs.particleToca(),tshs.sensorToca());
      PCA pca(*ptraj, wline, hint, tprec_ );
      // create the hit.  Note these may initially be unusable
      strawhits.push_back(std::make_shared<KKSTRAWHIT>(kkbf, pca, combohit, straw, tshs.index(), strawresponse)); // use original index, so the KSeed can be re-persisted
      // set the hit state according to what it was in the fit
      strawhits.back()->setState(tshs.wireHitState());
      if(strawhits.back()->hitState().usable())ngood++;
      if(strawhits.back()->hitState().active())nactive++;
      // create the straw Xing for the associated straw, including the hit reference
    }
    if(usecalo_ && kseed.caloCluster()){
      makeCaloHit(kseed.caloCluster(),calo,*ptraj,calohits);
    }
    for (auto const& paramhit : kseed.paramHits()){
      paramhits.push_back(std::make_shared<PARAMHIT>(paramhit.time(),*ptraj,paramhit.params(),paramhit.pmask()));
    }
    if(matcorr_){
      // add Straw Xings for straws without hits
      for(auto const& sx : kseed.straws()){
        auto const& straw = tracker.getStraw(sx._straw);
        auto sline = Mu2eKinKal::strawLine(straw,sx._toca); // line down the straw axis center
        CAHint hint(sx._toca,sx._toca);
        PCA pca(*ptraj, sline, hint, tprec_ );
        // find the associated hit (if any)
        KKSTRAWHITPTR shptr;
        if(sx.hasHit()){
          for (auto const& sh : strawhits){
            if(sh->strawId() == sx._straw && fabs(sh->time()-pca.particleToca()) < 10.0){// time cude is crude FIXME!
              shptr = sh;
              break;
            }
          }
        }
        exings.push_back(std::make_shared<KKSTRAWXING>(shptr,static_cast<CA>(pca),smat,straw,sx.active()));
        if(sx.active())nsactive++;
      }
    }
    // create domains from the domain boundaries. Use the traj bnom, as that's guaranteed to be consistent
    if(kseed.domainBounds().size() > 0){
      for(size_t idb = 0; idb < kseed.domainBounds().size()-1;++idb){
        double tstart = kseed.domainBounds()[idb];
        double trange = kseed.domainBounds()[idb+1] - tstart;
        double tmid = tstart + 0.5*trange;
        auto domainptr = std::make_shared<KinKal::Domain>(tstart,trange,ptraj->nearestPiece(tmid).bnom());
        domains.emplace(domainptr);
      }
    }

    return ngood >= minNStrawHits_;
  }

  template <class KTRAJ> std::shared_ptr<SensorLine> KKFit<KTRAJ>::caloAxis(CaloCluster const& cluster, Calorimeter const& calo) const {
    // move cluster COG into the tracker frame.  COG is at the front face of the disk
    CLHEP::Hep3Vector cog = calo.mu2eToTracker(calo.diskFFToMu2e( cluster.diskID(), cluster.cog3Vector()));
    // project this along the crystal axis to the SIPM, which is at the back.  This is the point the time measurement corresponds to
    VEC3 ffcog(cog);
    double lcrystal = calo.G4Info().get<double>("crystalZLength"); // text-keyed lookup is very inefficient FIXME!
    VEC3 crystalF2B = VEC3(0.0,0.0,lcrystal); // this should come directly from the calogeometry, TODO
    VEC3 sipmcog = ffcog + crystalF2B;
    // create the SensorLine trajectory from this information: signal goes towards the sipm
    return std::make_shared<SensorLine>(sipmcog,ffcog,cluster.time()+caloDt_,caloPropSpeed_);
  }

  template <class KTRAJ> bool KKFit<KTRAJ>::makeCaloHit(CCPtr const& cluster, Calorimeter const& calo, PTRAJ const& pktraj, KKCALOHITCOL& hits) const {
    bool retval(false);
    auto caxis = caloAxis(*cluster,calo);
    // find the time the seed traj passes the middle of the crystal to form the hint
    auto pmid = caxis->position3(caxis->timeAtMidpoint());
    double zt = pktraj.zTime(pmid.Z(),pktraj.range().end());
    CAHint hint( zt, caxis->measurementTime());
    // compute a preliminary PCA between the seed trajectory and the cluster axis
    auto pca = PCA(pktraj, caxis, hint, tprec_ );
    if(pca.usable() && fabs(pca.doca()) < maxCaloDoca_ && fabs(pca.deltaT()) < maxCaloDt_){
      // check that CA is within the active volume of the calorimeter
      double dz = pca.sensorPoca().Z() - caxis->position3(caxis->measurementTime()).Z();
      if( dz > -caxis->length() -maxCaloDoca_ && dz < maxCaloDoca_) {
        //        double tvar = cluster->timeErr()*cluster->timeErr(); the returned value seems unphysically smalL, ~70 ps.
        double tvar = caloTimeRes_*caloTimeRes_; // temporary kludge, this number comes from MDC2020 sim studies.  FIXME
        double wvar = caloPosRes_*caloPosRes_;
        hits.push_back(std::make_shared<KKCALOHIT>(cluster,pca,tvar,wvar));
        retval = true;
      }
    }
    return retval;
  }

  template <class KTRAJ> void KKFit<KTRAJ>::extendTrack(Config const& exconfig, BFieldMap const& kkbf, Tracker const& tracker,
      StrawResponse const& strawresponse, ComboHitCollection const& chcol,
      Calorimeter const& calo, CCHandle const& cchandle,
      KKTRK& kktrk) const {
    KKSTRAWHITCOL addstrawhits;
    KKCALOHITCOL addcalohits;
    KKSTRAWXINGCOL addstrawxings;
    if(addhits_)addStrawHits(tracker, strawresponse, kkbf, kktrk, chcol, addstrawhits, addstrawxings );
    if(matcorr_ && addmat_)addStraws(tracker, kktrk, addstrawxings);
    if(addhits_ && usecalo_ && kktrk.caloHits().size()==0)addCaloHit(calo, kktrk, cchandle, addcalohits);
    if(print_ > 1){
      std::cout << "KKTrk extension adding "
        << addstrawhits.size() << " StrawHits and "
        << addcalohits.size() << " CaloHits and "
        << addstrawxings.size() << " Straw Xings" << std::endl;
    }
    kktrk.extendTrack(exconfig,addstrawhits,addstrawxings,addcalohits);
    if(matcorr_ && addcalomat_ && kktrk.fitStatus().usable())addCaloMaterial(kktrk);
  }

  // Add the calorimeter front panel material crossed between the tracker and the end of the fit to the fit. The
  // crossings are found by intersecting the fit trajectory with the front panels, from the straw hit nearest the
  // calorimeter end of the fit (the CaloHit if there is one, otherwise the end at larger z) to that end of the fit.
  // The search runs to the end of the fit, not just to the CaloHit: the fit extends past its last measurement, and
  // KKExtrap only adds crossings beyond the end of the fit, so crossings between the two would otherwise be lost.
  // Adding material moves the trajectory downstream of it, which can move a crossing near the panel inner edge from
  // the hole onto the panel, so the search is repeated after each refit for the layers not yet in the fit.
  // The crystal case inner support rings crossed by tracks entering the case at its inner edge are added the same way.
  // Front panel material isn't added when the fit is regrown TODO
  template <class KTRAJ> void KKFit<KTRAJ>::addCaloMaterial(KKTRK& kktrk) const {
    using KKMATRECXING = typename KKTRK::KKMATRECXING;
    static const unsigned maxpass(3);
    GeomHandle<mu2e::KinKalGeom> kkg_h;
    GeomHandle<mu2e::KKMaterial> kkmat_h;
    auto layers = caloMaterialLayers(*kkg_h);
    for(unsigned ipass=0; ipass < maxpass && kktrk.fitStatus().usable(); ++ipass){
      // the refit replaces the fit trajectory
      auto const& ptraj = kktrk.fitTraj();
      double tcalo;
      if(kktrk.caloHits().size() > 0)
        tcalo = kktrk.caloHits().front()->time();
      else
        tcalo = ptraj.position3(ptraj.range().end()).Z() > ptraj.position3(ptraj.range().begin()).Z() ? ptraj.range().end() : ptraj.range().begin();
      // search between the last straw hit and the end of the fit beyond the CaloHit
      double tlast = tcalo < ptraj.range().mid() ? ptraj.range().end() : ptraj.range().begin();
      for(auto const& strawhit : kktrk.strawHits()){
        double tstraw = strawhit->time();
        if(fabs(tstraw-tcalo) < fabs(tlast-tcalo))tlast = tstraw;
      }
      double tend = tcalo > tlast ? ptraj.range().end() : ptraj.range().begin();
      TimeRange srange(std::min(tlast,tend),std::max(tlast,tend));
      typename KKTRK::KKMATRECXINGCOL matxings;
      for(auto const& layer : layers){
        // only add each layer once
        bool infit(false);
        for(auto const& matxing : kktrk.caloMaterialPlaneXings())
          if(matxing->surfaceId() == layer.sid_){ infit = true; break; }
        if(infit)continue;
        auto inter = KinKal::intersect(ptraj,*layer.surface_,srange,intertol_);
        if(!inter.good())continue;
        double thickness = layer.thickness(inter.pos_);
        if(thickness <= 0.0)continue;
        matxings.push_back(std::make_shared<KKMATRECXING>(layer.surface_,layer.sid_,*kkmat_h->material(*layer.material_),
              inter,ptraj.nearestTraj(inter.time_),thickness,intertol_));
        if(print_ > 1)std::cout << "Adding calo front panel material " << layer.sid_ << " pass " << ipass << " thickness " << thickness << " " << inter << std::endl;
      }
      // crystal case inner support rings: entered at most once per disk, through the case front or from the hole
      typename KKTRK::KKMATCYLXINGCOL cylxings;
      for(auto const& support : kkg_h->caloInnerSupports()){
        using Support = KKGeom::CaloInnerSupport;
        auto ringid = support.surfaceId(Support::alFront).id();
        auto isring = [&ringid](auto const& matxing){ return matxing->surfaceId().id() == ringid; };
        if(std::any_of(kktrk.caloMaterialPlaneXings().begin(),kktrk.caloMaterialPlaneXings().end(),isring) ||
            std::any_of(kktrk.caloMaterialCylXings().begin(),kktrk.caloMaterialCylXings().end(),isring))continue;
        for(auto const& sxing : caloSupportXings(ptraj,support,srange,intertol_)){
          auto sid = support.surfaceId(sxing.xing_);
          auto const& dmat = *kkmat_h->material(support.materialName(Support::material(sxing.xing_)));
          auto reftraj = ptraj.nearestTraj(sxing.inter_.time_);
          if(sxing.xing_ == Support::alFront || sxing.xing_ == Support::cfFront)
            matxings.push_back(std::make_shared<KKMATRECXING>(support.front(),sid,dmat,sxing.inter_,reftraj,sxing.thickness(),intertol_));
          else
            cylxings.push_back(std::make_shared<typename KKTRK::KKMATCYLXING>(sxing.xing_ == Support::alHole ? support.inner() : support.cfInner(),
                  sid,dmat,sxing.inter_,reftraj,sxing.thickness(),intertol_));
          if(print_ > 1)std::cout << "Adding calo inner ring material " << sid << " pass " << ipass << " path " << sxing.path_ << " " << sxing.inter_ << std::endl;
        }
      }
      if(matxings.empty() && cylxings.empty())break;
      kktrk.addCaloMaterialXings(matxings,cylxings);
    }
  }

  template <class KTRAJ> void KKFit<KTRAJ>::addStrawHits(Tracker const& tracker,StrawResponse const& strawresponse, BFieldMap const& kkbf,
      KKTRK const& kktrk, ComboHitCollection const& chcol, KKSTRAWHITCOL& addhits, KKSTRAWXINGCOL& addexings) const {
   GeomHandle<mu2e::KKMaterial> kkmat_h;
    auto const& smat = kkmat_h->strawMaterial();
    auto const& ptraj = kktrk.fitTraj();
    // add the buffer to the time range; this defines the search range for new hits
    TimeRange brange(ptraj.range().begin()-maxStrawHitDt_, ptraj.range().end()+maxStrawHitDt_);
    // build the set of existing hits
    std::set<StrawHitIndex> oldhits;
    std::set<StrawId> oldstrawxs;
    for(auto const& strawhit : kktrk.strawHits())oldhits.insert(strawhit->strawHitIndex());
    for(auto const& strawx : kktrk.strawXings())oldstrawxs.insert(strawx->strawId());
    for( size_t ich=0; ich < chcol.size();++ich){
      if(oldhits.find(ich)==oldhits.end()){      // make sure this hit wasn't already found
        ComboHit const& strawhit = chcol[ich];
        if(strawhit.flag().hasAllProperties(addsel_) && (!strawhit.flag().hasAnyProperty(addrej_))){
          if(brange.inRange(strawhit.correctedTime())){
            double zt = ptraj.zTime(strawhit.pos().Z(),strawhit.correctedTime());
            if(fabs(strawhit.correctedTime()-zt) < maxStrawHitDt_) {      // compare the measured time with the estimate from the fit
              const Straw& straw = tracker.getStraw(strawhit.strawId());
              auto wline = Mu2eKinKal::hitLine(strawhit,straw,strawresponse);
              double psign = wline->direction().Dot(straw.wireDirection());  // wire distance is WRT straw center, in the nominal wire direction
              double htime = wline->measurementTime() - (straw.halfLength()-psign*strawhit.wireDist())/wline->speed(wline->timeAtMidpoint());
              CAHint hint(zt,htime);
              // compute PCA between the trajectory and this straw
              PCA pca(ptraj, wline, hint, tprec_ );
              if(fabs(pca.doca()) < maxStrawHitDoca_){ // add test of chi TODO
                addhits.push_back(std::make_shared<KKSTRAWHIT>(kkbf, pca, strawhit, straw, ich, strawresponse));
                oldhits.insert(addhits.back()->strawHitIndex());
                // add the associated straw
                if(matcorr_){
                  // test
                  auto found = oldstrawxs.find(strawhit.strawId());
                  if(found == oldstrawxs.end()){
                    auto sline = Mu2eKinKal::strawLine(straw,pca.particleToca()); // line down the straw axis center
                    CAHint hint(pca.particleToca(),pca.sensorToca());
                    PCA spca(ptraj, sline, hint, tprec_ );
                    addexings.push_back(std::make_shared<KKSTRAWXING>(addhits.back(),static_cast<CA>(spca),smat,straw));
                  } else {
                    // find this straw xing
                    for(auto& sx : kktrk.strawXings()) {
                      if(sx->strawId() == *found){
                        if(!sx->strawHitPtr()){
                          sx->setHit(addhits.back());
                        } else {
                          // multiple hits in the same straw
                          auto sline = Mu2eKinKal::strawLine(straw,pca.particleToca()); // line down the straw axis center
                          CAHint hint(pca.particleToca(),pca.sensorToca());
                          PCA spca(ptraj, sline, hint, tprec_ );
                          addexings.push_back(std::make_shared<KKSTRAWXING>(addhits.back(),static_cast<CA>(spca),smat,straw));
                        }
                        break;
                      }
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }

  template <class KTRAJ> void KKFit<KTRAJ>::addStraws(Tracker const& tracker, KKTRK const& kktrk,
      KKSTRAWXINGCOL& addexings) const {
    GeomHandle<mu2e::KKMaterial> kkmat_h;
    auto const& smat = kkmat_h->strawMaterial();

    // this algorithm assumes the track never hits the same straw twice.  That could be violated by reflecting tracks, and could be addressed
    // by including the time of the Xing as part of its identity.  That would slow things down so it remains to be proven it's a problem  TODO
    // build the set of existing straws
    auto const& ptraj = kktrk.fitTraj();
    // pre-compute some tracker info if needed
    if(needstrackerinfo_)fillTrackerInfo(tracker);
    // list the IDs of existing straws: this speeds the search
    std::set<StrawId> oldstraws;
    for(auto const& strawxing : kktrk.strawXings())oldstraws.insert(strawxing->strawId());
    for(auto const& strawxing : addexings)oldstraws.insert(strawxing->strawId());
    // check for vertical tracks
    auto t0pos = ptraj.position3(ptraj.t0());
    auto t0dir = ptraj.direction(ptraj.t0());
    KKSTRAWHITPTR shptr; // empty ptr
    if (fabs(t0dir.Z()) < addStrawMinDz_){
      // looping over every plane for vertical tracks is inefficient FIXME
      for(auto const& plane : tracker.planes()){
        if(tracker.planeExists(plane.id())) {
          for(auto panel_p : plane.panels()){
            auto const& panel = *panel_p;
            double zbuffer = 2*strawradius_*(1+maxDStraw_);
            if (panel.origin().z() > t0pos.Z()+zbuffer || panel.origin().z() < t0pos.Z()-zbuffer){
              continue;
            }
            double t = ptraj.t0();
            // test all straws
            for(unsigned istr = 0; istr < panel.nStraws(); ++istr){
              auto const& straw = panel.getStraw(istr);
              // add strawExists test TODO
              // make sure we haven't already seen this straw
              if(oldstraws.find(straw.id()) == oldstraws.end()){
                auto sline = Mu2eKinKal::strawLine(straw,t); // line down the straw axis center
                CAHint hint(t,t);
                // compute PCA between the trajectory and this straw
                PCA pca(ptraj, sline, hint, tprec_ );
                t = pca.particleToca();
                // require consistency with this track passing through this straw
                double du = fabs((pca.sensorPoca().Vect()-VEC3(straw.wirePosition(0.0))).Dot(VEC3(straw.wireDirection(0.0))));
                double doca = fabs(pca.doca());
                double dsig = std::max(0.0,doca-strawradius_)/sqrt(std::max(pca.docaVar(),std::numeric_limits<double>::min()));
                if(doca < maxStrawDoca_ && dsig < maxStrawDocaCon_ && du < straw.halfLength() + maxStrawUposBuff_){
                  addexings.push_back(std::make_shared<KKSTRAWXING>(shptr,static_cast<CA>(pca),smat,straw));
                  oldstraws.insert(straw.id());
                }
              } // not existing straw cut
            } // straws loop
          }
        }
      }
    }else{
      // Go hierarchically through planes and panels to find new straws hit by this track.
      for(auto const& plane : tracker.planes()){
        if(tracker.planeExists(plane.id())) {
          double plz = plane.origin().z();
          // find the track position in at this plane's central z.
          double zt = ptraj.zTime(plz,ptraj.range().begin());
          auto plpos = ptraj.position3(zt);
          // rough check on the point radius
          double rho = plpos.Rho();
          if((rho > rmin_ && rho < rmax_) || skipStrawCheck_){
            // loop over panels in this plane
            for(auto panel_p : plane.panels()){
              auto const& panel = *panel_p;
              // linearly correct position for the track direction due to difference in panel-plane Z position
              auto tdir = ptraj.direction(zt);
              double dz = panel.origin().z()-plz;
              auto papos = plpos + (dz/tdir.Z())*tdir;
              // convert this position into panel coordinates
              CLHEP::Hep3Vector cpos(papos.X(),papos.Y(),papos.Z()); // clumsy translation
              auto pposv = panel.dsToPanel()*cpos;

              // calculate v change across panel
              auto dirv = fabs(tdir.Dot(VEC3(panel.vDirection()))/tdir.Z());
              int ibuffer = dirv * strawNBuffer_*2*strawradius_ * spitch_;

              // translate the y position into a rough straw number
              int istraw = static_cast<int>(rint( (pposv.y()-ymin_)*spitch_));
              // require this be within the (integral) straw buffer.  This just reduces the number of calls to PCA
              if(istraw >= -maxDStraw_-ibuffer && istraw < static_cast<int>(panel.nStraws()) + maxDStraw_+ibuffer ){
                unsigned istrmin = static_cast<unsigned>(std::max(istraw-maxDStraw_-ibuffer,0));
                // largest straw is the innermost; use that to test length
                if((fabs(pposv.x()) < panel.getStraw(istrmin).halfLength() + maxStrawUposBuff_) || skipStrawCheck_) {
                  unsigned istrmax = static_cast<unsigned>(std::min(istraw+maxDStraw_+ibuffer,static_cast<int>(panel.nStraws())-1));
                  // loop over straws
                  for(unsigned istr = istrmin; istr <= istrmax; ++istr){
                    auto const& straw = panel.getStraw(istr);
                    // add strawExists test TODO
                    // make sure we haven't already seen this straw
                    if(oldstraws.find(straw.id()) == oldstraws.end()){
                      auto sline = Mu2eKinKal::strawLine(straw,zt); // line down the straw axis center
                      CAHint hint(zt,zt);
                      // compute PCA between the trajectory and this straw
                      PCA pca(ptraj, sline, hint, tprec_ );
                      // require consistency with this track passing through this straw
                      double du = fabs((pca.sensorPoca().Vect()-VEC3(straw.wirePosition(0.0))).Dot(VEC3(straw.wireDirection(0.0))));
                      double doca = fabs(pca.doca());
                      double dsig = std::max(0.0,doca-strawradius_)/sqrt(std::max(pca.docaVar(),std::numeric_limits<double>::min()));
                      if(doca < maxStrawDoca_ && dsig < maxStrawDocaCon_ && du < straw.halfLength() + maxStrawUposBuff_){
                        addexings.push_back(std::make_shared<KKSTRAWXING>(shptr,static_cast<CA>(pca),smat,straw));
                        oldstraws.insert(straw.id());
                      }
                    } // not existing straw cut
                  } // straws loop
                } // straw length cut
              } // straw index cut
            } // panels loop
          } // radius cut
        } // plane exists cut
      }  // planes loop
    } // vertical track check
  } // end function


  template <class KTRAJ> void KKFit<KTRAJ>::addCaloHit(Calorimeter const& calo, KKTRK& kktrk, CCHandle cchandle, KKCALOHITCOL& hits) const {
    double crystalLength = calo.G4Info().get<double>("crystalZLength");
    auto const& ptraj = kktrk.fitTraj();
    auto cccol = cchandle.product();
    double edep(-1.0);
    std::shared_ptr<KKCALOHIT> chitptr;
    // loop over disks to decide which are worth testing
    std::array<bool,2> test{false,false};
    for(unsigned idisk=0; idisk < 2; ++idisk){
      auto ffpos = calo.mu2eToTracker(calo.disk(idisk).diskInfo().frontFaceCenter());
      double rmin = calo.disk(idisk).diskInfo().innerEnvelopeR() - maxCaloDoca_;
      double rmax = calo.disk(idisk).diskInfo().outerEnvelopeR() + maxCaloDoca_;
      // test at both faces; if the track is in the right area, test the clusters on this disk
      // Replace this with an intersection with the calo face TODO
      for(int iface=0; iface<2; ++iface){
        double zt = ptraj.zTime(ffpos.z()+iface*crystalLength,ptraj.range().end());
        auto tpos = ptraj.position3(zt);
        double rho = tpos.Rho();
        test[idisk] |= rho > rmin && rho < rmax;
      }
    }
    // now loop over crystals and find the best match
    for(size_t icc=0;icc < cccol->size(); ++icc){
      auto const& cc = (*cccol)[icc];
      auto idisk = static_cast<size_t>(cc.diskID());
      if (test[idisk] && cc.energyDep() > minCaloEnergy_ && cc.energyDep() > edep){
        // create PCA from this cluster and the traj
        auto caxis = caloAxis(cc,calo);
        // find the time the seed traj passes the middle of the crystal to form the hint
        auto pmid = caxis->position3(caxis->timeAtMidpoint());
        double zt = ptraj.zTime(pmid.Z(),ptraj.range().end());
        CAHint hint( zt, caxis->timeAtMidpoint());
        // compute closest approach between the fit trajectory and the cluster axis
        auto pca = PCA(ptraj, caxis, hint, tprec_ );
        if(pca.usable() && fabs(pca.doca()) < maxCaloDoca_ && fabs(pca.deltaT()) < maxCaloDt_){
          // check that the position is within the active position of the crystal
          double dz = pca.sensorPoca().Z() - caxis->position3(caxis->measurementTime()).Z();
          if( dz > -caxis->length() -maxCaloDoca_ && dz < maxCaloDoca_) {
            art::Ptr<CaloCluster> ccPtr = art::Ptr<CaloCluster>(cchandle,icc);
            //            double tvar = cc.timeErr()*cc.timeErr();
            double tvar = caloTimeRes_*caloTimeRes_;
            double wvar = caloPosRes_*caloPosRes_;
            chitptr = std::make_shared<KKCALOHIT>(ccPtr,pca,tvar,wvar);
            edep = cc.energyDep();
          }
        }
      }
    }
    // Add the best match (if there is one)
    if(!(chitptr == nullptr))hits.push_back(chitptr);
  }

  template <class KTRAJ> void KKFit<KTRAJ>::fillTrackerInfo(Tracker const& tracker) const {
    // pre-compute some info derived from the tracker
    strawradius_ = tracker.strawOuterRadius();
    auto const& frontplane = tracker.planes().front();
    auto const& firstpanel = frontplane.getPanel(0);
    auto const& innerstraw = firstpanel.getStraw(0);
    auto const& outerstraw = firstpanel.getStraw(StrawId::_nstraws-1);
    // compute limits: add some buffer for the finite size of the straw
    auto DStoP = firstpanel.dsToPanel();
    auto innerstraw_origin = DStoP*innerstraw.origin();
    auto outerstraw_origin = DStoP*outerstraw.origin();
    ymin_ = innerstraw_origin.y();
    ymax_ = outerstraw_origin.y();
    umax_ = innerstraw.halfLength() + strawradius_; // longest possible straw
    // plane-level variables: these add some buffer
    rmin_ = innerstraw_origin.y() - maxDStraw_*strawradius_;
    rmax_ = outerstraw.wireEnd(StrawEnd::cal).mag() + maxDStraw_*strawradius_;
    spitch_ = (StrawId::_nstraws-1)/(ymax_-ymin_);
    needstrackerinfo_= false;
  }


  template <class KTRAJ> TimeRange KKFit<KTRAJ>::range(KKSTRAWHITCOL const& strawhits, KKCALOHITCOL const& calohits, KKSTRAWXINGCOL const& strawxings) const{
    double tmin = std::numeric_limits<double>::max();
    double tmax = std::numeric_limits<double>::lowest();
    for( auto const& strawhit : strawhits) {
      tmin = std::min(tmin,strawhit->time());
      tmax = std::max(tmax,strawhit->time());
    }
    for( auto const& calohit : calohits) {
      tmin = std::min(tmin,calohit->time());
      tmax = std::max(tmax,calohit->time());
    }
    for( auto const& strawxing : strawxings) {
      tmin = std::min(tmin,strawxing->time());
      tmax = std::max(tmax,strawxing->time());
    }
    return TimeRange(tmin,tmax);
  }

  template <class KTRAJ> KalSeed KKFit<KTRAJ>::createSeed(KKTRK const& kktrk, TrkFitFlag const& seedflag, Calorimeter const& calo, Tracker const& nominalTracker, TrackerStatus const& trackerStatus) const {
    TrkFitFlag fflag(seedflag);  // initialize the flag with the seed fit flag
    if(kktrk.fitStatus().usable()){
      fflag.merge(TrkFitFlag::kalmanOK);
      fflag.merge(TrkFitFlag::seedOK);
      fflag.merge(TrkFitFlag::FitOK);
    } else {
      fflag.clear(TrkFitFlag::kalmanOK);
      fflag.clear(TrkFitFlag::seedOK);
      fflag.clear(TrkFitFlag::FitOK);
    }
    if(kktrk.fitStatus().status_ == Status::converged) fflag.merge(TrkFitFlag::kalmanConverged);
    if(matcorr_)fflag.merge(TrkFitFlag::MatCorr);
    if(kktrk.config().bfcorr_ )fflag.merge(TrkFitFlag::BFCorr);
    // extrapolation flags describe this track only, not the seed it was regrown from
    fflag.clear(TrkFitFlag::ExtrapFailed);
    fflag.clear(TrkFitFlag::RangedOut);
    if(!kktrk.extrapolationFailures().empty())fflag.merge(TrkFitFlag::ExtrapFailed);
    if(kktrk.rangedOut())fflag.merge(TrkFitFlag::RangedOut);
    // explicit T0 is needed for backwards-compatibility; sample from the appropriate trajectory piece
    auto const& fittraj = kktrk.fitTraj();
    double t0val = fittraj.t0();
    auto const& t0piece = fittraj.nearestPiece(t0val);
    double t0sig = sqrt(t0piece.params().covariance()(KTRAJ::t0_,KTRAJ::t0_));
    auto t0dir = t0piece.direction(t0val);
    HitT0 t0(t0val,t0sig);
    // create the shell for the output
    KalSeed kseed(kktrk.fitParticle(),fflag);
    auto const& fstatus = kktrk.fitStatus();
    kseed._chisq = fstatus.chisq_.chisq();
    kseed._ndof = fstatus.chisq_.nDOF();
    kseed._strawmatscale = kktrk.strawMaterialScale();
    kseed._fitcon = fstatus.chisq_.probability();
    size_t igap;
    double maxgap,avggap;
    fittraj.gaps(maxgap,igap,avggap);
    kseed._maxgap = maxgap;
    kseed._avggap = avggap;
    // loop over track components and store them
    kseed._hits.reserve(kktrk.strawHits().size());
    if (saveHitCalib_)
      kseed._hitcalibs.reserve(kktrk.strawHits().size());
    for(auto const& strawhit : kktrk.strawHits() ) {
      // use metaunbiased information if it was computed, otherwise normal unbiasing with fixed metaiteration state
      auto const& metaunbiased = strawhit->metaUnbiased();
      auto udres = metaunbiased ? metaunbiased->uresids_[Mu2eKinKal::dresid] : strawhit->residual(Mu2eKinKal::dresid);
      auto utres = metaunbiased ? metaunbiased->uresids_[Mu2eKinKal::tresid] : strawhit->residual(Mu2eKinKal::tresid);
      auto ulres = metaunbiased ? metaunbiased->uresids_[Mu2eKinKal::lresid] : strawhit->residual(Mu2eKinKal::lresid);
      auto utpdata = metaunbiased ? metaunbiased->utpdata_ : strawhit->unbiasedClosestApproach().tpData();
      auto uwhstate = metaunbiased ? metaunbiased->uwhstate_ : strawhit->hitState();
      kseed._hits.emplace_back(strawhit->strawHitIndex(),strawhit->hit(),
          strawhit->closestApproach().tpData(),
          utpdata,
          utres, udres, ulres,
          strawhit->refResidual(Mu2eKinKal::tresid),
          strawhit->refResidual(Mu2eKinKal::dresid),
          strawhit->refResidual(Mu2eKinKal::lresid),
          strawhit->fillDriftInfo(strawhit->closestApproach()),
          strawhit->hitState(),
          strawhit->straw());
      if (saveHitCalib_){
        kseed._hitcalibs.emplace_back(nominalTracker,strawhit->strawId(),
            strawhit->refResidual(Mu2eKinKal::dresid),
            strawhit->refResidual(Mu2eKinKal::lresid),
            strawhit->dRdX(Mu2eKinKal::dresid),
            uwhstate,
            strawhit->closestApproach().tpData());
      }
    }
    if(kktrk.caloHits().size() > 0){
      auto const& calohit = kktrk.caloHits().front(); // for now take the front: not sure if there will ever be >1 TODO
      auto const& ca = calohit->closestApproach();
      StrawHitFlag hflag;
      if(calohit->active()){
        hflag.merge(StrawHitFlag::active);
        hflag.merge(StrawHitFlag::doca);
      }
      // calculate the unbiased time residual
      Residual ctres = calohit->residual(0);
      // calculate the cluster depth = distance along the crystal axis from the POCA to the back face of this disk (where the SiPM sits)
      double backz = calo.mu2eToTracker(calo.disk(calohit->caloCluster()->diskID()).diskInfo().backFaceCenter()).z();
      // calculate the distance from POCA to the SiPM, along the crystal (Z) direction, and projected along the track
      float clen = backz-ca.sensorPoca().Z();
      float trklen = clen/ca.particleTraj().direction(ca.particleToca()).Z();
      kseed._chit = TrkCaloHitSeed(calohit->caloCluster(),hflag,
          clen,trklen,
          ca.tpData(),
          calohit->unbiasedClosestApproach().tpData(),
          ctres,ca.particleTraj().momentum3(ca.particleToca()));
    }
    for (auto const& paramhit : kktrk.paramHits()){
      kseed._paramhits.emplace_back(paramhit->time(),paramhit->constraintParameters(),paramhit->constraintMask());
    }
    kseed._straws.reserve(kktrk.strawXings().size());
    for(auto const& sxing : kktrk.strawXings()) {
      // create and fill the flag
      StrawFlag flag;
      if(trackerStatus.noSignal(sxing->strawId()) || trackerStatus.suppress(sxing->strawId()))flag.merge(StrawFlag::dead);
      if(sxing->active())flag.merge(StrawFlag::active);
      if(sxing->strawHitPtr()){
        flag.merge(StrawFlag::hashit);
        if(sxing->strawHitPtr()->active())flag.merge(StrawFlag::activehit);
        if(sxing->strawHitPtr()->hitState().driftConstraint())flag.merge(StrawFlag::drifthit);
      }
      // compute energy loss
      double dm, paramomvar, perpmomvar;
      sxing->materialEffects(dm, paramomvar,perpmomvar);
      double radfrac = sxing->radiationFraction();
      kseed._straws.emplace_back(
          sxing->strawId(),
          flag,
          sxing->closestApproach().tpData(),
          sxing->strawMaterial(),
          sxing->config(),
          radfrac,
          dm);
    }
    // save the fit segments as requested
    if(kktrk.fitStatus().usable()){
      static const double minrange(1.0e-2); // minimum time range to save a segment.
      if (savetraj_ == full){
        kseed._segments.reserve(fittraj.pieces().size());
        for (auto const& traj : fittraj.pieces() ){
          // skip 'zero-range' segments.  By convention, sample the state at the mid-time
          if(traj->range().range() > minrange) kseed._segments.emplace_back(*traj,traj->range().mid());
        }
        // a fit that ran without BField correction has no domains at all; the trailing push_back
        // below would then dereference rbegin() of an empty set, which is undefined behaviour
        if(savedomains_ && !kktrk.domains().empty()){
          kseed._domainbounds.reserve(kktrk.domains().size()+1);
          for (auto const& domain : kktrk.domains()){
            kseed._domainbounds.push_back(domain->begin());
          }
          // save end of last domain
          kseed._domainbounds.push_back((*(kktrk.domains().rbegin()))->end());
        }
      } else if (savetraj_ == detector ) {
        // only save segments inside the tracker volume. Find the limits for that. Start with the times of active hits
        double tmin = std::numeric_limits<double>::max();
        double tmax = std::numeric_limits<double>::lowest();
        for(auto const& kkshp : kktrk.strawHits()){
          if(kkshp->active()){
            tmin = std::min(tmin,kkshp->time());
            tmax = std::max(tmax,kkshp->time());
          }
        }
        // extend as needed to the calohit. Eventually we should extrapolate all tracks to the calorimeter
        if(kktrk.caloHits().size() > 0){
          auto const& calohit = kktrk.caloHits().front();
          if(calohit->active()){
            tmin = std::min(tmin,calohit->time());
            tmax = std::max(tmax,calohit->time());
          }
        }
        // Find intersections with the detector bounding surfaces and add them
        static const std::vector<SurfaceId> detsurfaces { SurfaceIdDetail::TT_Front,
          SurfaceIdDetail::TT_Back, SurfaceIdDetail::TT_Outer};
        for(auto const& interpair : kktrk.intersections()) {
          auto const& sid = std::get<0>(interpair);
          if(std::find(detsurfaces.begin(),detsurfaces.end(),sid) != detsurfaces.end()){
            auto const& inter = std::get<1>(interpair);
            // to avoid reflections, intersection should be going in the same direction as t0 segment
            if(inter.pdir_.Z()*t0dir.Z() > 0.0 ){
              tmin = std::min(tmin,inter.time_);
              tmax = std::max(tmax,inter.time_);
            }
          }
        }
        if(tmin > tmax){
          std::cout << "mu2e::KKFit: tracker intersections missing"<< std::endl;
          tmin = fittraj.range().begin();
          tmax = fittraj.range().end();
        }
        TimeRange detrange(tmin,tmax);
        kseed._segments.reserve(fittraj.pieces().size());// this will be oversized
        for (auto const& traj : fittraj.pieces() ){
          // skip segments outside the detector range
          if(traj->range().range() > 0.0 && traj->range().overlaps(detrange) ) kseed._segments.emplace_back(*traj,traj->range().mid());
        }
        kseed._segments.shrink_to_fit();
        if(savedomains_){
          kseed._domainbounds.reserve(kktrk.domains().size()+1); // oversized
          for (auto const& domain : kktrk.domains()){
            if((domain->range().begin() > tmin && domain->range().end() < tmax) || domain->range().inRange(tmin) || domain->range().inRange(tmax) )
              kseed._domainbounds.push_back(domain->begin());
            // save end of last domain
            if(domain->range().inRange(tmax))kseed._domainbounds.push_back(domain->end());
          }
          kseed._domainbounds.shrink_to_fit();
          kseed._dtol = kktrk.config().tol_;
        }

      } else if (savetraj_ == t0seg ) {
        kseed._segments.emplace_back(t0piece,t0val);
        // domain storage is non-sensical in this case, leave empty
      }
      // require at least 1 segment
      if(kseed._segments.size() == 0)kseed._segments.emplace_back(t0piece,t0val);
    } else {
      kseed._segments.emplace_back(t0piece,t0val); // save the t0 piece even for failed fits
    }
    // sample the fit at the locations recorded in the fit
    sampleFit(kktrk,kseed._inters);
    // remove unused storage
    kseed._segments.shrink_to_fit();
    return kseed;
  }

  template <class KTRAJ> void KKFit<KTRAJ>::sampleFit(KKTRK const& kktrk,KalIntersectionCollection& inters) const {
    // add IPA and ST Xings. Sample just before the transit to include the effect of the material
    static const double epsilon(1.0e-6);
    auto const& ptraj = kktrk.fitTraj();
    for(auto const& ipaxing : kktrk.IPAXings()){
      double stime = ipaxing->time() - epsilon;
      auto const& ktraj = ptraj.nearestPiece(stime);
      double dmom,paramomvar,perpmomvar;
      ipaxing->materialEffects(dmom,paramomvar,perpmomvar);
      inters.emplace_back(ktraj.stateEstimate(ipaxing->time()),XYZVectorF(ktraj.bnom()),ipaxing->surfaceId(),ipaxing->intersection(),dmom);
    }
    for(auto const& stxing : kktrk.STXings()){
      double stime = stxing->time() - epsilon;
      auto const& ktraj = ptraj.nearestPiece(stime);
      double dmom,paramomvar,perpmomvar;
      stxing->materialEffects(dmom,paramomvar,perpmomvar);
      inters.emplace_back(ktraj.stateEstimate(stxing->time()),XYZVectorF(ktraj.bnom()),stxing->surfaceId(),stxing->intersection(),dmom);
    }
    for(auto const& crvxing : kktrk.CRVXings()){
      double stime = crvxing->time() - epsilon;
      auto const& ktraj = ptraj.nearestPiece(stime);
      double dmom,paramomvar,perpmomvar;
      crvxing->materialEffects(dmom,paramomvar,perpmomvar);
      inters.emplace_back(ktraj.stateEstimate(crvxing->time()),XYZVectorF(ktraj.bnom()),crvxing->surfaceId(),crvxing->intersection(),dmom);
    }
    // generic passive material Xings are filled during extrapolation, calorimeter material Xings during the fit; saving them in the KalSeed is optional
    if(savematxings_){
      for(auto const& matxing : kktrk.caloMaterialCylXings()){
        double stime = matxing->time() - epsilon;
        auto const& ktraj = ptraj.nearestPiece(stime);
        double dmom,paramomvar,perpmomvar;
        matxing->materialEffects(dmom,paramomvar,perpmomvar);
        inters.emplace_back(ktraj.stateEstimate(matxing->time()),XYZVectorF(ktraj.bnom()),matxing->surfaceId(),matxing->intersection(),dmom);
      }
      for(auto const& matxing : kktrk.caloMaterialPlaneXings()){
        double stime = matxing->time() - epsilon;
        auto const& ktraj = ptraj.nearestPiece(stime);
        double dmom,paramomvar,perpmomvar;
        matxing->materialEffects(dmom,paramomvar,perpmomvar);
        inters.emplace_back(ktraj.stateEstimate(matxing->time()),XYZVectorF(ktraj.bnom()),matxing->surfaceId(),matxing->intersection(),dmom);
      }
      for(auto const& matxing : kktrk.materialCylXings()){
        double stime = matxing->time() - epsilon;
        auto const& ktraj = ptraj.nearestPiece(stime);
        double dmom,paramomvar,perpmomvar;
        matxing->materialEffects(dmom,paramomvar,perpmomvar);
        inters.emplace_back(ktraj.stateEstimate(matxing->time()),XYZVectorF(ktraj.bnom()),matxing->surfaceId(),matxing->intersection(),dmom);
      }
      for(auto const& matxing : kktrk.materialPlaneXings()){
        double stime = matxing->time() - epsilon;
        auto const& ktraj = ptraj.nearestPiece(stime);
        double dmom,paramomvar,perpmomvar;
        matxing->materialEffects(dmom,paramomvar,perpmomvar);
        inters.emplace_back(ktraj.stateEstimate(matxing->time()),XYZVectorF(ktraj.bnom()),matxing->surfaceId(),matxing->intersection(),dmom);
      }
      for(auto const& matxing : kktrk.materialVolumeXings()){
        double stime = matxing->time() - epsilon;
        auto const& ktraj = ptraj.nearestPiece(stime);
        inters.emplace_back(ktraj.stateEstimate(matxing->time()),XYZVectorF(ktraj.bnom()),matxing->surfaceId(),matxing->intersection(),matxing->volumeEffects().dmom);
      }
    }
    // record other intersections saved in the track
    for(auto const& interpair : kktrk.intersections()) {
      auto const& sid = std::get<0>(interpair);
      auto const& inter = std::get<1>(interpair);
      auto const& ktraj = ptraj.nearestPiece(inter.time_);
      inters.emplace_back(ktraj.stateEstimate(inter.time_),XYZVectorF(ktraj.bnom()),sid,inter);
    }
    // sort by time TODO
  }

  template <class KTRAJ> void KKFit<KTRAJ>::metaUnbiasStrawHits(Config const& muconfig, KKTRK& kktrk) const {
    if(!kktrk.fitStatus().usable())return;
    // use the track's BField correction settings, so the existing domains (and trajectory pieces) are reused
    Config config(muconfig);
    config.bfcorr_ = kktrk.config().bfcorr_;
    config.tol_ = kktrk.config().tol_;
    MEASCOL nohits;
    EXINGCOL noexings;
    auto const& strawhits = kktrk.strawHits();
    unsigned nfail(0);
    for(size_t ihit=0; ihit < strawhits.size(); ++ihit){
      auto const& strawhit = strawhits[ihit];
      // inactive hits don't contribute to the nominal fit, so it is already unbiased WRT them
      if(!strawhit->hitState().active() || !strawhit->closestApproach().usable())continue;
      // refit a copy of the track with this hit excluded.  The hit's straw material stays in the fit
      CloneContext context;
      KKTRK utrk(kktrk,context);
      auto const& ushit = utrk.strawHits().at(ihit);
      if(ushit->strawHitIndex() != strawhit->strawHitIndex())
        throw cet::exception("RECO")<<"mu2e::KKFit: cloned StrawHit doesn't match original" << std::endl;
      ushit->setExcluded(true);
      // freeze hits that are inactive in the nominal fit, so the refit uses the same hit set
      for(auto const& sh : utrk.strawHits())
        if(!sh->hitState().active())sh->setExcluded(true);
      try {
        utrk.extend(config,nohits,noexings);
      } catch (std::exception const& error) {
        if(print_ > 0)std::cout << "KKFit: metaunbiasing refit exception " << error.what() << std::endl;
        ++nfail;
        continue;
      }
      if(utrk.fitStatus().usable() && ushit->closestApproach().usable()){
        // re-evaluate the excluded hit's state (and so its effective measurement) against the refit trajectory,
        // using the updaters of the last metaunbiasing meta-iteration.  This also refreshes the residuals, which
        // the fit leaves one iteration behind the final reference
        ushit->updateMetaUnbiasedState(config.schedule().back());
        KKStrawHitMetaUnbiased metaunbiased;
        metaunbiased.utpdata_ = ushit->closestApproach().tpData();
        metaunbiased.uwhstate_ = ushit->hitState();
        metaunbiased.uwhstate_.flag_.merge(KKSHFlag::metauresid);
        // with the hit excluded, its residuals WRT the reference are the unbiased residuals
        for(size_t ires=0; ires < metaunbiased.uresids_.size(); ++ires)
          metaunbiased.uresids_[ires] = ushit->residual(ires);
        strawhit->setMetaUnbiased(metaunbiased);
      } else {
        ++nfail;
        if(print_ > 0)std::cout << "KKFit: metaunbiasing refit failed for StrawHit " << strawhit->strawId() << " status " << utrk.fitStatus() << std::endl;
      }
    }
    if(print_ > 0 && nfail > 0)std::cout << "KKFit: " << nfail << " metaunbiasing refits failed; using analytic unbiasing for those hits" << std::endl;
  }


  template <class KTRAJ> void KKFit<KTRAJ>::sampleFit(KKTRK& kktrk) const {
    // translate the sample and extend surface names to actual surfaces using the KinKalGeom.  This should come from the
    // extrapolation and sampling options
    GeomHandle<mu2e::KinKalGeom> kkg_h;
    auto const& kkg = *kkg_h;
    KinKalGeom::SurfacePairCollection tosample; // surfaces to sample the fit
    kkg.surfaces(ssids_,tosample);

    auto const& ptraj = kktrk.fitTraj();
    std::vector<TimeRange> ranges;
    // test for reflection, and if present, split the test in 2
    auto refltraj = ptraj.reflection(ptraj.range().begin());
    if(refltraj){
      double tmid = refltraj->range().begin();
      ranges.push_back(TimeRange(ptraj.range().begin(),tmid));
      ranges.push_back(TimeRange(tmid,ptraj.range().end()));
    } else {
      ranges.push_back(ptraj.range());
    }
    for(auto range : ranges) {
      double tend = range.end();
      for(auto const& surf : tosample){
        // search for intersections with each surface within the specified time range, going forwards in time.
        // Start each surface from the beginning of the range, so an earlier surface's crossings don't hide this one's
        double tbeg = range.begin();
        bool goodinter(true);
        size_t max_inter = 100; // limit the number of intersections
        size_t cur_inter = 0;
        // loop to find multiple intersections
        while(goodinter && tbeg < tend && cur_inter < max_inter){
          cur_inter += 1;
          TimeRange irange(tbeg,tend);
          auto surfinter = KinKal::intersect(ptraj,*surf.second,irange,intertol_);
          goodinter = surfinter.onsurface_ && ( (! sampleinbounds_) || surfinter.inbounds_ ) && ( (!sampleinrange_) || surfinter.inrange_);
          if(goodinter) {
            // save the intersection information
            kktrk.addIntersection(surf.first,surfinter);
            // update for the next intersection
            // move past existing intersection to avoid repeating
            double epsilon = intertol_/ptraj.speed(surfinter.time_);
            tbeg = surfinter.time_ + epsilon;
          }
          if(print_>1) printf(" [KKFit::%s] Found intersection with surface %15s\n",
              __func__, surf.first.name().c_str());
        }
      }
    }
  }


}
#endif
