#ifndef Mu2eKinKal_KKTrack_hh
#define Mu2eKinKal_KKTrack_hh
//
// subclass of KinKal Track specialized for Mu2e
//
#include "KinKal/Fit/Track.hh"
#include "KinKal/Detector/ParameterHit.hh"
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHit.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHitCluster.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawXing.hh"
#include "Offline/Mu2eKinKal/inc/KKShellXing.hh"
#include "Offline/Mu2eKinKal/inc/KKVolumeXing.hh"
#include "Offline/Mu2eKinKal/inc/KKCaloHit.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "KinKal/Geometry/Intersection.hh"
#include <string>
#include <tuple>
#include <vector>
namespace mu2e {

  using KinKal::Config;
  using KinKal::BFieldMap;
  using KinKal::TimeDir;
  using KinKal::Intersection;

  template <class KTRAJ> class KKTrack : public KinKal::Track<KTRAJ> {
    public:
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
      using MEAS = KinKal::Hit<KTRAJ>;
      using MEASPTR = std::shared_ptr<MEAS>;
      using MEASCOL = std::vector<MEASPTR>;
      using EXING = KinKal::ElementXing<KTRAJ>;
      using EXINGPTR = std::shared_ptr<EXING>;
      using EXINGCOL = std::vector<EXINGPTR>;
      using KKIPAXING = KKShellXing<KTRAJ,KinKal::Cylinder>;
      using KKIPAXINGPTR = std::shared_ptr<KKIPAXING>;
      using KKIPAXINGCOL = std::vector<KKIPAXINGPTR>;
      using KKSTXING = KKShellXing<KTRAJ,KinKal::Annulus>;
      using KKSTXINGPTR = std::shared_ptr<KKSTXING>;
      using KKSTXINGCOL = std::vector<KKSTXINGPTR>;
      using KKCRVXING = KKShellXing<KTRAJ,KinKal::Rectangle>;
      using KKCRVXINGPTR = std::shared_ptr<KKCRVXING>;
      using KKCRVXINGCOL = std::vector<KKCRVXINGPTR>;
      using KKMATCYLXING = KKShellXing<KTRAJ,KinKal::Cylinder>;
      using KKMATCYLXINGPTR = std::shared_ptr<KKMATCYLXING>;
      using KKMATCYLXINGCOL = std::vector<KKMATCYLXINGPTR>;
      using KKMATRECXING = KKShellXing<KTRAJ,KinKal::Plane>;  // passive plane: Rectangle or Annulus
      using KKMATRECXINGPTR = std::shared_ptr<KKMATRECXING>;
      using KKMATRECXINGCOL = std::vector<KKMATRECXINGPTR>;
      using KKMATVOLXING = KKVolumeXing<KTRAJ>;  // passive volume: concrete slab
      using KKMATVOLXINGPTR = std::shared_ptr<KKMATVOLXING>;
      using KKMATVOLXINGCOL = std::vector<KKMATVOLXINGPTR>;
      using KKINTER = std::tuple<SurfaceId,KinKal::Intersection>;
      using KKINTERCOL = std::vector<KKINTER>;
      using TRACK = KinKal::Track<KTRAJ>;
      using PKTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
      using PKTRAJPTR = std::unique_ptr<PKTRAJ>;
      using DOMAINPTR = std::shared_ptr<KinKal::Domain>;
      using DOMAINCOL = std::set<DOMAINPTR>;
      // construct from configuration, fit environment, and hits and materials
      KKTrack(Config const& config, BFieldMap const& bfield, KTRAJ const& seedtraj, PDGCode::type tpart, KKSTRAWHITCLUSTERER const& shclusterer,
          KKSTRAWHITCOL const& strawhits, KKSTRAWXINGCOL const& strawxings, KKCALOHITCOL const& calohits, PARAMHITCOL const& paramhits);
      // construct from regrown constituants, with the straw material scale of the original fit
      KKTrack(Config const& config, BFieldMap const& bfield, PDGCode::type tpart,
          PKTRAJPTR& fittraj, KKSTRAWHITCOL& strawhits, KKSTRAWXINGCOL& strawxings, KKCALOHITCOL& calohits, PARAMHITCOL const& paramhits, DOMAINCOL& domains,
          StrawMaterialScale const& smscale = StrawMaterialScale());
      // copy constructor
      KKTrack(KKTrack<KTRAJ> const& rhs, CloneContext& context): KinKal::Track<KTRAJ>(rhs, context),
          tpart_(rhs.fitParticle()),
          shclusterer_(rhs.strawHitClusterer()),
          flag_(rhs.flag_),
          inters_(rhs.intersections()),
          extrapfails_(rhs.extrapolationFailures()),
          rangedout_(rhs.rangedOut()),
          smscale_(rhs.strawMaterialScale()){
        // The fit effects (Measurement, Material) in the base copy refer to their hits and Xings through
        // the memoized CloneContext::get, keyed on the ORIGINAL objects. Looking up the original pointers
        // here returns those same clones, so the subclass collections share objects with the fit.
        this->remap_pointer_collection<MEAS>(strawhits_, rhs.strawHits(), context);
        this->remap_pointer_collection<MEAS>(calohits_, rhs.caloHits(), context);
        this->remap_pointer_collection<MEAS>(paramhits_, rhs.paramHits(), context);
        this->remap_pointer_collection<MEAS>(strawhitclusters_, rhs.strawHitClusters(), context);
        this->remap_pointer_collection<EXING>(strawxings_, rhs.strawXings(), context);
        setStrawMaterialScale(strawxings_);
        this->remap_pointer_collection<EXING>(ipaxings_, rhs.IPAXings(), context);
        this->remap_pointer_collection<EXING>(stxings_, rhs.STXings(), context);
        this->remap_pointer_collection<EXING>(crvxings_, rhs.CRVXings(), context);
        this->remap_pointer_collection<EXING>(matcylxings_, rhs.materialCylXings(), context);
        this->remap_pointer_collection<EXING>(matrecxings_, rhs.materialPlaneXings(), context);
        this->remap_pointer_collection<EXING>(matvolxings_, rhs.materialVolumeXings(), context);
        this->remap_pointer_collection<EXING>(calomatcylxings_, rhs.caloMaterialCylXings(), context);
        this->remap_pointer_collection<EXING>(calomatrecxings_, rhs.caloMaterialPlaneXings(), context);
      }

      template<typename T>
      using PtrVector = std::vector< std::shared_ptr<T> >;
      // Fill lhs with the memoized clones of the original objects in rhs. The lookup goes through the
      // KinKal base type BASE (Hit or ElementXing), the same type the fit effects use, so each original
      // maps to one clone whose stored pointer has the type it was stored with.
      template<typename BASE, typename T>
      void remap_pointer_collection(PtrVector<T>& lhs, const PtrVector<T>& rhs,
                                    CloneContext& context){
        lhs.clear();
        lhs.reserve(rhs.size());
        for (const auto& ptr: rhs){
          auto realloc = context.get(std::static_pointer_cast<BASE>(ptr));
          auto casted = std::dynamic_pointer_cast<T>(realloc);
          if (!casted){
            throw cet::exception("KKTrack") << "mistyped pointee in clone" << std::endl;
          }
          lhs.push_back(casted);
        }
      }

      // extend the track according to new configuration, hits, and/or exings
      void extendTrack(Config const& config,
          KKSTRAWHITCOL const& strawhits, KKSTRAWXINGCOL const& strawxings, KKCALOHITCOL const& calohits);
      // extend the track to cover a new set of material Xings.  This will reuse the existing config object
      void extendTrack(EXINGCOL const& xings);
      // add passive cylindrical material Xing
      void addMaterialCylXing(KKMATCYLXINGPTR const& matxing,TimeDir const& tdir);
      // add passive rectangular material Xing
      void addMaterialPlaneXing(KKMATRECXINGPTR const& matxing,TimeDir const& tdir);
      // add passive volume material Xing
      void addMaterialVolumeXing(KKMATVOLXINGPTR const& matxing,TimeDir const& tdir);
      // add calorimeter planar and cylindrical material Xings inside the fit range, refitting the track
      void addCaloMaterialXings(KKMATRECXINGCOL const& planexings, KKMATCYLXINGCOL const& cylxings);
      // add IPA Xing
      void addIPAXing(KKIPAXINGPTR const& ipaxing,TimeDir const& tdir);
      // add ST Xing
      void addSTXing(KKSTXINGPTR const& stxing,TimeDir const& tdir);
      // add CRV Xing
      void addCRVXing(KKCRVXINGPTR const& crvxing,TimeDir const& tdir);
      // add intersections
      void addIntersection(SurfaceId const& sid, Intersection const& inter) { inters_.emplace_back(sid,inter); }
      // record an extrapolation that ended early on a problem with this track; the fit itself is unaffected
      void addExtrapolationFailure(std::string const& reason) { extrapfails_.push_back(reason); }
      // record that the particle stops in an extrapolation material; the forwards extrapolation ends there
      void setRangedOut() { rangedout_ = true; }

      // accessors
      PDGCode::type fitParticle() const { return tpart_;}
      KKSTRAWHITCOL const& strawHits() const { return strawhits_; }
      KKSTRAWHITCLUSTERCOL const& strawHitClusters() const { return strawhitclusters_; }
      KKSTRAWXINGCOL const& strawXings() const { return strawxings_; }
      PARAMHITCOL const& paramHits() const { return paramhits_; }
      KKIPAXINGCOL const& IPAXings() const { return ipaxings_; }
      KKSTXINGCOL const& STXings() const { return stxings_; }
      KKCRVXINGCOL const& CRVXings() const { return crvxings_; }
      KKMATCYLXINGCOL const& materialCylXings() const { return matcylxings_; }
      KKMATRECXINGCOL const& materialPlaneXings() const { return matrecxings_; }
      KKMATVOLXINGCOL const& materialVolumeXings() const { return matvolxings_; }
      KKMATCYLXINGCOL const& caloMaterialCylXings() const { return calomatcylxings_; }
      KKMATRECXINGCOL const& caloMaterialPlaneXings() const { return calomatrecxings_; }
      KKINTERCOL const& intersections() const { return inters_; }
      std::vector<std::string> const& extrapolationFailures() const { return extrapfails_; }
      bool rangedOut() const { return rangedout_; }
      KKCALOHITCOL const& caloHits() const { return calohits_; }
      void printFit(std::ostream& ost=std::cout,int detail=0) const;
      // allow reversing the charge (in some fits it can change dynamically)
      void reverseCharge() { tpart_ = static_cast<PDGCode::type>(tpart_*-1); }
      // other accessors
      auto const& strawHitClusterer() const { return shclusterer_; }
      // most recent track-level straw material scale (see StrawMaterialUpdater); the default (no scaling) if the updater never ran
      StrawMaterialScale const& strawMaterialScale() const { return smscale_; }
    protected:
      // cache the straw material scale when a StrawMaterialUpdater ran in this meta-iteration; otherwise keep the previous one,
      // consistent with KKStrawXing (see KinKal Track::configUpdated)
      void configUpdated(KinKal::MetaIterConfig const& miconfig) override {
        auto const* smscale = miconfig.findUpdater<StrawMaterialScale>();
        if(smscale != nullptr) smscale_ = *smscale;
      }
    private:
      // record the particle type
      PDGCode::type tpart_;
      KKSTRAWHITCLUSTERER shclusterer_; // clustering functor
      TrkFitFlag flag_;
      KKSTRAWHITCOL strawhits_;  // straw hits used in this fit
      KKSTRAWXINGCOL strawxings_;  // straw material crossings used in this fit
      KKCALOHITCOL calohits_;  // calo hits used in this fit
      PARAMHITCOL paramhits_;
      KKIPAXINGCOL ipaxings_;  // ipa material crossings used in extrapolation
      KKSTXINGCOL stxings_;  // stopping target material crossings used in extrapolation
      KKCRVXINGCOL crvxings_; // crv crossings using in extrapolation
      KKMATCYLXINGCOL matcylxings_; // passive cylindrical material crossings used in extrapolation
      KKMATRECXINGCOL matrecxings_; // passive planar material crossings used in extrapolation
      KKMATVOLXINGCOL matvolxings_; // passive volume material crossings used in extrapolation
      KKMATCYLXINGCOL calomatcylxings_; // calorimeter cylindrical material crossings used in the fit
      KKMATRECXINGCOL calomatrecxings_; // calorimeter planar material crossings used in the fit
      KKINTERCOL inters_; // other recorded intersections
      std::vector<std::string> extrapfails_; // why an extrapolation direction ended early (diagnostic text); the KalSeed carries the condition as TrkFitFlag::ExtrapFailed
      bool rangedout_ = false; // the particle stops in an extrapolation material; the KalSeed carries it as TrkFitFlag::RangedOut
      KKSTRAWHITCLUSTERCOL strawhitclusters_;  // straw hit clusters used in this fit
      StrawMaterialScale smscale_; // most recent straw material scale
      // give straw crossings the current straw material scale (for crossings added to or copied with the track)
      void setStrawMaterialScale(KKSTRAWXINGCOL const& strawxings) const { for(auto const& sxing : strawxings) sxing->setStrawMaterialScale(smscale_); }
      // utility function to convert to generic types
      void convertTypes( KKSTRAWHITCOL const& strawhits, KKSTRAWXINGCOL const& strawxings,KKCALOHITCOL const& calohits, PARAMHITCOL const& paramhits,
          MEASCOL& hits, EXINGCOL& exings);
      // add hits to clusters
      void addHitClusters(KKSTRAWHITCOL const& strawhits,KKSTRAWXINGCOL const& strawxings, MEASCOL& hits);
  };

  template <class KTRAJ> KKTrack<KTRAJ>::KKTrack(Config const& config, BFieldMap const& bfield, KTRAJ const& seedtraj, PDGCode::type tpart,
      KKSTRAWHITCLUSTERER const& shclusterer,
      KKSTRAWHITCOL const& strawhits,
      KKSTRAWXINGCOL const& strawxings,
      KKCALOHITCOL const& calohits,
      PARAMHITCOL const& paramhits) :
    KinKal::Track<KTRAJ>(config,bfield), tpart_(tpart), shclusterer_(shclusterer),
    strawhits_(strawhits), strawxings_(strawxings), calohits_(calohits), paramhits_(paramhits) {
      MEASCOL hits; // polymorphic container of hits
      EXINGCOL exings; // polymorphic container of detector element crossings
      // add the hits to clusters, as required
      addHitClusters(strawhits_,strawxings_,hits);
      if(this->config().plevel_ > 0){
        std::cout << "created " << strawhitclusters_.size() << " StrawHitClusters " << std::endl;
        for (auto const& shcluster : strawhitclusters_) {
          shcluster->print(std::cout,this->config().plevel_);
        }
      }
      convertTypes(strawhits_, strawxings_, calohits_, paramhits_, hits, exings);

      // now fit these
      this->fit(hits, exings, seedtraj);
    }


  template <class KTRAJ> KKTrack<KTRAJ>::KKTrack(Config const& config, BFieldMap const& bfield, PDGCode::type tpart,
      PKTRAJPTR& fittraj, KKSTRAWHITCOL& strawhits, KKSTRAWXINGCOL& strawxings, KKCALOHITCOL& calohits,
      PARAMHITCOL const& paramhits, DOMAINCOL& domains, StrawMaterialScale const& smscale) :
    KinKal::Track<KTRAJ>(config,bfield), tpart_(tpart),shclusterer_(StrawIdMask::none,0,0.0),
    strawhits_(strawhits), strawxings_(strawxings), calohits_(calohits), paramhits_(paramhits), smscale_(smscale) {
    // start from the straw material scale of the original fit: it persists until a StrawMaterialUpdater runs
    setStrawMaterialScale(strawxings_);
    // convert types
    MEASCOL hits; // polymorphic container of hits
    EXINGCOL exings; // polymorphic container of detector element crossings
    convertTypes(strawhits_, strawxings_, calohits_, paramhits_, hits, exings);
    this->fit(hits,exings,domains,fittraj);
    // add ParameterHit, intersect, extrapolate, ... TODO
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addHitClusters(KKSTRAWHITCOL const& strawhits,KKSTRAWXINGCOL const& strawxings,MEASCOL& hits) {
    if(shclusterer_.clusterLevel() != StrawIdMask::none){
      for(auto const& strawhitptr : strawhits){
        bool added(false);
        for(auto& shclusterptr : strawhitclusters_) {
          if(shclusterptr->canAddHit(strawhitptr,shclusterer_)){
            shclusterptr->addHit(strawhitptr,shclusterer_);
            added = true;
            break;
          }
        }
        if(!added){
          strawhitclusters_.emplace_back(std::make_shared<KKSTRAWHITCLUSTER>(strawhitptr));
          hits.emplace_back(std::static_pointer_cast<MEAS>(strawhitclusters_.back()));
        }
      }
      // now add material between clusters
      for(auto& shclusterptr : strawhitclusters_) {
        if(shclusterptr->strawHits().size()>1){
          auto trange = shclusterptr->timeRange();
          for(auto const& sxing : strawxings ) {
            if(trange.inRange(sxing->time())){
              shclusterptr->addXing(sxing);
            }
          }
          // also check existing material
          for(auto const& sxing : strawxings_ ) {
            if(trange.inRange(sxing->time())){
              shclusterptr->addXing(sxing);
            }
          }
        }
      }
    }
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::convertTypes(
      KKSTRAWHITCOL const& strawhits,
      KKSTRAWXINGCOL const& strawxings,
      KKCALOHITCOL const& calohits,
      PARAMHITCOL const& paramhits,
      MEASCOL& hits, EXINGCOL& exings) {
    hits.reserve(strawhits_.size() + calohits_.size()+paramhits_.size());
    exings.reserve(strawxings_.size());
    for(auto const& strawhit : strawhits)hits.emplace_back(std::static_pointer_cast<MEAS>(strawhit));
    for(auto const& calohit : calohits)hits.emplace_back(std::static_pointer_cast<MEAS>(calohit));
    for(auto const& paramhit : paramhits)hits.emplace_back(std::static_pointer_cast<MEAS>(paramhit));
    for(auto const& strawxing : strawxings)exings.emplace_back(std::static_pointer_cast<EXING>(strawxing));
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::extendTrack(Config const& config,
      KKSTRAWHITCOL const& strawhits, KKSTRAWXINGCOL const& strawxings, KKCALOHITCOL const& calohits) {
    // convert the hits and Xings to generic types and extend the track
    MEASCOL hits; // polymorphic container of hits
    EXINGCOL exings; // polymorphic container of detector element crossings
    addHitClusters(strawhits,strawxings,hits);
    if(strawhits.size() > 0 && this->config().plevel_ > 0){
      unsigned nhit(0);
      std::cout << "extended " << strawhits.size() << " hits into " << strawhitclusters_.size() << " StrawHitClusters " << std::endl;
      for (auto const& shcluster : strawhitclusters_) {
        for(auto const& strawhit : strawhits ) {
          for (auto const& sh : shcluster->strawHits()) {
            if(strawhit->strawId() == sh->strawId()){
              shcluster->print(std::cout,this->config().plevel_);
            }
          }
        }
        nhit += shcluster->strawHits().size();
      }
      if(nhit != strawhits_.size()+strawhits.size()) std::cout << "cluster hit sum doesn't match " << nhit << " " << strawhits_.size() << std::endl;
    }
    PARAMHITCOL paramhits;
    convertTypes(strawhits,strawxings,calohits,paramhits,hits,exings);
    // added straw crossings start with the current straw material scale, like the existing ones
    setStrawMaterialScale(strawxings);
    this->extend(config,hits,exings);
    // store the new hits
    strawhits_.reserve(strawhits_.size()+strawhits.size());
    calohits_.reserve(calohits_.size()+calohits.size());
    strawxings_.reserve(strawxings_.size()+strawxings.size());
    for(auto const& strawhit : strawhits)strawhits_.emplace_back(strawhit);
    for(auto const& calohit : calohits)calohits_.emplace_back(calohit);
    for(auto const& strawxing : strawxings)strawxings_.emplace_back(strawxing);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::extendTrack( EXINGCOL const& exings) {
    for(auto const& exing : exings){
      auto sxing = std::dynamic_pointer_cast<KKSTRAWXING>(exing);
      if(sxing) sxing->setStrawMaterialScale(smscale_);
    }
    MEASCOL nohits;
    this->extend(this->config(),nohits,exings);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addMaterialCylXing(KKMATCYLXINGPTR const& matxingptr,TimeDir const& tdir) {
    // convert to a generic Xing
    std::shared_ptr<KinKal::ElementXing<KTRAJ>> exptr = std::static_pointer_cast<KinKal::ElementXing<KTRAJ>>(matxingptr);
    // extrapolate the fit through this xing
    if(!this->extrapolate(exptr,tdir))throw cet::exception("RECO")<<"mu2e::KKTrack: cylindrical material shell extrapolation failure"
      << " sid " << matxingptr->surfaceId() << " time " << matxingptr->time()
      << " normDot " << matxingptr->intersection().norm_.Dot(matxingptr->intersection().pdir_)
      << " active " << matxingptr->active() << std::endl;
    // store the xing
    matcylxings_.push_back(matxingptr);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addCaloMaterialXings(KKMATRECXINGCOL const& planexings, KKMATCYLXINGCOL const& cylxings) {
    EXINGCOL exings;
    for(auto const& matxing : planexings)exings.emplace_back(std::static_pointer_cast<EXING>(matxing));
    for(auto const& matxing : cylxings)exings.emplace_back(std::static_pointer_cast<EXING>(matxing));
    MEASCOL nohits;
    // refit with a single meta-iteration at the final temperature and no updaters, so the hit states are kept.
    // Replaying the full schedule re-anneals and re-runs the hit updaters, which can change hits and fail good fits
    auto matconfig = this->config();
    matconfig.schedule_ = KinKal::Config::Schedule{KinKal::MetaIterConfig(matconfig.schedule().back().temperature())};
    this->extend(matconfig,nohits,exings);
    for(auto const& matxing : planexings)calomatrecxings_.emplace_back(matxing);
    for(auto const& matxing : cylxings)calomatcylxings_.emplace_back(matxing);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addMaterialPlaneXing(KKMATRECXINGPTR const& matxingptr,TimeDir const& tdir) {
    // convert to a generic Xing
    std::shared_ptr<KinKal::ElementXing<KTRAJ>> exptr = std::static_pointer_cast<KinKal::ElementXing<KTRAJ>>(matxingptr);
    // extrapolate the fit through this xing
    if(!this->extrapolate(exptr,tdir))throw cet::exception("RECO")<<"mu2e::KKTrack: passive material plane extrapolation failure"
      << " sid " << matxingptr->surfaceId() << " time " << matxingptr->time()
      << " normDot " << matxingptr->intersection().norm_.Dot(matxingptr->intersection().pdir_)
      << " active " << matxingptr->active() << std::endl;
    // store the xing
    matrecxings_.push_back(matxingptr);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addMaterialVolumeXing(KKMATVOLXINGPTR const& matxingptr,TimeDir const& tdir) {
    std::shared_ptr<KinKal::ElementXing<KTRAJ>> exptr = std::static_pointer_cast<KinKal::ElementXing<KTRAJ>>(matxingptr);
    if(!this->extrapolate(exptr,tdir))throw cet::exception("RECO")<<"mu2e::KKTrack: passive material volume extrapolation failure"
      << " sid " << matxingptr->surfaceId() << " time " << matxingptr->time() << " path " << matxingptr->path() << std::endl;
    matvolxings_.push_back(matxingptr);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::printFit(std::ostream& ost,int printlevel) const {
    TRACK::print(ost,0);
    ost << "Fit with " << strawhits_.size() << " StrawHits and " << calohits_.size() << " CaloHits and " << strawxings_.size() << " Straw Xings" << std::endl;
    if(printlevel > 2){
      for(auto const& strawhit : strawhits_) strawhit->print(std::cout,2);
      for(auto const& calohit : calohits_) calohit->print(std::cout,2);
      for(auto const& strawxing :strawxings_) strawxing->print(std::cout,2);
      for(auto const& strawhitcluster :strawhitclusters_) strawhitcluster->print(std::cout,2);
    }
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addIPAXing(KKIPAXINGPTR const& ipaxingptr,TimeDir const& tdir) {
    // convert to a generic Xing
    std::shared_ptr<KinKal::ElementXing<KTRAJ>> exptr = std::static_pointer_cast<KinKal::ElementXing<KTRAJ>>(ipaxingptr);
    // extrapolate the fit throug this xing
    if(!this->extrapolate(exptr,tdir))throw cet::exception("RECO")<<"mu2e::KKTrack: Shell extrapolation failure"<< std::endl;
    // store the xing
    ipaxings_.push_back(ipaxingptr);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addSTXing(KKSTXINGPTR const& stxingptr,TimeDir const& tdir) {
    // convert to a generic Xing
    std::shared_ptr<KinKal::ElementXing<KTRAJ>> exptr = std::static_pointer_cast<KinKal::ElementXing<KTRAJ>>(stxingptr);
    // extrapolate the fit through this xing
    if(!this->extrapolate(exptr,tdir))throw cet::exception("RECO")<<"mu2e::KKTrack: Shell extrapolation failure"<< std::endl;
    // store the xing
    stxings_.push_back(stxingptr);
  }

  template <class KTRAJ> void KKTrack<KTRAJ>::addCRVXing(KKCRVXINGPTR const& crvxingptr,TimeDir const& tdir) {
    // convert to a generic Xing
    std::shared_ptr<KinKal::ElementXing<KTRAJ>> exptr = std::static_pointer_cast<KinKal::ElementXing<KTRAJ>>(crvxingptr);
    // extrapolate the fit throug this xing
    if(!this->extrapolate(exptr,tdir))throw cet::exception("RECO")<<"mu2e::KKTrack: Shell extrapolation failure"<< std::endl;
    // store the xing
    crvxings_.push_back(crvxingptr);
  }

}
#endif
