//
// Instantiation of RegrowKalSeed for KinematicLine fits
//
// Original author: D. Brown (LBNL) 4/18/2025
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "fhiclcpp/types/Tuple.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/Handle.h"
// conditions
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/TrackerConditions/inc/StrawResponse.hh"
#include "Offline/TrackerConditions/inc/TrackerStatus.hh"
#include "Offline/BFieldGeom/inc/BFieldManager.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "Offline/KinKalGeom/inc/KinKalGeom.hh"
// utiliites
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include "Offline/GeneralUtilities/inc/Angles.hh"
#include "Offline/TrkReco/inc/TrkUtilities.hh"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/GeneralUtilities/inc/OwningPointerCollection.hh"
// data
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/DataProducts/inc/Helicity.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/TrkFitDirection.hh"
#include "Offline/DataProducts/inc/IndexMap.hh"
#include "Offline/MCDataProducts/inc/KalSeedMC.hh"
// KinKal
#include "KinKal/Fit/Track.hh"
#include "KinKal/Fit/Config.hh"
#include "KinKal/General/Parameters.hh"
#include "KinKal/General/Vectors.hh"
#include "KinKal/Geometry/Cylinder.hh"
#include "KinKal/Geometry/Disk.hh"
#include "KinKal/Geometry/Frustrum.hh"
#include "KinKal/Trajectory/KinematicLine.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/Trajectory/PiecewiseClosestApproach.hh"
#include "KinKal/Geometry/ParticleTrajectoryIntersect.hh"
// Mu2eKinKal
#include "Offline/Mu2eKinKal/inc/KKFit.hh"
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include "Offline/Mu2eKinKal/inc/StrawMaterialUpdater.hh"
#include "Offline/Mu2eKinKal/inc/KKTrack.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHit.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHitCluster.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawXing.hh"
#include "Offline/Mu2eKinKal/inc/KKCaloHit.hh"
#include "Offline/Mu2eKinKal/inc/KKBField.hh"
#include "Offline/Mu2eKinKal/inc/KKExtrap.hh"
// C++
#include <iostream>
#include <string>
#include <functional>
#include <map>
#include <vector>
#include <memory>

namespace mu2e {
  using KinKal::VEC3;
  using KinKal::DMAT;
  using KinKal::DVEC;
  using KinKal::TimeDir;
  using KinKal::Config;
  using MatEnv::DetMaterial;
  using KKConfig = Mu2eKinKal::KinKalConfig;
  using Mu2eKinKal::KKFinalConfig;
  using KKFitConfig = Mu2eKinKal::KKFitConfig;
  using KKModuleConfig = Mu2eKinKal::KKModuleConfig;
  using SDIS = std::set<StrawDigiIndex>;

  using Name    = fhicl::Name;
  using Comment = fhicl::Comment;
  struct RegrowKinematicLineConfig {
    fhicl::Atom<int> debug{Name("debug"), Comment("Debug level"), 0};
    fhicl::Atom<art::InputTag> kalSeedCollection {Name("KalSeedCollection"), Comment("KalSeed collection to process") };
    fhicl::Atom<art::InputTag> comboHitCollection {Name("ComboHitCollection"), Comment("Reduced ComboHit collection") };
    fhicl::Atom<art::InputTag> indexMap {Name("StrawDigiIndexMap"), Comment("Map between original and reduced ComboHits") };
    fhicl::OptionalAtom<art::InputTag> kalSeedMCAssns {Name("KalSeedMCAssns"), Comment("Association to KalSeedMC. If set, regrown KalSeeds will be associated with the same KalSeedMC as the original") };
    fhicl::Table<KKFitConfig> kkfitSettings { Name("KKFitSettings") };
    fhicl::Table<KKConfig> fitSettings { Name("RefitSettings") };
    fhicl::OptionalTable<KKConfig> metaUnbiasSettings { Name("MetaUnbiasSettings"), Comment("Optional schedule used to compute metaunbiased StrawHit residuals (refitting with each hit excluded, re-running the meta-iterations)") };
    fhicl::OptionalTable<KKExtrapConfig> extrapSettings { Name("ExtrapolationSettings") };
  };

  class RegrowKinematicLine : public art::EDProducer {
    public:
      using Parameters = art::EDProducer::Table<RegrowKinematicLineConfig>;
      using KTRAJ = KinKal::KinematicLine;
      using PKTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
      using PKTRAJPTR = std::unique_ptr<PKTRAJ>;
      using KKTRK = KKTrack<KTRAJ>;
      using KKTRKCOL = OwningPointerCollection<KKTRK>;
      using KKSTRAWHIT = KKStrawHit<KTRAJ>;
      using KKSTRAWHITPTR = std::shared_ptr<KKSTRAWHIT>;
      using KKSTRAWHITCOL = std::vector<KKSTRAWHITPTR>;
      using KKSTRAWXING = KKStrawXing<KTRAJ>;
      using KKSTRAWXINGPTR = std::shared_ptr<KKSTRAWXING>;
      using KKSTRAWXINGCOL = std::vector<KKSTRAWXINGPTR>;
      using KKIPAXING = KKShellXing<KTRAJ,KinKal::Cylinder>;
      using KKIPAXINGPTR = std::shared_ptr<KKIPAXING>;
      using KKIPAXINGCOL = std::vector<KKIPAXINGPTR>;
      using KKSTXING = KKShellXing<KTRAJ,KinKal::Annulus>;
      using KKSTXINGPTR = std::shared_ptr<KKSTXING>;
      using KKSTXINGCOL = std::vector<KKSTXINGPTR>;
      using KKCALOHIT = KKCaloHit<KTRAJ>;
      using KKCALOHITPTR = std::shared_ptr<KKCALOHIT>;
      using KKCALOHITCOL = std::vector<KKCALOHITPTR>;
      using PARAMHIT = KinKal::ParameterHit<KTRAJ>;
      using PARAMHITPTR = std::shared_ptr<PARAMHIT>;
      using PARAMHITCOL = std::vector<PARAMHITPTR>;
      using KKFIT = KKFit<KTRAJ>;

      using MEAS = KinKal::Hit<KTRAJ>;
      using MEASPTR = std::shared_ptr<MEAS>;
      using MEASCOL = std::vector<MEASPTR>;
      using EXING = KinKal::ElementXing<KTRAJ>;
      using EXINGPTR = std::shared_ptr<EXING>;
      using EXINGCOL = std::vector<EXINGPTR>;
      using DOMAINPTR = std::shared_ptr<KinKal::Domain>;
      using DOMAINCOL = std::set<DOMAINPTR>;

      explicit RegrowKinematicLine(const Parameters& settings);
      void beginRun(art::Run& run) override;
      void produce(art::Event& event) override;
      void endJob() override;
    private:
      int debug_;
      ProditionsHandle<StrawResponse> strawResponse_h_;
      ProditionsHandle<TrackerStatus> trackerStatus_h_;
      ProditionsHandle<Tracker> alignedTracker_h_;
      std::unique_ptr<KinKal::BFieldMap> kkbf_;
      Config config_; // refit configuration object, containing the fit schedule
      Config muconfig_; // optional configuration for metaunbiasing hits
      KKFIT kkfit_;
      art::ProductToken<KalSeedCollection> kseedcol_T_;
      art::ProductToken<ComboHitCollection> chcol_T_;
      art::ProductToken<IndexMap> indexmap_T_;
      art::InputTag ksmca_T_;
      bool fillMCAssns_;
      std::unique_ptr<KKExtrap> extrap_;
  };

  RegrowKinematicLine::RegrowKinematicLine(const Parameters& settings) : art::EDProducer(settings),
  debug_(settings().debug()),
  config_(Mu2eKinKal::makeTrackConfig<KTRAJ>(settings().fitSettings())),
  kkfit_(settings().kkfitSettings()),
  kseedcol_T_(consumes<KalSeedCollection>(settings().kalSeedCollection())),
  chcol_T_(consumes<ComboHitCollection>(settings().comboHitCollection())),
  indexmap_T_(consumes<IndexMap>(settings().indexMap())),
  fillMCAssns_(settings().kalSeedMCAssns(ksmca_T_))
  {
    produces<KKTRKCOL>();
    produces<KalSeedCollection>();
    if(settings().extrapSettings())extrap_ = make_unique<KKExtrap>(*settings().extrapSettings());
    if(extrap_) extrap_->checkConfig(config_);
    if(settings().metaUnbiasSettings()){
      muconfig_ = Mu2eKinKal::makeConfig(*settings().metaUnbiasSettings());
      if(muconfig_.schedule().size() <= 1)
        throw cet::exception("RECO")<<"mu2e::RegrowKinematicLine: MetaUnbiasSettings requires a non-empty schedule with at least two iterations" << endl;
    }
    if( fillMCAssns_){
      consumes<KalSeedMCAssns>(ksmca_T_);
      produces <KalSeedMCAssns>();
    }
  }

  void RegrowKinematicLine::beginRun(art::Run& run)
  {
    GeomHandle<BFieldManager> bfmgr;
    GeomHandle<DetectorSystem> det;
    kkbf_ = std::move(std::make_unique<KKBField>(*bfmgr,*det));
  }

  void RegrowKinematicLine::produce(art::Event& event)
  {
    // proditions
    auto const& strawresponse = strawResponse_h_.getPtr(event.id());
    auto const& trackerstatus = trackerStatus_h_.getPtr(event.id()).get();
    auto const& tracker = alignedTracker_h_.getPtr(event.id()).get();
    GeomHandle<mu2e::Tracker> nominalTracker_h;
    GeomHandle<Calorimeter> calo_h;

   // find input event data
    auto kseed_H = event.getValidHandle<KalSeedCollection>(kseedcol_T_);
    const auto& kseedcol = *kseed_H;
    auto ch_H = event.getValidHandle<ComboHitCollection>(chcol_T_);
    const auto& chcol = *ch_H;
    auto indexmap_H = event.getValidHandle<IndexMap>(indexmap_T_);
    const auto& indexmap = *indexmap_H;
    auto KalSeedCollectionPID = event.getProductID<KalSeedCollection>();
    auto KalSeedCollectionGetter = event.productGetter(KalSeedCollectionPID);
    art::Handle<KalSeedMCAssns> ksmca_H;
    // create outputs
    unique_ptr<KKTRKCOL> ktrkcol(new KKTRKCOL );
    unique_ptr<KalSeedCollection> rgkseedcol(new KalSeedCollection );
    std::unique_ptr<KalSeedMCAssns> ksmca;
    // KalSeedMCAssns is a single flat product spanning every KalSeedCollection SelectRecoMC was
    // configured with, so it cannot be indexed by this module's position within its own input
    // collection. Build the KalSeed -> KalSeedMC lookup once per event instead.
    std::map<art::Ptr<KalSeed>,art::Ptr<KalSeedMC>> mcmap;
    // deal with MC
    if(fillMCAssns_){
      ksmca_H = event.getHandle<KalSeedMCAssns>(ksmca_T_);
      if(!ksmca_H)throw cet::exception("RECO")<<"mu2e::RegrowKinematicLine: No KalSeedMCAssns found" << endl;
      ksmca = std::unique_ptr<KalSeedMCAssns>(new KalSeedMCAssns);
      for(auto const& assn : *ksmca_H) mcmap[assn.first] = assn.second;
    }
    size_t iseed(0);
    for (auto const& kseed : kseedcol) {
      if(!kseed.kinematicLineFit())throw cet::exception("RECO")<<"mu2e::RegrowKinematicLine: passed KalSeed from non-KinematicLine fit " << endl;
      // regrow the components from the seed
      PKTRAJPTR trajptr = kseed.kinematicLineFitTrajectory();
      KKSTRAWHITCOL strawhits;
      strawhits.reserve(kseed.hits().size());
      KKSTRAWXINGCOL strawxings;
      strawxings.reserve(kseed.straws().size());
      KKCALOHITCOL calohits;
      PARAMHITCOL paramhits;
      DOMAINCOL domains;
      // create the trajectory. This is done here to be strongly typed
      auto goodhits = kkfit_.regrowComponents(kseed, chcol, indexmap,
          *tracker,*calo_h,*strawresponse,*kkbf_,
          trajptr, strawhits, calohits, paramhits, strawxings, domains);
      if(debug_ > 0){
        std::cout << "Regrew " << strawhits.size() << " straw hits, " << strawxings.size() << " straw xings, " << calohits.size() << " CaloHits, " << paramhits.size() << " ParameterHits, and " << domains.size() << " domains, status = " << goodhits << std::endl;
      }
      if(debug_ > 2){
        unsigned nhactive(0);
        unsigned nsactive(0);
        for( auto const& strawh : strawhits)if(strawh->active())++nhactive;
        for( auto const& strawx : strawxings)if(strawx->active())++nsactive;
        std::cout << "Regrew " << nhactive << " active hits and " << nsactive << " active straws" << std::endl;

      }
      if(debug_ > 5)static_cast<KinKal::PiecewiseTrajectory<KTRAJ>*>(trajptr.get())->print(std::cout,2);
      if(goodhits){
      // create the KKTrack from these components
        auto ktrk = std::make_unique<KKTRK>(config_,*kkbf_,kseed.particle(),trajptr,strawhits,strawxings,calohits,paramhits,domains,kseed.strawMaterialScale());
        if(ktrk && ktrk->fitStatus().usable()){
          if(debug_ > 0) std::cout << "RegrowKinematicLine: successful track refit" << std::endl;
          if(muconfig_.schedule().size() > 0)kkfit_.metaUnbiasStrawHits(muconfig_,*ktrk);
          // extrapolate as requested
          if(extrap_)extrap_->extrapolate(*ktrk);
          // sample the fit as requested
          kkfit_.sampleFit(*ktrk);
          // convert to seed output format
          TrkFitFlag fitflag = kseed.status();
          fitflag.merge(TrkFitFlag::Regrown);
          auto rgks = kkfit_.createSeed(*ktrk,fitflag,*calo_h,*nominalTracker_h,*trackerstatus);
          rgkseedcol->push_back(rgks);
          if(fillMCAssns_){
            // find the MC assns
            auto origksp = art::Ptr<KalSeed>(kseed_H,iseed);
            auto imc = mcmap.find(origksp);
            if(imc == mcmap.end())throw cet::exception("Reco")<<"mu2e::RegrowKinematicLine: can't find MC associated with KalSeed"<< std::endl;
            auto mcseedp = imc->second;
            auto rgksp = art::Ptr<KalSeed>(KalSeedCollectionPID,rgkseedcol->size()-1,KalSeedCollectionGetter);
            ksmca->addSingle(rgksp,mcseedp);
            // add the original too
            ksmca->addSingle(origksp,mcseedp);
          }
          if(debug_ > 5)static_cast<const KinKal::PiecewiseTrajectory<KTRAJ>&>(ktrk->fitTraj()).print(std::cout,2);
          ktrkcol->push_back(ktrk.release());
        } else if(debug_ > 0)
          std::cout << "RegrowKinematicLine: failed track refit, status " << ktrk->fitStatus() << std::endl;
      }
      ++iseed;
    }
    // store output
    event.put(move(ktrkcol));
    event.put(move(rgkseedcol));
    if(fillMCAssns_)event.put(move(ksmca));
  }

  void RegrowKinematicLine::endJob()
  {
    if(extrap_) extrap_->printSummary(moduleDescription().moduleLabel());
  }

}
DEFINE_ART_MODULE(mu2e::RegrowKinematicLine)
