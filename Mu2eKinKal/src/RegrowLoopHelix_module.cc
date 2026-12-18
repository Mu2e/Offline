//
// Instantiation of RegrowKalSeed for LoopHelix fits
//
// Original author: D. Brown (LBNL) 4/18/2025
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "fhiclcpp/types/Tuple.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "art/Framework/Core/EDFilter.h"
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
#include "KinKal/Trajectory/LoopHelix.hh"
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
#include "Offline/Mu2eKinKal/inc/KKSTTransit.hh"
#include "Offline/RecoDataProducts/inc/TrkMaterialTransit.hh"
#include "Offline/RecoDataProducts/inc/KalSeedAssns.hh"
// C++
#include <iostream>
#include <string>
#include <functional>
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
  struct RegrowLoopHelixConfig {
    fhicl::Atom<int> debug{Name("debug"), Comment("Debug level"), 0};
    fhicl::OptionalAtom<art::InputTag> kalSeedCollection {Name("KalSeedCollection"), Comment("KalSeed collection to process") };
    fhicl::OptionalAtom<art::InputTag> kalSeedPtrCollection {Name("KalSeedPtrCollection"), Comment("Collection of KalSeedPtrs to process") };
    fhicl::Atom<art::InputTag> comboHitCollection {Name("ComboHitCollection"), Comment("Reduced ComboHit collection") };
    fhicl::OptionalAtom<art::InputTag> caloClusterCollection {Name("CaloClusterCollection"),     Comment("CaloCluster collection ") };
    fhicl::Atom<art::InputTag> indexMap {Name("StrawDigiIndexMap"), Comment("Map between original and reduced ComboHits") };
    fhicl::OptionalAtom<art::InputTag> kalSeedMCAssns {Name("KalSeedMCAssns"), Comment("Association to KalSeedMC. If set, regrown KalSeeds will be associated with the same KalSeedMC as the original") };
    fhicl::OptionalAtom<bool> copyKalSeedMCs { Name("CopyKalSeedMCs"), Comment("If set, and KalSeedMCs are referenced, create a deep copy of the input") };
    fhicl::OptionalAtom<int> fitParticle {  Name("FitParticle"), Comment("PDG code of particle type to refit: e-, e+, mu-, ...")};
    fhicl::Table<KKFitConfig> kkfitSettings { Name("KKFitSettings") };
    fhicl::Table<KKConfig> fitSettings { Name("RefitSettings") };
    fhicl::OptionalTable<KKConfig> metaUnbiasSettings { Name("MetaUnbiasSettings"), Comment("Optional schedule used to compute metaunbiased StrawHit residuals (refitting with each hit excluded, re-running the meta-iterations)") };
    fhicl::Atom<bool> extend {Name("Extend"), Comment("Extend the fit") };
    fhicl::Atom<std::string> mustRegrow{ Name("MustRegrow"), Comment("Required track regrowing success for event to pass: 'None', 'Any' or 'All'")};

    fhicl::OptionalTable<KKExtrapConfig> extrapSettings { Name("ExtrapolationSettings") };
    fhicl::OptionalTable<KKSTTransitConfig> stTransitSettings { Name("STTransitSettings"), Comment("If present, estimate the stopping target material transited by the fit (including extrapolation) and save it as TrkMaterialTransit, associated to the regrown KalSeed. Requires ExtrapolationSettings with Upstream : true") };
  };

  class RegrowLoopHelix : public art::EDFilter {
    public:
      using Parameters = art::EDFilter::Table<RegrowLoopHelixConfig>;
      using KTRAJ = KinKal::LoopHelix;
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

      enum regrown {none=0,any,all}; // states for event testing

      explicit RegrowLoopHelix(const Parameters& settings);
      bool beginRun(art::Run& run) override;
      bool filter(art::Event& event) override;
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
      art::ProductToken<KalSeedPtrCollection> kseedptrcol_T_;
      art::ProductToken<ComboHitCollection> chcol_T_;
      art::ProductToken<CaloClusterCollection> cccol_T_;
      art::ProductToken<IndexMap> indexmap_T_;
      art::InputTag ksmca_T_;
      bool fillMCAssns_ = false, copyKalSeedMCs_ = false;
      bool extend_;
      bool has_cccol_, has_kseedcol_, has_kseedptrcol_;
      std::unique_ptr<KKExtrap> extrap_;
      std::unique_ptr<KKSTTransit> sttransit_; // ST material transit helper
      PDGCode::type tpart_ = PDGCode::unknown;
      regrown mustregrow_; // requirement on tracks to regrow for the event to pass
  };

  RegrowLoopHelix::RegrowLoopHelix(const Parameters& settings) : art::EDFilter(settings),
  debug_(settings().debug()),
  config_(Mu2eKinKal::makeTrackConfig<KTRAJ>(settings().fitSettings())),
  kkfit_(settings().kkfitSettings()),
  chcol_T_(consumes<ComboHitCollection>(settings().comboHitCollection())),
  indexmap_T_(consumes<IndexMap>(settings().indexMap())),
  fillMCAssns_(settings().kalSeedMCAssns(ksmca_T_)),
  extend_(settings().extend()),
  has_cccol_(settings().caloClusterCollection()),
  has_kseedcol_(settings().kalSeedCollection()),
  has_kseedptrcol_(settings().kalSeedPtrCollection())
  {
    produces<KKTRKCOL>();
    produces<KalSeedCollection>();
    if(settings().extrapSettings())extrap_ = make_unique<KKExtrap>(*settings().extrapSettings());
    if(extrap_) extrap_->checkConfig(config_);
    if(settings().stTransitSettings()){
      sttransit_ = make_unique<KKSTTransit>(*settings().stTransitSettings());
      produces<TrkMaterialTransitCollection>();
      produces<KalMaterialTransitAssns>();
    }
    // the ST transit is only meaningful for trajectories extrapolated upstream through the ST
    if(sttransit_ && !(extrap_ && extrap_->upstream()))
      throw cet::exception("CONFIG") << "mu2e::RegrowLoopHelix: STTransitSettings requires ExtrapolationSettings with Upstream : true;"
        << " without upstream extrapolation the fit never reaches the stopping target" << endl;
    if(settings().metaUnbiasSettings()){
      muconfig_ = Mu2eKinKal::makeConfig(*settings().metaUnbiasSettings());
      if(muconfig_.schedule().size() <= 1)
        throw cet::exception("RECO")<<"mu2e::RegrowLoopHelix: MetaUnbiasSettings requires a non-empty schedule with at least two iterations" << endl;
    }
    if( fillMCAssns_){
      consumes<KalSeedMCAssns>(ksmca_T_);
      produces <KalSeedMCAssns>();
      // require KalSeedMC copy choice
      if(!(settings().copyKalSeedMCs(copyKalSeedMCs_)))
        throw cet::exception("RECO")<<"mu2e::RegrowLoopHelix: Specify if KalSeedMC Collection is deep copied or not" << endl;
      if(copyKalSeedMCs_){
        produces<KalSeedMCCollection>();
      }
    }
    if(!(has_kseedcol_ || has_kseedptrcol_) || (has_kseedcol_ && has_kseedptrcol_))
      throw cet::exception("RECO")<<"mu2e::RegrowLoopHelix: exactly 1 of KalSeedCollection or KalSeedPtrCollection must be specified" << endl;
    if(has_kseedcol_)kseedcol_T_ = art::ProductToken<KalSeedCollection>(consumes<KalSeedCollection>(settings().kalSeedCollection().value()));
    if(has_kseedptrcol_)kseedptrcol_T_ = art::ProductToken<KalSeedPtrCollection>(consumes<KalSeedPtrCollection>(settings().kalSeedPtrCollection().value()));
    if(has_cccol_) cccol_T_ = art::ProductToken<CaloClusterCollection>(consumes<CaloClusterCollection>(settings().caloClusterCollection().value()));
    int type;
    if(settings().fitParticle(type))tpart_ = static_cast<PDGCode::type>(type);

    if(settings().mustRegrow() == "None")
      mustregrow_ = none;
    else if(settings().mustRegrow() == "Any")
      mustregrow_ = any;
    else if(settings().mustRegrow() == "All")
      mustregrow_ = all;
    else
      throw cet::exception("RECO")<<"mu2e::RegrowLoopHelix: invalid regrow success requirement " << settings().mustRegrow() << " : Enter 'None', 'Any' or 'All'" << endl;
  }

  bool RegrowLoopHelix::beginRun(art::Run& run)
  {
    GeomHandle<BFieldManager> bfmgr;
    GeomHandle<DetectorSystem> det;
    kkbf_ = std::move(std::make_unique<KKBField>(*bfmgr,*det));
    if(sttransit_) sttransit_->beginRun();
    return true;
  }

  bool RegrowLoopHelix::filter(art::Event& event)
  {
    // proditions
    auto const& strawresponse = strawResponse_h_.getPtr(event.id());
    auto const& trackerstatus = trackerStatus_h_.getPtr(event.id()).get();
    auto const& tracker = alignedTracker_h_.getPtr(event.id()).get();
    GeomHandle<mu2e::Tracker> nominalTracker_h;
    GeomHandle<Calorimeter> calo_h;
   // find input event data
    auto ch_H = event.getValidHandle<ComboHitCollection>(chcol_T_);
    const auto& chcol = *ch_H;
    auto cc_H = event.getHandle<CaloClusterCollection>(cccol_T_);
    auto indexmap_H = event.getValidHandle<IndexMap>(indexmap_T_);
    const auto& indexmap = *indexmap_H;
    auto KalSeedCollectionPID = event.getProductID<KalSeedCollection>();
    auto KalSeedCollectionGetter = event.productGetter(KalSeedCollectionPID);
    unique_ptr<TrkMaterialTransitCollection> sttcol(new TrkMaterialTransitCollection);
    unique_ptr<KalMaterialTransitAssns> sttassns(new KalMaterialTransitAssns);
    art::ProductID sttPID;
    art::EDProductGetter const* sttGetter(nullptr);
    if(sttransit_){
      sttPID = event.getProductID<TrkMaterialTransitCollection>();
      sttGetter = event.productGetter(sttPID);
    }
    art::ProductID KalSeedMCCollectionPID;
    art::Handle<KalSeedMCAssns> ksmca_H;
    // create outputs
    unique_ptr<KKTRKCOL> ktrkcol(new KKTRKCOL );
    unique_ptr<KalSeedCollection> rgkseedcol(new KalSeedCollection );
    std::unique_ptr<KalSeedMCAssns> rgksmca;
    std::unique_ptr<KalSeedMCCollection> rgksmcc;
    // deal with MC
    if(fillMCAssns_){
      ksmca_H = event.getHandle<KalSeedMCAssns>(ksmca_T_);
      if(!ksmca_H)throw cet::exception("RECO")<<"mu2e::RegrowLoopHelix: No KalSeedMCAssns found" << endl;
      rgksmca = std::unique_ptr<KalSeedMCAssns>(new KalSeedMCAssns);
      if(copyKalSeedMCs_){
        rgksmcc = std::unique_ptr<KalSeedMCCollection>(new KalSeedMCCollection);
        KalSeedMCCollectionPID = event.getProductID<KalSeedMCCollection>();
      }
    }

    KalSeedPtrCollection kseedptrs;
    if(has_kseedptrcol_){
      auto kseedptr_H = event.getValidHandle<KalSeedPtrCollection>(kseedptrcol_T_);
      kseedptrs = *kseedptr_H;
    } else if(has_kseedcol_){
      auto kseed_H = event.getValidHandle<KalSeedCollection>(kseedcol_T_);
      const auto& kseedcol = *kseed_H;
      for(size_t iks = 0; iks < kseedcol.size(); ++iks){
        kseedptrs.emplace_back(kseed_H,iks);
      }
    }

    for (auto const& kseedptr : kseedptrs) {
      auto const& kseed = *kseedptr;
      if(!kseed.loopHelixFit())throw cet::exception("RECO")<<"mu2e::RegrowLoopHelix: passed KalSeed from non-LoopHelix fit " << endl;
      auto tpart = tpart_ != PDGCode::unknown ? static_cast<PDGCode>(std::copysign(static_cast<int>(tpart_),static_cast<int>(kseed.particle()))) : kseed.particle(); // optionally override the particle type
      // regrow the components from the seed
      PKTRAJPTR trajptr = kseed.loopHelixFitTrajectory(tpart);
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
      if(debug_ > 1){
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
      // require hits and consistent BField domains
      if(goodhits && (domains.size() > 0 || !config_.bfcorr_)){
      // create the KKTrack from these
        auto ktrk = std::make_unique<KKTRK>(config_,*kkbf_,tpart,trajptr,strawhits,strawxings,calohits,paramhits, domains, kseed.strawMaterialScale());
        if(ktrk && ktrk->fitStatus().usable()){
          if(debug_ > 0) std::cout << "RegrowLoopHelix: successful track refit" << std::endl;
          if(extend_)kkfit_.extendTrack(config_,*kkbf_, *tracker,*strawresponse, chcol, *calo_h, cc_H , *ktrk );
          if(ktrk->fitStatus().usable()){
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
            auto rgksp = art::Ptr<KalSeed>(KalSeedCollectionPID,rgkseedcol->size()-1,KalSeedCollectionGetter);
            // estimate the ST material transited by the fit and its extrapolation
            if(sttransit_){
              sttcol->push_back(sttransit_->STTransit(ktrk->fitTraj()));
              sttassns->addSingle(rgksp,art::Ptr<TrkMaterialTransit>(sttPID,sttcol->size()-1,sttGetter));
            }
            if(fillMCAssns_){
              // find the MC assns
              auto ksmca = *ksmca_H;
              auto ksmcai= ksmca.end();
              for(auto ksmci= ksmca.begin(); ksmci != ksmca.end(); ++ksmci){
                if(ksmci->first == kseedptr){
                  ksmcai = ksmci;
                  break;
                }
              }
              // test this is the right ptr
              if(ksmcai == ksmca.end())throw cet::exception("Reco")<<"mu2e::RegrowLoopHelix: can't find MC associated with KalSeed" << std::endl;
              if(copyKalSeedMCs_){
                // deep-copy the KalSeedMC
                rgksmcc->push_back(*ksmcai->second);
                auto KalSeedMCCollectionGetter = event.productGetter(KalSeedMCCollectionPID);
                auto mcseedp = art::Ptr<KalSeedMC>(KalSeedMCCollectionPID,rgksmcc->size()-1,KalSeedMCCollectionGetter);
                rgksmca->addSingle(rgksp,mcseedp);
              } else {
                // just reference the original KalSeedMC
                auto mcseedp = ksmcai->second;
                rgksmca->addSingle(rgksp,mcseedp);
                // add the original too
                rgksmca->addSingle(kseedptr,mcseedp);
              }
            }
            if(debug_ > 5)static_cast<const KinKal::PiecewiseTrajectory<KTRAJ>&>(ktrk->fitTraj()).print(std::cout,2);
            ktrkcol->push_back(ktrk.release());
          }
        } else if(debug_ > 0){
          std::cout << "RegrowLoopHelix: failed track refit, status " << ktrk->fitStatus() << std::endl;
          if(debug_ > 3)std::cout<< "original seed had " << kseed.hits().size() << " hits, NDOF " << kseed.nDOF()<< " fitcon " << kseed.fitConsistency() << " and status " << kseed.status() << std::endl;
        }
      }
    }
    // select events based on regrowing success
    bool accept(true);
    if(mustregrow_ == all)
      accept = ktrkcol->size() == kseedptrs.size();
    else if(mustregrow_ == any)
      accept = ktrkcol->size() > 0;
    // store output
    event.put(move(ktrkcol));
    event.put(move(rgkseedcol));
    if(fillMCAssns_)event.put(move(rgksmca));
    if(copyKalSeedMCs_)event.put(move(rgksmcc));
    if(sttransit_){
      event.put(move(sttcol));
      event.put(move(sttassns));
    }
    return accept;
  }

  void RegrowLoopHelix::endJob()
  {
    if(extrap_) extrap_->printSummary(moduleDescription().moduleLabel());
  }

}
DEFINE_ART_MODULE(mu2e::RegrowLoopHelix)
