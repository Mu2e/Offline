//
// Based on Offline/Mu2eKinKal/src/LoopHelixFit_module.cc. After the ordinary
// KinKal fits, retry eligible tracks with alternate left/right straw assignments.
//
// Original author D. Brown (LBNL) 11/18/20
//
// framework
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/Tuple.h"
// conditions
#include "Offline/BFieldGeom/inc/BFieldManager.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/TrackerConditions/inc/StrawResponse.hh"
#include "Offline/TrackerConditions/inc/TrackerStatus.hh"
// utilities
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/GeneralUtilities/inc/Angles.hh"
#include "Offline/GeneralUtilities/inc/OwningPointerCollection.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/TrkReco/inc/TrkUtilities.hh"
// data
#include "Offline/DataProducts/inc/Helicity.hh"
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/KalSeedAssns.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/TrkFitDirection.hh"
// KinKal
#include "KinKal/Fit/Config.hh"
#include "KinKal/Fit/Track.hh"
#include "KinKal/General/Parameters.hh"
#include "KinKal/General/Vectors.hh"
#include "KinKal/Geometry/ParticleTrajectoryIntersect.hh"
#include "KinKal/Trajectory/LoopHelix.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/Trajectory/PiecewiseClosestApproach.hh"
// Mu2eKinKal
#include "Offline/Mu2eKinKal/inc/KKBField.hh"
#include "Offline/Mu2eKinKal/inc/KKCaloHit.hh"
#include "Offline/Mu2eKinKal/inc/KKConstantBField.hh"
#include "Offline/Mu2eKinKal/inc/KKExtrap.hh"
#include "Offline/Mu2eKinKal/inc/KKSTTransit.hh"
#include "Offline/RecoDataProducts/inc/TrkMaterialTransit.hh"
#include "Offline/Mu2eKinKal/inc/KKFit.hh"
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include "Offline/Mu2eKinKal/inc/KKFitUtilities.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHit.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHitCluster.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawXing.hh"
#include "Offline/Mu2eKinKal/inc/KKTrack.hh"
// C++
#include "Offline/Mu2eKinKal/inc/DriftAmbiguityAnchors.hh"
#include <algorithm>
#include <any>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <memory>
#include <set>
#include <string>
#include <vector>

//
namespace mu2e {

  using KTRAJ = KinKal::LoopHelix;
  using PTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
  using KKTRK = KKTrack<KTRAJ>;
  using KKTRKCOL = OwningPointerCollection<KKTRK>;
  using KKSTRAWHIT = KKStrawHit<KTRAJ>;
  using KKSTRAWHITPTR = std::shared_ptr<KKSTRAWHIT>;
  using KKSTRAWHITCOL = std::vector<KKSTRAWHITPTR>;
  using KKSTRAWXING = KKStrawXing<KTRAJ>;
  using KKSTRAWXINGPTR = std::shared_ptr<KKSTRAWXING>;
  using KKSTRAWXINGCOL = std::vector<KKSTRAWXINGPTR>;
  using KKSTXING = KKShellXing<KTRAJ, KinKal::Annulus>;
  using KKSTXINGPTR = std::shared_ptr<KKSTXING>;
  using KKSTXINGCOL = std::vector<KKSTXINGPTR>;
  using KKCALOHIT = KKCaloHit<KTRAJ>;
  using KKCALOHITPTR = std::shared_ptr<KKCALOHIT>;
  using KKCALOHITCOL = std::vector<KKCALOHITPTR>;
  using PARAMHIT = KinKal::ParameterHit<KTRAJ>;
  using PARAMHITPTR = std::shared_ptr<PARAMHIT>;
  using PARAMHITCOL = std::vector<PARAMHITPTR>;
  using KKFIT = KKFit<KTRAJ>;
  using KinKal::DMAT;
  using KinKal::DVEC;
  using KinKal::TimeDir;
  using KinKal::VEC3;
  using MatEnv::DetMaterial;
  using HPtr = art::Ptr<HelixSeed>;
  using CCPtr = art::Ptr<CaloCluster>;
  using CCHandle = art::Handle<CaloClusterCollection>;
  using StrawHitIndexCollection = std::vector<StrawHitIndex>;

  using KKConfig = Mu2eKinKal::KinKalConfig;
  using Mu2eKinKal::KKFinalConfig;
  using KKFitConfig = Mu2eKinKal::KKFitConfig;
  using KKModuleConfig = Mu2eKinKal::KKModuleConfig;

  using MEAS = KinKal::Hit<KTRAJ>;
  using MEASPTR = std::shared_ptr<MEAS>;
  using MEASCOL = std::vector<MEASPTR>;
  using EXING = KinKal::ElementXing<KTRAJ>;
  using EXINGPTR = std::shared_ptr<EXING>;
  using EXINGCOL = std::vector<EXINGPTR>;

  using Name = fhicl::Name;
  using Comment = fhicl::Comment;

  // extend the generic module configuration as needed
  struct StructuralLRBranchKKLHModuleConfig : KKModuleConfig {
    fhicl::Sequence<art::InputTag> seedCollections{
        Name("HelixSeedCollections"), Comment("Seed fit collections to be processed ")};
    fhicl::OptionalAtom<double> fixedBField{Name("ConstantBField"),
                                            Comment("Constant BField value")};
  };

  struct StructuralLRBranchHelixMaskConfig {
    fhicl::OptionalAtom<float> minHelixP{
        Name("MinHelixMom"), Comment("Minimum Momentum of a helix for a track to be fit.")};
  };

  struct DriftAmbiguityLoopHelixFitConfig {
    fhicl::Table<StructuralLRBranchKKLHModuleConfig> modSettings{Name("ModuleSettings")};
    fhicl::Table<KKFitConfig> kkfitSettings{Name("KKFitSettings")};
    fhicl::Table<KKConfig> fitSettings{Name("FitSettings")};
    fhicl::Table<KKConfig> extSettings{Name("ExtensionSettings")};
    fhicl::OptionalTable<KKFinalConfig> finalSettings{Name("FinalSettings")};
    fhicl::OptionalTable<KKExtrapConfig> extrapSettings{Name("ExtrapolationSettings")};
    fhicl::OptionalTable<KKSTTransitConfig> stTransitSettings{
        Name("STTransitSettings"), Comment("Save the stopping-target material crossed by each fit. Requires upstream extrapolation.")};
    // LoopHelix module specific config
    fhicl::OptionalAtom<double> slopeSigThreshold{
        Name("SlopeSigThreshold"),
        Comment("Input helix seed slope significance threshold to assume the direction")};
    fhicl::OptionalAtom<std::string> fitDirection{
        Name("FitDirection"),
        Comment("Particle direction to fit, either \"upstream\" or \"downstream\"")};
    fhicl::Atom<bool> pdgCharge{Name("UsePDGCharge"),
                                Comment("Use particle charge from fitParticle")};
    fhicl::OptionalTable<StructuralLRBranchHelixMaskConfig> HelixMask{
        Name("HelixMask"), Comment("Selections applied to input helices")};
    fhicl::Atom<bool> rebuildEnabled{Name("BranchEnabled"), false};
    fhicl::Atom<unsigned> rebuildMinActive{Name("BranchMinActive"), 5};
    fhicl::Atom<unsigned> rebuildTargetActive{Name("BranchTargetActive"), 10};
    fhicl::Atom<unsigned> rebuildMinStored{Name("BranchMinStored"), 10};
    fhicl::Atom<unsigned> rebuildMaxAttempts{Name("BranchMaxFitsPerEvent"), 4};
    fhicl::Atom<double> minAnchorDeltaZ{
        Name("BranchMinAnchorDeltaZ"),
        Comment("Minimum z separation of the two drift-side anchors (mm)"), 100};
    fhicl::Atom<double> fieldSampleMaxRadius{
        Name("FieldSampleMaxRadius"),
        Comment("Maximum radius for sampling the seed magnetic field (mm)"), 700};
    fhicl::Atom<double> maxDirectionMismatch{
        Name("MaxDirectionMismatch"),
        Comment("Maximum allowed 1 - abs(dot product) between seed directions"), 0.01};
    fhicl::Atom<unsigned> fieldRangeSamples{
        Name("FieldRangeSamples"),
        Comment("Number of trajectory positions checked against the field map"), 100};
    fhicl::OptionalTable<KKConfig> branchFitSettings{Name("BranchFitSettings")};
    fhicl::Atom<std::string> rebuildDiagnosticFile{Name("BranchDiagnosticFile"), ""};
  };

  class DriftAmbiguityLoopHelixFit : public art::EDProducer {

  public:
    using Parameters = art::EDProducer::Table<DriftAmbiguityLoopHelixFitConfig>;
    explicit DriftAmbiguityLoopHelixFit(const Parameters& settings);
    void beginRun(art::Run& run) override;
    void produce(art::Event& event) override;
    void endJob() override;

  private:
    TrkFitFlag fitflag_;
    unsigned activeCount(KKTRK const& track) const;
    bool rebuildEligible(KKTRK const& track) const;
    std::unique_ptr<KKTRK> rebuildTrack(art::Event const& event, HelixSeed const& hseed,
                                        KKTRK const& source, size_t sourceIndex,
                                        driftAmbiguity::Pair const& anchors, unsigned branch);
    bool rebuildEnabled_;
    unsigned rebuildMinActive_, rebuildTargetActive_, rebuildMinStored_, rebuildMaxAttempts_;
    double minAnchorDeltaZ_;
    double fieldSampleMaxRadius_;
    double maxDirectionMismatch_;
    unsigned fieldRangeSamples_;
    std::ofstream rebuildDiagnostic_;
    unsigned long long rebuildAttempts_ = 0, rebuildCreated_ = 0, rebuildAppended_ = 0;
    // parameter-specific functions that need to be overridden in subclasses
    KTRAJ makeSeedTraj(HelixSeed const& hseed, TimeRange const& trange, VEC3 const& bnom,
                       int charge) const;
    bool goodFit(KKTRK const& ktrk, KTRAJ const& seed) const;
    bool goodHelix(HelixSeed const& hseed) const;
    std::vector<TrkFitDirection::FitDirection> chooseHelixDir(HelixSeed const& hseed) const;
    std::unique_ptr<KKTRK> fitTrack(art::Event& event, HelixSeed const& hseed,
                                    const TrkFitDirection fdir, const PDGCode::type fitpart);
    void print_track_info(const KalSeed& kkseed, const KKTRK& ktrk) const;

    // data payload
    std::vector<art::ProductToken<HelixSeedCollection>> hseedCols_;
    art::ProductToken<ComboHitCollection> chcol_T_;
    art::ProductToken<CaloClusterCollection> cccol_T_;
    TrkFitFlag goodseed_;
    bool saveall_;
    ProditionsHandle<StrawResponse> strawResponse_h_;
    ProditionsHandle<TrackerStatus> trackerStatus_h_;
    ProditionsHandle<Tracker> alignedTracker_h_;
    int print_;
    PDGCode::type fpart_;
    double slopeSigThreshold_; // helix slope significance threshold to assume the direction
    bool useHelixSlope_;       // use the helix slope estimate to decide the fit direction
    TrkFitDirection fdir_;
    bool usePDGCharge_; // use the pdg particle charge: otherwise use the helicity and direction to
                        // determine the charge
    KKFIT kkfit_;       // fit helper
    DMAT seedcov_;      // seed covariance matrix
    double mass_;       // particle mass
    int PDGcharge_;     // PDG particle charge
    std::unique_ptr<KinKal::BFieldMap> kkbf_;
    Config config_;   // initial fit configuration object
    Config exconfig_; // extension configuration object
    Config branchconfig_, branchReleaseConfig_;
    Config fconfig_;                   // final final configuration object
    std::unique_ptr<KKSTTransit> sttransit_;
    std::unique_ptr<KKExtrap> extrap_; // extrapolation helper
    bool fixedfield_; // special case usage for seed fits, if no BField corrections are needed
    // Helix Mask params
    float minHelixP_ = -1.;
    int nSeen_ = 0;
    int nFit_ = 0;
    int nSkipped_ = 0;
    int nAmbiguous_ = 0;
    int nDownstream_ = 0;
    int nUpstream_ = 0;
  };

  DriftAmbiguityLoopHelixFit::DriftAmbiguityLoopHelixFit(const Parameters& settings) :
      art::EDProducer{settings}, fitflag_(TrkFitFlag::KKLoopHelix),
      rebuildEnabled_(settings().rebuildEnabled()),
      rebuildMinActive_(settings().rebuildMinActive()),
      rebuildTargetActive_(settings().rebuildTargetActive()),
      rebuildMinStored_(settings().rebuildMinStored()),
      rebuildMaxAttempts_(settings().rebuildMaxAttempts()),
      minAnchorDeltaZ_(settings().minAnchorDeltaZ()),
      fieldSampleMaxRadius_(settings().fieldSampleMaxRadius()),
      maxDirectionMismatch_(settings().maxDirectionMismatch()),
      fieldRangeSamples_(settings().fieldRangeSamples()),
      chcol_T_(consumes<ComboHitCollection>(settings().modSettings().comboHitCollection())),
      cccol_T_(mayConsume<CaloClusterCollection>(settings().modSettings().caloClusterCollection())),
      goodseed_(settings().modSettings().seedFlags()), saveall_(settings().modSettings().saveAll()),
      print_(settings().modSettings().printLevel()),
      fpart_(static_cast<PDGCode::type>(settings().modSettings().fitParticle())),
      useHelixSlope_(settings().slopeSigThreshold(slopeSigThreshold_)),
      usePDGCharge_(settings().pdgCharge()), kkfit_(settings().kkfitSettings()),
      config_(Mu2eKinKal::makeConfig(settings().fitSettings())),
      exconfig_(Mu2eKinKal::makeConfig(settings().extSettings())), fixedfield_(false) {
    // Configure the optional drift-side fit and its hit-selection limits.
    if (!std::isfinite(minAnchorDeltaZ_) || minAnchorDeltaZ_ < 0 ||
        !std::isfinite(fieldSampleMaxRadius_) || fieldSampleMaxRadius_ <= 0 ||
        !(maxDirectionMismatch_ >= 0 && maxDirectionMismatch_ <= 1) || fieldRangeSamples_ < 2)
      throw cet::exception("RECO")
          << "Invalid drift anchor, seed direction or field sampling settings";
    if (rebuildMinActive_ >= rebuildTargetActive_ || rebuildMinStored_ < rebuildTargetActive_)
      throw cet::exception("RECO") << "Invalid fit-rebuild active/stored limits";
    if (rebuildMaxAttempts_ > 4 || rebuildMaxAttempts_ == 0)
      throw cet::exception("RECO") << "BranchMaxFitsPerEvent must be1..4";
    if (rebuildEnabled_) {
      if (!settings().branchFitSettings())
        throw cet::exception("RECO")
            << "Enabled LR branches require explicit classical BranchFitSettings";
      branchconfig_ = Mu2eKinKal::makeConfig(*settings().branchFitSettings());
      if (branchconfig_.schedule().empty())
        throw cet::exception("RECO") << "Empty classical branch schedule";
      for (auto const& mi : branchconfig_.schedule()) {
        if (mi.findUpdater<DriftANNSHU>() || mi.findUpdater<BkgANNSHU>() ||
            mi.findUpdater<Chi2SHU>() || mi.findUpdater<PanelDiagSHU>())
          throw cet::exception("RECO") << "BranchFitSettings permits classical CAD/material only; "
                                          "existing BkgANN is restored unchanged at finalization";
        if (!mi.findUpdater<CADSHU>())
          throw cet::exception("RECO") << "Classical branch stage requires CADSHU";
      }
      branchReleaseConfig_ = branchconfig_;
      branchReleaseConfig_.schedule_.clear();
      auto const& last = branchconfig_.schedule().back();
      KinKal::MetaIterConfig release(0.0);
      release.setHitRefPiece(last.hitRefPiece());
      release.setXingRefPiece(last.xingRefPiece());
      release.setMaxPieceIter(last.maxPieceIter());
      if (auto updater = last.findUpdater<StrawXingUpdater>())
        release.addUpdater(std::any(*updater));
      BkgANNSHU const* bkg = nullptr;
      for (auto const* cfg : {&config_, &exconfig_})
        for (auto const& mi : cfg->schedule())
          if (auto p = mi.findUpdater<BkgANNSHU>())
            bkg = p;
      if (!bkg)
        throw cet::exception("RECO")
            << "Enabled LR branch requires the existing native BkgANN updater";
      release.addUpdater(std::any(*bkg));
      branchReleaseConfig_.schedule_.push_back(release);
    }
    const auto diag = settings().rebuildDiagnosticFile();
    if (!diag.empty()) {
      rebuildDiagnostic_.open(diag);
      if (!rebuildDiagnostic_)
        throw cet::exception("RECO") << "Cannot open fit-rebuild diagnostic " << diag;
      rebuildDiagnostic_ << "module_label,run,subrun,event,source_fit_index,branch,anchor0,anchor1,"
                            "sign0,sign1,source_stored,source_active,branch_stored,branch_active,"
                            "source_material,branch_material,stage\n";
    }
    // Resume the stock LoopHelixFit setup for directions, covariance, and event products.
    std::string fdir;
    if (settings().fitDirection(fdir))
      fdir_ = fdir;
    // collection handling
    for (const auto& hseedtag : settings().modSettings().seedCollections()) {
      hseedCols_.emplace_back(consumes<HelixSeedCollection>(hseedtag));
    }
    produces<KKTRKCOL>();
    produces<KalSeedCollection>();
    produces<KalHelixAssns>();
    if (settings().stTransitSettings()) {
      sttransit_ = make_unique<KKSTTransit>(*settings().stTransitSettings());
      produces<TrkMaterialTransitCollection>();
      produces<KalMaterialTransitAssns>();
    }
    // build the initial seed covariance
    auto const& seederrors = settings().modSettings().seederrors();
    if (seederrors.size() != KinKal::NParams())
      throw cet::exception("RECO") << "mu2e::HelixFit:Seed error configuration error" << endl;
    for (size_t ipar = 0; ipar < seederrors.size(); ++ipar) {
      seedcov_[ipar][ipar] = seederrors[ipar] * seederrors[ipar];
    }
    if (print_ > 0)
      std::cout << "Fit " << config_ << "Extension " << exconfig_;
    double bz(0.0);
    if (settings().modSettings().fixedBField(bz)) {
      fixedfield_ = true;
      kkbf_ = std::move(std::make_unique<KKConstantBField>(VEC3(0.0, 0.0, bz)));
    }
    // setup extrapolation
    if (settings().extrapSettings())
      extrap_ = make_unique<KKExtrap>(*settings().extrapSettings());
    // extrapolation runs under the extension config when there is one
    if (extrap_)
      extrap_->checkConfig(exconfig_.schedule().size() > 0 ? exconfig_ : config_);
    if (sttransit_ && !(extrap_ && extrap_->upstream()))
      throw cet::exception("CONFIG") << "DriftAmbiguityLoopHelixFit: STTransitSettings requires upstream extrapolation";

    // setup optional fit finalization; this just updates the internals, not the fit result itself
    if (settings().finalSettings()) {
      if (exconfig_.schedule_.size() > 0)
        fconfig_ = exconfig_;
      else
        fconfig_ = config_;
      fconfig_.schedule_.clear();
      fconfig_.schedule_.push_back(KinKal::MetaIterConfig()); // 1 stage, 0 temperature
      fconfig_.convdchisq_ = settings().finalSettings()->convdchisq();
      fconfig_.maxniter_ = settings().finalSettings()->maxniter();
    }
    if (settings().HelixMask()) {
      if (settings().HelixMask()->minHelixP()) {
        minHelixP_ = settings().HelixMask()->minHelixP().value();
      }
    }
  }

  // beginRun, chooseHelixDir, and fitTrack follow the stock first-pass fit.
  void DriftAmbiguityLoopHelixFit::beginRun(art::Run& run) {
    // setup things that rely on data related to beginRun
    auto const& ptable = GlobalConstantsHandle<ParticleDataList>();
    mass_ = ptable->particle(fpart_).mass();
    PDGcharge_ = static_cast<int>(ptable->particle(fpart_).charge());
    // create KKBField
    if (!fixedfield_) {
      GeomHandle<BFieldManager> bfmgr;
      GeomHandle<DetectorSystem> det;
      kkbf_ = std::move(std::make_unique<KKBField>(*bfmgr, *det));
    }
    if (print_ > 0)
      kkbf_->print(std::cout);
    if (sttransit_)
      sttransit_->beginRun();

    // Print the fit direction configuration
    if (print_ > 0)
      printf("[DriftAmbiguityLoopHelixFit::%s::%s] Fit dz/dt direction = %.0f, PDG = %i, use helix "
             "slope = %o with threshold %.1f\n",
             __func__, moduleDescription().moduleLabel().c_str(), fdir_.dzdt(), (int)fpart_,
             useHelixSlope_, (useHelixSlope_) ? slopeSigThreshold_ : -1.f);
  }

  std::vector<TrkFitDirection::FitDirection>
  DriftAmbiguityLoopHelixFit::chooseHelixDir(HelixSeed const& hseed) const {
    std::vector<TrkFitDirection::FitDirection> fitdirs{};
    if (goodHelix(hseed)) {
      if (fdir_ == TrkFitDirection::FitDirection::unknown)
        fitdirs = {TrkFitDirection::FitDirection::downstream,
                   TrkFitDirection::FitDirection::upstream};
      else
        fitdirs = {fdir_.fitDirection()};
      // if using the helix slope to decide the fit direction, check its significance, and refine the
      // list as needed
      if (useHelixSlope_) {
        auto predicted_dir = hseed.recoDir().predictDirection(slopeSigThreshold_);
        if (predicted_dir != TrkFitDirection::FitDirection::unknown) {
          if (std::find(fitdirs.begin(), fitdirs.end(), predicted_dir) != fitdirs.end())
            fitdirs = {predicted_dir};
          else
            fitdirs.clear();
        }
      }
    }
    return fitdirs;
  }

  std::unique_ptr<KKTRK> DriftAmbiguityLoopHelixFit::fitTrack(art::Event& event,
                                                              HelixSeed const& hseed,
                                                              const TrkFitDirection fdir,
                                                              PDGCode::type fitpart) {
    // check the input
    if (fdir.fitDirection() != TrkFitDirection::FitDirection::downstream &&
        fdir.fitDirection() != TrkFitDirection::FitDirection::upstream)
      throw cet::exception("RECO")
          << "mu2e::DriftAmbiguityLoopHelixFit: Unknown helix propagation direction "
          << fdir.name();
    // geom
    GeomHandle<Calorimeter> calo_h;
    // find current proditions
    auto const& strawresponse = strawResponse_h_.getPtr(event.id());
    auto const& tracker = alignedTracker_h_.getPtr(event.id()).get();
    // find input hits
    auto ch_H = event.getValidHandle<ComboHitCollection>(chcol_T_);
    auto cc_H = event.getHandle<CaloClusterCollection>(cccol_T_);
    auto const& chcol = *ch_H;
    // empty collections
    static MEASCOL nohits;    // empty
    static EXINGCOL noexings; // empty

    // Initialize helix-specific information
    auto const& helix = hseed.helix();
    auto zcent = Mu2eKinKal::zMid(hseed.hits());
    // take the magnetic field at the helix center as nominal
    VEC3 center(helix.centerx(), helix.centery(), zcent);
    if (center.Rho() > fieldSampleMaxRadius_)
      center = VEC3(fieldSampleMaxRadius_ * cos(center.Phi()),
                    fieldSampleMaxRadius_ * sin(center.Phi()), center.Z());
    auto bnom = kkbf_->fieldVect(center);
    // compute the charge from the helicity, fit direction, and BField direction
    double bz = bnom.Z();
    const int charge =
        static_cast<int>(copysign(PDGcharge_, (-1) * helix.helicity().value() * bz * fdir.dzdt()));
    // test consistency.  Modify this later when the HelixSeed knows which direction it's going TODO
    if (charge * PDGcharge_ < 0) {
      if (usePDGCharge_)
        throw cet::exception("RECO") << "mu2e::HelixFit: inconsistent charge" << endl;
      fitpart = static_cast<PDGCode::type>(-1 * fitpart); // reverse sign
    }
    // time range of the hits
    auto trange = Mu2eKinKal::timeBounds(hseed.hits());
    // Begin constructing the track fit
    // construct the seed trajectory
    KTRAJ seedtraj = makeSeedTraj(hseed, trange, bnom, charge);
    // wrap the seed traj in a Piecewise traj: needed to satisfy PTOCA interface
    PTRAJ pseedtraj(seedtraj);
    // first, we need to unwind the combohits.  We use this also to find the time range
    StrawHitIndexCollection strawHitIdxs;
    auto chcolptr = hseed.hits().fillStrawHitIndices(strawHitIdxs, StrawIdMask::uniquestraw);
    if (chcolptr != &chcol)
      throw cet::exception("RECO")
          << "mu2e::KKHelixFit: inconsistent ComboHitCollection" << std::endl;
    // next, build straw hits and materials from these
    KKSTRAWHITCOL strawhits;
    strawhits.reserve(strawHitIdxs.size());
    KKSTRAWXINGCOL strawxings;
    strawxings.reserve(strawHitIdxs.size());
    if (!kkfit_.makeStrawHits(*tracker, *strawresponse, *kkbf_, pseedtraj, chcol, strawHitIdxs,
                              strawhits, strawxings)) {
      if (print_ > 0)
        printf("[DriftAmbiguityLoopHelixFit::%s] Failed to create a track\n", __func__);
      return nullptr;
    }
    // optionally (and if present) add the CaloCluster as a constraint
    // verify the cluster looks physically reasonable before adding it TODO!  Or, let the KKCaloHit
    // updater do it TODO
    KKCALOHITCOL calohits;
    if (kkfit_.useCalo() && hseed.caloCluster().isNonnull()) {
      kkfit_.makeCaloHit(hseed.caloCluster(), *calo_h, pseedtraj, calohits);
    }
    PARAMHITCOL paramhits;
    // set the seed range given the hits and xings
    seedtraj.range() = kkfit_.range(strawhits, calohits, strawxings);
    // create and fit the track
    auto ktrk = make_unique<KKTRK>(config_, *kkbf_, seedtraj, fitpart, kkfit_.strawHitClusterer(),
                                   strawhits, strawxings, calohits, paramhits);
    if (!ktrk) // check that the track exists
      throw cet::exception("RECO")
          << "mu2e::DriftAmbiguityLoopHelixFit: Track fit was performed but no track is found\n";

    auto goodfit = goodFit(*ktrk, seedtraj);
    if (print_ > 0)
      printf("[DriftAmbiguityLoopHelixFit::%s] Before extending the fit: goodFit = %o, fitcon = "
             "%.4f, nHits = %2lu, %lu calo-hits\n",
             __func__, goodfit, ktrk->fitStatus().chisq_.probability(), ktrk->strawHits().size(),
             ktrk->caloHits().size());
    // if we have an extension schedule, extend.
    if (goodfit && exconfig_.schedule().size() > 0) {
      kkfit_.extendTrack(exconfig_, *kkbf_, *tracker, *strawresponse, chcol, *calo_h, cc_H, *ktrk);
      goodfit = goodFit(*ktrk, seedtraj);
      // if finalizing, apply that now.
      if (goodfit && fconfig_.schedule().size() > 0) {
        ktrk->extend(fconfig_, nohits, noexings);
        goodfit = goodFit(*ktrk, seedtraj);
      }
    }
    if (print_ > 0)
      printf("[DriftAmbiguityLoopHelixFit::%s] After extending the fit : goodFit = %o, fitcon = "
             "%.4f, nHits = %2lu, %lu calo-hits\n",
             __func__, goodfit, ktrk->fitStatus().chisq_.probability(), ktrk->strawHits().size(),
             ktrk->caloHits().size());
    // a fit that failed before its trajectory was built has nothing to save
    if (!ktrk->hasTraj() || ((!goodfit) && (!saveall_)))
      ktrk.reset();
    return ktrk;
  }

  void DriftAmbiguityLoopHelixFit::produce(art::Event& event) {
    // calo geom
    GeomHandle<Calorimeter> calo_h;
    GeomHandle<mu2e::Tracker> nominalTracker_h;
    auto const& trackerstatus = trackerStatus_h_.getPtr(event.id()).get();
    // create output
    unique_ptr<KKTRKCOL> ktrkcol(new KKTRKCOL);
    unique_ptr<KalSeedCollection> kkseedcol(new KalSeedCollection);
    unique_ptr<KalHelixAssns> kkseedassns(new KalHelixAssns());
    auto KalSeedCollectionPID = event.getProductID<KalSeedCollection>();
    auto KalSeedCollectionGetter = event.productGetter(KalSeedCollectionPID);

    // find the helix seed collections
    struct RebuildRequest {
      KKTRK const* source;
      HPtr parent;
      TrkFitFlag flags;
      TrkFitDirection::FitDirection direction;
      size_t sourceIndex;
    };

    std::vector<RebuildRequest> rebuildRequests;
    // Use the seed loop from LoopHelixFit::produce for the first pass.
    unsigned nseed(0);
    for (auto const& hseedtag : hseedCols_) {
      auto const& hseedcol_h = event.getValidHandle<HelixSeedCollection>(hseedtag);
      auto const& hseedcol = *hseedcol_h;
      nseed += hseedcol.size();
      // loop over the seeds
      for (size_t iseed = 0; iseed < hseedcol.size(); ++iseed) {
        ++nSeen_;
        auto const& hseed = hseedcol[iseed];
        // determine the fit direction hypotheses + check whether helix momentum is over the minimum
        // momentum threshold (if set)
        auto helix_dirs = chooseHelixDir(hseed);
        if (helix_dirs.empty()) {
          ++nSkipped_;
          continue; // bad helix, no fits to perform
        }
        ++nFit_;
        const unsigned dirs_size = helix_dirs.size();
        const bool undefined_dir =
            dirs_size > 1; // fitting multiple hypotheses to determine the best fit
        if (undefined_dir)
          ++nAmbiguous_;
        // fit each track hypothesis
        for (auto helix_dir : helix_dirs) {
          auto ktrk = fitTrack(event, hseed, TrkFitDirection(helix_dir), fpart_);
          if (!ktrk)
            continue; // ensure that the track exists
          // extrapolate as required
          if (extrap_)
            extrap_->extrapolate(*ktrk);
          if (print_ > 1)
            ktrk->printFit(std::cout, print_ - 1);
          // save the fit result
          auto hptr = HPtr(hseedcol_h, iseed);
          TrkFitFlag fitflag(hptr->status());
          fitflag.merge(fitflag_);
          if (undefined_dir)
            fitflag.merge(TrkFitFlag::AmbFitDir);
          // sample the fit as requested
          kkfit_.sampleFit(*ktrk);
          // convert to seed output format
          auto kkseed =
              kkfit_.createSeed(*ktrk, fitflag, *calo_h, *nominalTracker_h, *trackerstatus);
          if (print_ > 0)
            print_track_info(kkseed, *ktrk);
          kkseedcol->push_back(kkseed);
          // fill assns with the helix seed
          auto kseedptr = art::Ptr<KalSeed>(KalSeedCollectionPID, kkseedcol->size() - 1,
                                            KalSeedCollectionGetter);
          kkseedassns->addSingle(kseedptr, hptr);
          // Queue the retry while saving the stock fit. ktrkcol owns the source
          // until all seeds have been processed and the retry loop runs.
          if (rebuildEnabled_ && rebuildEligible(*ktrk))
            rebuildRequests.push_back(
                {ktrk.get(), hptr, fitflag, helix_dir, kkseedcol->size() - 1});
          // save (unpersistable) KKTrk in the event
          ktrkcol->push_back(ktrk.release());
          // increment the counts
          if (helix_dir == TrkFitDirection::FitDirection::downstream)
            ++nDownstream_;
          if (helix_dir == TrkFitDirection::FitDirection::upstream)
            ++nUpstream_;
        } // end track fit result loop
      } // end helix seed loop
    } // end helix colllection loop

    // Drift-side retries start here. Try fits below the active-hit target first,
    // starting with the most active hits.
    // Fits already at target can use remaining attempts. Successful retries are appended.
    std::stable_sort(rebuildRequests.begin(), rebuildRequests.end(),
                     [&](auto const& a, auto const& b) {
                       auto aa = activeCount(*a.source), ba = activeCount(*b.source);
                       bool ar = aa < rebuildTargetActive_, br = ba < rebuildTargetActive_;
                       if (ar != br) {
                         return ar;
                       }
                       if (aa != ba) {
                         return aa > ba;
                       }
                       if (a.source->strawHits().size() != b.source->strawHits().size())
                         return a.source->strawHits().size() > b.source->strawHits().size();
                       return a.sourceIndex < b.sourceIndex;
                     });
    // The retry budget is shared by all seeds in this event for this module.
    // A failed left/right assignment still spends one fit attempt.
    unsigned attempts = 0;
    for (auto const& request : rebuildRequests) {
      auto anchors = driftAmbiguity::choose(*request.source, minAnchorDeltaZ_);
      if (!anchors)
        continue;
      for (unsigned branch = 0; branch < 4 && attempts < rebuildMaxAttempts_; ++branch) {
        ++attempts;
        auto rebuilt = rebuildTrack(event, *request.parent, *request.source, request.sourceIndex,
                                    *anchors, branch);
        if (!rebuilt)
          continue;
        if (extrap_)
          extrap_->extrapolate(*rebuilt);
        kkfit_.sampleFit(*rebuilt);
        auto seed =
            kkfit_.createSeed(*rebuilt, request.flags, *calo_h, *nominalTracker_h, *trackerstatus);
        kkseedcol->push_back(std::move(seed));
        auto ptr =
            art::Ptr<KalSeed>(KalSeedCollectionPID, kkseedcol->size() - 1, KalSeedCollectionGetter);
        kkseedassns->addSingle(ptr, request.parent);
        ktrkcol->push_back(rebuilt.release());
        if (request.direction == TrkFitDirection::FitDirection::downstream)
          ++nDownstream_;
        if (request.direction == TrkFitDirection::FitDirection::upstream)
          ++nUpstream_;
        ++rebuildAppended_;
      }
      if (attempts >= rebuildMaxAttempts_)
        break;
    }

    // Resume stock output of tracks, KalSeeds, and their parent HelixSeed associations.
    if (print_ > 0)
      std::cout << "Fitted " << ktrkcol->size() << " tracks from " << nseed << " Seeds"
                << std::endl;
    // Fits and KalSeeds are appended together, including drift-ambiguity retries.
    if (sttransit_) {
      auto transits = make_unique<TrkMaterialTransitCollection>();
      auto assns = make_unique<KalMaterialTransitAssns>();
      auto transitPID = event.getProductID<TrkMaterialTransitCollection>();
      auto transitGetter = event.productGetter(transitPID);
      for (auto const* track : *ktrkcol) {
        auto index = transits->size();
        transits->push_back(sttransit_->STTransit(track->fitTraj()));
        assns->addSingle(art::Ptr<KalSeed>(KalSeedCollectionPID, index, KalSeedCollectionGetter),
                         art::Ptr<TrkMaterialTransit>(transitPID, index, transitGetter));
      }
      event.put(move(transits));
      event.put(move(assns));
    }
    event.put(move(ktrkcol));
    event.put(move(kkseedcol));
    event.put(move(kkseedassns));
  }

  unsigned DriftAmbiguityLoopHelixFit::activeCount(KKTRK const& track) const {
    return std::count_if(track.strawHits().begin(), track.strawHits().end(),
                         [](auto const& hit) { return hit->active(); });
  }

  bool DriftAmbiguityLoopHelixFit::rebuildEligible(KKTRK const& track) const {
    if (!track.hasTraj() || !track.fitStatus().usable() ||
        track.strawHits().size() < rebuildMinStored_)
      return false;
    auto n = activeCount(track);
    return n >= rebuildMinActive_;
  }

  std::unique_ptr<KKTRK>
  DriftAmbiguityLoopHelixFit::rebuildTrack(art::Event const& event, HelixSeed const& hseed,
                                           KKTRK const& source, size_t sourceIndex,
                                           driftAmbiguity::Pair const& anchors, unsigned branch) {
    ++rebuildAttempts_;
    const unsigned anchorIDs[2] = {anchors.first.raw, anchors.second.raw};
    // A drift radius gives a distance from the wire. Each of the two anchors
    // has two possible sides; one bit per anchor labels the four assignments.
    const int signs[2] = {(branch & 1) ? 1 : -1, (branch & 2) ? 1 : -1};
    unsigned freshMaterial = 0;
    auto report = [&](char const* stage, unsigned stored = 0, unsigned active = 0) {
      if (rebuildDiagnostic_)
        rebuildDiagnostic_ << moduleDescription().moduleLabel() << ',' << event.run() << ','
                           << event.subRun() << ',' << event.event() << ',' << sourceIndex << ','
                           << branch << ',' << anchorIDs[0] << ',' << anchorIDs[1] << ','
                           << signs[0] << ',' << signs[1] << ',' << source.strawHits().size() << ','
                           << activeCount(source) << ',' << stored << ',' << active << ','
                           << source.strawXings().size() << ',' << freshMaterial << ',' << stage
                           << '\n';
    };
    auto const& tracker = alignedTracker_h_.getPtr(event.id()).get();
    auto const& response = strawResponse_h_.getPtr(event.id());
    GeomHandle<Calorimeter> calo;
    auto ch = event.getValidHandle<ComboHitCollection>(chcol_T_);
    StrawHitIndexCollection indices;
    auto parent = hseed.hits().fillStrawHitIndices(indices, StrawIdMask::uniquestraw);
    if (parent != ch.product())
      throw cet::exception("RECO") << "LR branch raw parent mismatch";
    for (auto const& hit : source.strawHits())
      indices.push_back(hit->strawHitIndex());
    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
    // Restart at the fitted parameters with the original seed covariance. Reusing the
    // fitted covariance would count the same straw measurements twice.
    auto const& fittraj = source.fitTraj();
    KTRAJ restart = fittraj.nearestPiece(fittraj.t0());
    restart.params() = KinKal::Parameters(restart.params().parameters(), seedcov_);
    restart.range() = fittraj.range();
    for (size_t i = 0; i < KinKal::NParams(); ++i)
      if (!std::isfinite(restart.params().parameters()[i])) {
        report("nonfinite_restart");
        return nullptr;
      }
    PTRAJ reference(restart);
    KKSTRAWHITCOL hits;
    KKSTRAWXINGCOL xings;
    if (!kkfit_.makeStrawHits(*tracker, *response, *kkbf_, reference, *ch, indices, hits, xings)) {
      report("initial_PCA_failed", hits.size());
      return nullptr;
    }
    // Retain the source's unhit-straw material population too. Rebuild PCA and
    // crossing objects; never borrow a source hit/material mutable pointer.
    if (kkfit_.correctMaterial()) {
      std::set<StrawId> materialIDs;
      for (auto const& xing : xings)
        materialIDs.insert(xing->strawId());
      for (auto const& old : source.strawXings())
        if (materialIDs.insert(old->strawId()).second) {
          auto const& straw = tracker->getStraw(old->strawId());
          auto axis = Mu2eKinKal::strawLine(straw, old->closestApproach().particleToca());
          KKFIT::PCA pca(reference, axis, old->closestApproach().hint(), old->precision());
          if (!pca.usable()) {
            report("material_PCA_failed", hits.size());
            return nullptr;
          }
          KKSTRAWHITPTR nohit;
          xings.push_back(std::make_shared<KKSTRAWXING>(
              nohit, static_cast<KKFIT::CA>(pca), old->strawMaterial(), straw, old->active()));
        }
    }
    freshMaterial = xings.size();
    unsigned fixed = 0;
    for (auto const& hit : hits)
      for (unsigned a = 0; a < 2; ++a)
        if (unsigned(hit->strawHitIndex()) == anchorIDs[a]) {
          if (!hit->hitState().usable()) {
            report("unusable_anchor", hits.size());
            return nullptr;
          }
          WireHitState state(signs[a] > 0 ? WireHitState::right : WireHitState::left,
                             StrawHitUpdaters::none, KKSHFlag("DriftDt:NullDriftVar:LongVal"));
          state.frozen_ = true;
          hit->setState(state);
          ++fixed;
        }
    if (fixed != 2) {
      report("missing_anchor", hits.size());
      return nullptr;
    }
    // Every measurement/material object is fresh and shares the native pointer
    // graph created by makeStrawHits. No KKTrack clone or template replacement.
    KKCALOHITCOL calohits;
    if (kkfit_.useCalo()) {
      std::set<CCPtr> clusters;
      for (auto const& hit : source.caloHits())
        if (hit->caloCluster().isNonnull())
          clusters.insert(hit->caloCluster());
      if (clusters.empty() && hseed.caloCluster().isNonnull())
        clusters.insert(hseed.caloCluster());
      for (auto const& cluster : clusters)
        kkfit_.makeCaloHit(cluster, *calo, reference, calohits);
    }
    PARAMHITCOL paramhits;
    restart.range() = kkfit_.range(hits, calohits, xings);
    auto rebuilt =
        std::make_unique<KKTRK>(branchconfig_, *kkbf_, restart, source.fitParticle(),
                                kkfit_.strawHitClusterer(), hits, xings, calohits, paramhits);
    ++rebuildCreated_;
    auto good = goodFit(*rebuilt, restart);
    static MEASCOL nohits;
    static EXINGCOL noexings;
    if (!good || !rebuilt->hasTraj()) {
      report("invalid_classical_branch", rebuilt->strawHits().size(), activeCount(*rebuilt));
      return nullptr;
    }
    for (unsigned a = 0; a < 2; ++a) {
      bool found = false;
      for (auto const& hit : rebuilt->strawHits())
        if (unsigned(hit->strawHitIndex()) == anchorIDs[a]) {
          auto const& s = hit->hitState();
          found = s.active() && s.driftConstraint() && s.lrSign() == signs[a] && s.frozen() &&
                  s.algo_ == StrawHitUpdaters::none;
        }
      if (!found) {
        report("anchor_protection_lost", rebuilt->strawHits().size(), activeCount(*rebuilt));
        return nullptr;
      }
    }
    // Release anchors before the unchanged native classifier; no CAD here, so
    // selected signs are not reset to Null by the trigger's coarse CAD schedule.
    for (auto const& hit : rebuilt->strawHits())
      for (unsigned a = 0; a < 2; ++a)
        if (unsigned(hit->strawHitIndex()) == anchorIDs[a]) {
          auto state = hit->hitState();
          state.frozen_ = false;
          hit->setState(state);
        }
    rebuilt->extend(branchReleaseConfig_, nohits, noexings);
    good = goodFit(*rebuilt, restart);
    if (good && fconfig_.schedule().size() > 0) {
      rebuilt->extend(fconfig_, nohits, noexings);
      good = goodFit(*rebuilt, restart);
    }
    auto active = activeCount(*rebuilt);
    if (!good || !rebuilt->hasTraj()) {
      report("invalid_final_branch", rebuilt->strawHits().size(), active);
      return nullptr;
    }
    if (active < rebuildTargetActive_) {
      report("below_target", rebuilt->strawHits().size(), active);
      return nullptr;
    }
    report("ready_before_extrapolation", rebuilt->strawHits().size(), active);
    return rebuilt;
  }

  // From makeSeedTraj through print_track_info, use the LoopHelixFit trajectory,
  // fit checks, and diagnostics. The direction and field-range checks are configurable.
  KTRAJ DriftAmbiguityLoopHelixFit::makeSeedTraj(HelixSeed const& hseed, TimeRange const& trange,
                                                 VEC3 const& bnom, int charge) const {
    auto const& helix = hseed.helix();
    DVEC pars;
    double psign = copysign(1.0, -charge * bnom.Z());
    pars[KTRAJ::rad_] = helix.radius() * psign;
    pars[KTRAJ::lam_] = helix.lambda();
    pars[KTRAJ::cx_] = helix.centerx();
    pars[KTRAJ::cy_] = helix.centery();
    pars[KTRAJ::phi0_] = helix.fz0() + psign * M_PI_2;
    pars[KTRAJ::t0_] = hseed.t0().t0();
    // create the initial trajectory
    KinKal::Parameters kkpars(pars, seedcov_);
    //  construct the seed trajectory (infinite initial time range)
    KTRAJ ktraj(kkpars, mass_, charge, bnom, trange);
    // test position and direction and z=0
    auto hdir = helix.direction(0.0);
    auto kdir = ktraj.direction(ktraj.t0());
    double dirdot = hdir.Dot(kdir);
    // the original helix doesn't have a time direction (geometric helix) so allow both
    // interpretations the tolerance in the test allows for a difference between global and local
    // parameters (B not along Z axis)
    if (1.0 - fabs(dirdot) > maxDirectionMismatch_)
      throw cet::exception("RECO")
          << "mu2e::DriftAmbiguityLoopHelixFit:Seed helix translation error, dirdot = " << dirdot
          << endl;
    return ktraj;
  }

  bool DriftAmbiguityLoopHelixFit::goodFit(KKTRK const& ktrk, KTRAJ const& seed) const {
    bool retval = ktrk.fitStatus().usable();
    if (retval) {
      // require physical consistency: fit can succeed but the result can have changed charge or
      // helicity. Test at the t0 segment
      auto t0 = ktrk.fitTraj().zTime(0.0, ktrk.fitTraj().range().mid());
      auto const& t0seg = ktrk.fitTraj().nearestPiece(t0);
      retval = t0seg.parameterSign() * seed.parameterSign() > 0 &&
               t0seg.helicity() * seed.helicity() > 0;
      // also check that the fit is inside the physical detector volume.  Test where the StrawHits are
      if (retval) {
        for (auto const& shptr : ktrk.strawHits()) {
          if (shptr->active() && !Mu2eKinKal::inDetector(ktrk.fitTraj().position3(shptr->time()))) {
            retval = false;
            break;
          }
        }
      }
    }
    // test that the trajectory is inside the DS
    if (retval) {
      double dt = ktrk.fitTraj().range().range() / (fieldRangeSamples_ - 1);
      for (unsigned it = 0; it < fieldRangeSamples_; ++it) {
        double ttest = ktrk.fitTraj().range().begin() + it * dt;
        auto tpos = ktrk.fitTraj().position3(ttest);
        if (!ktrk.bfield().inRange(tpos)) {
          retval = false;
          break;
        }
      }
    }
    return retval;
  }

  bool DriftAmbiguityLoopHelixFit::goodHelix(HelixSeed const& hseed) const {
    // check helicity.  The test on the charge and helicity
    if (!hseed.status().hasAllProperties(goodseed_))
      return false;
    // test helix
    auto const& helix = hseed.helix();
    if (helix.radius() == 0.0 || helix.lambda() == 0.0) {
      if (print_ > 0)
        printf(
            "DriftAmbiguityLoopHelixFit::%s::%s: Degenerate helix seed parameters, skipping helix\n",
            __func__, moduleDescription().moduleLabel().c_str());
      return false;
    }
    auto zcent = Mu2eKinKal::zMid(hseed.hits());
    // take the magnetic field at the helix center as nominal
    VEC3 center(helix.centerx(), helix.centery(), zcent);
    auto bnom = kkbf_->fieldVect(center);
    // convert momentum from mm to MeV
    const double bz = bnom.Z();
    constexpr double b_to_p = 0.3; // nominal MeV/c per mm per tesla used by the input helix mask
    if (std::fabs(helix.momentum() * bz * b_to_p) < minHelixP_) {
      if (print_ > 0)
        printf(
            "DriftAmbiguityLoopHelixFit::%s::%s: Helix does not pass minimum momentum threshold. \n",
            __func__, moduleDescription().moduleLabel().c_str());
      return false;
    }
    return true;
  }

  void DriftAmbiguityLoopHelixFit::print_track_info(const KalSeed& kkseed,
                                                    const KKTRK& ktrk) const {
    if (print_ > 0)
      printf(
          "[DriftAmbiguityLoopHelixFit::%s::%s] Create seed             : fitcon = %.4f, nHits = "
          "%2lu, seedActiveHits = %2u, %lu calo-hits\n",
          __func__, moduleDescription().moduleLabel().c_str(),
          ktrk.fitStatus().chisq_.probability(), ktrk.strawHits().size(), kkseed.nHits(),
          ktrk.caloHits().size());
    if (print_ >
        1) { // print the hit flags for the track and the KalSeed as well as the KalSegments
             // and intersections
      for (auto const& hit : ktrk.strawHits())
        printf("  [DriftAmbiguityLoopHelixFit::%s::%s] KKTRK straw flags: %s", __func__,
               moduleDescription().moduleLabel().c_str(), hit->hit().flag().hex().c_str());
      for (auto const& hit : kkseed.hits())
        printf("  [DriftAmbiguityLoopHelixFit::%s::%s] Seed straw flags : %s", __func__,
               moduleDescription().moduleLabel().c_str(), hit.flag().hex().c_str());
      printf("[DriftAmbiguityLoopHelixFit::%s::%s] KalSeed has %lu intersections\n", __func__,
             moduleDescription().moduleLabel().c_str(), kkseed.intersections().size());
      for (size_t ikinter = 0; ikinter < kkseed.intersections().size(); ++ikinter) {
        auto const& kinter = kkseed.intersections()[ikinter];
        printf("[DriftAmbiguityLoopHelixFit::%s::%s]   Seed %10s intersection: t0 = %6.1f, t0Err = "
               "%6.4f, mom = %6.2f, momErr = %6.4f\n",
               __func__, moduleDescription().moduleLabel().c_str(),
               kinter.surfaceId().name().c_str(), kinter.time(),
               std::sqrt(kinter.loopHelix().paramVar(KinKal::LoopHelix::t0_)), kinter.mom(),
               kinter.momerr());
      }
      printf("[DriftAmbiguityLoopHelixFit::%s::%s] KalSeed has %lu segments\n", __func__,
             moduleDescription().moduleLabel().c_str(), kkseed.segments().size());
      for (size_t ikseg = 0; ikseg < kkseed.segments().size(); ++ikseg) {
        auto const& kseg = kkseed.segments()[ikseg];
        printf(
            "[DriftAmbiguityLoopHelixFit::%s::%s]   Seed segment %lu: tmin = %6.1f, terr = %6.4f, "
            "mom = %6.2f, momErr = %6.4f\n",
            __func__, moduleDescription().moduleLabel().c_str(), ikseg, kseg.tmin(),
            std::sqrt(kseg.loopHelix().paramVar(KinKal::LoopHelix::t0_)), kseg.mom(),
            kseg.momerr());
      }
    }
  }

  void DriftAmbiguityLoopHelixFit::endJob() {
    if (rebuildEnabled_)
      std::cout << "[DriftAmbiguityLoopHelixFit] attempts=" << rebuildAttempts_
                << " created=" << rebuildCreated_ << " appended=" << rebuildAppended_ << std::endl;
    if (rebuildDiagnostic_)
      rebuildDiagnostic_.flush();
    if (print_ > 0) {
      printf("[DriftAmbiguityLoopHelixFit::%s::%s] Saw %i helix seeds, %i had ambiguous dz/dt "
             "slopes, accepted %i downstream and %i upstream fits\n",
             __func__, moduleDescription().moduleLabel().c_str(), nSeen_, nAmbiguous_, nDownstream_,
             nUpstream_);
      printf("Number of fits: %i;  number of helices skipped: %i \n ", nFit_, nSkipped_);
    }
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::DriftAmbiguityLoopHelixFit)
