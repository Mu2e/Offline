// RobustMultiHelixFinder: helix finder for the Mu2e tracker.
//
// Algorithm
//   1. Pools. The selected ComboHits are sorted in time and sliding windows (WindowWidth/WindowStride) define the pools of hits.
//      The windows are searched largest first (a window that holds a whole track is searched before a partial window can take a
//      piece of it); the hits of a found helix, and the hits of the event that are close to it (MaxChi2Remove), are not offered to later
//      windows or searches.
//   2. Seeds. Triplets of hits of a pool define a circle (radius window). The pitch from the triplet must fall in the
//      pitch window. SeedBudget limits the number of triplets that are tried per pool (strides on the three seed hits).
//      If the pool has a calorimeter cluster is in time with it, the cluster is used as the third
//      point of the seed: circles through every pair of hits of the pool and the cluster. The triplet search runs only if no cluster seed
//      gives an acceptable candidate.
//   3. Candidate (one per seed). Hits within MaxDRCircle of the circle, cleaning of the hits that disagree with the phi(z) line of the
//      seed (SelHitRatio), weighted helix fit, recovery of the compatible hits of the pool (MaxChi2Recover), time fit t(z), calorimeter association. A candidate is acceptable (enoughHits) with at least MinComboHits ComboHits
//      (each holds at least one straw hit, so the calorimeter bonus cannot replace them) and MinnTotHits straw hits + calorimeter weight;
//      the test is repeated after each step that changes the hits. The acceptable candidate with most hits (straw hits + CaloClusterWeight if
//      a calorimeter cluster is associated) wins.
//   4. Final fit. The parameters of the winner are refitted with the weighted helix fit.
//
// Weighted helix fit (fitHelixGN)
//   The five parameters (centre, radius, phase, dphi/dz) are fitted together to the 2D hit positions. The model point of a hit is
//   (cx + R cos(phi0 + dpdz z), cy + R sin(phi0 + dpdz z)): its azimuth is fixed by z, and every hit enters with its own 2x2
//   precision (precise direction: terr, wire direction: werr). The large along-wire error then does not blur the radius.
//
// Nothing in the seed selection assumes that the tracks come from the beam axis.

#include "art/Utilities/make_tool.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDProducer.h"
#include "canvas/Utilities/InputTag.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "canvas/Persistency/Provenance/ProductID.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"

#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/DataProducts/inc/Helicity.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/Mu2eUtilities/inc/ModuleHistToolBase.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/StrawHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/StrawHitPosition.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/RobustHelix.hh"
#include "Offline/Mu2eUtilities/inc/polyAtan2.hh"
#include "Offline/Mu2eUtilities/inc/polySinCos.hh"
#include "Offline/TrkPatRec/inc/RobustMultiHelixFinder_types.hh"


#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <stdint.h>
#include <vector>



namespace {

  constexpr unsigned NO_CALO    = std::numeric_limits<unsigned int>::max();
  constexpr unsigned kFitIter   = 3;        // Gauss-Newton steps of the helix fit
  constexpr float    kTwoPi     = 6.2831f;
  constexpr float    kHugeChi2  = 1e30f;      // chi2 of a hit that fails the gate of hitChi2


  // ------------------------------------------------------------------
  // Other ancillary structures
  struct TimeFit  {float dtdz = 0, t0 = 0, dtdzErr = 0, t0Err = 0, chi2 = 0;};
  struct CaloSeed { unsigned i, j; float cx, cy; };
  struct WinHit   { float t; unsigned uid, nsh; size_t idx; };
  struct WinRange { size_t b, e; };


  // ------------------------------------------------------------------
  // Calorimeter cluster position in the tracker frame
  struct CaloCluHit {
    CaloCluHit(float x, float y, float z, float t, float e, float xyerr, unsigned origIdx) :
       x_(x),y_(y),z_(z),t_(t),e_(e),xyerr2_(xyerr*xyerr),origIdx_(origIdx) {}
    float x_,y_,z_,t_,e_,xyerr2_;
    unsigned origIdx_;
  };
  using CaloCluHits = std::vector<CaloCluHit>;

  // ------------------------------------------------------------------
  // Flat copy of the ComboHit fields of a pool (structure of arrays), reused between candidates and events
  struct HitFlat {
    std::vector<float>    x, y, z, t, werr, terr, vdx, vdy, phiC, twei;   // (vdx,vdy): wire direction; twei: 1/time variance
    std::vector<unsigned> uid, nsh;                                       // unique panel, number of straw hits

    size_t size() const {return x.size();}
    void   resize(size_t n) {
      x.resize(n); y.resize(n); z.resize(n); t.resize(n); werr.resize(n); terr.resize(n); twei.resize(n);
      vdx.resize(n); vdy.resize(n); phiC.resize(n); uid.resize(n); nsh.resize(n);
    }
  };

  // ------------------------------------------------------------------
  // Helix candidate: x = x_ + r_ cos(phi0_ + dpdz_ z), y = y_ + r_ sin(phi0_ + dpdz_ z); hits_ are indices into the HitFlat
  struct CandHelix {
    explicit CandHelix(unsigned ccWeight) : ccWeight_(ccWeight) {hits_.reserve(32);}

    unsigned nComboHits() const {return hits_.size();}
    unsigned nhitsTot()   const {return caloIdx_ != NO_CALO ? nStrawHits_ + ccWeight_ : nStrawHits_;}

    // most hits (straw hits + calorimeter weight) wins; ties: lower chi2
    bool betterThan(const CandHelix& o) const {return nhitsTot() > o.nhitsTot() || (nhitsTot() == o.nhitsTot() && chisq_ < o.chisq_);}

    void clear() {
      hits_.clear();
      nStrawHits_ = 0;
      x_ = y_ = r_ = dpdz_ = phi0_ = 0.0f;
      chisq_   = 9999.0f;
      time_    = TimeFit();
      caloIdx_ = NO_CALO;
    }

    unsigned            nStrawHits_ = 0, ccWeight_, caloIdx_ = NO_CALO;
    float               x_ = 0, y_ = 0, r_ = 0, dpdz_ = 0, phi0_ = 0, chisq_ = 9999.0f;
    TimeFit             time_;
    std::vector<size_t> hits_;
  };

  // ------------------------------------------------------------------
  // Weighted straight-line fit y = a x + b
  class LSFitter {
    public:
      void  add(float x, float y, float w) {sx_+=x*w; sx2_+=x*x*w; sy_+=y*w; sxy_+=x*y*w; sn_+=w;}
      float fa()   const {const float d = sn_*sx2_-sx_*sx_; return std::fabs(d)>1e-6 ? (sn_*sxy_-sx_*sy_)/d  : 0.0f;}
      float fb()   const {const float d = sn_*sx2_-sx_*sx_; return std::fabs(d)>1e-6 ? (sy_*sx2_-sx_*sxy_)/d : 0.0f;}
      float xbar() const {return sx_/sn_;}
      float sumw() const {return sn_;}
    private:
      float sn_ = 0, sx_ = 0, sx2_ = 0, sy_ = 0, sxy_ = 0;
  };
}



namespace mu2e {

  class RobustMultiHelixFinder : public art::EDProducer
  {
    public:
      using mapHelix        = std::map<Helicity,std::unique_ptr<HelixSeedCollection>>;
      using strawHitIndices = std::vector<StrawHitIndex>;
      using Config_types    = RobustMultiHelixFinderTypes::Config ;
      using Data_types      = RobustMultiHelixFinderTypes::Data_t;

      struct Config
      {
        using Name    = fhicl::Name;
        using Comment = fhicl::Comment;

        // ---- inputs and outputs
        fhicl::Atom<art::InputTag>   comboHitCollection    {Name("ComboHitCollection"),     Comment("ComboHit collection")};
        fhicl::Atom<art::InputTag>   caloClusterCollection {Name("CaloClusterCollection"),  Comment("CaloCluster collection")};
        fhicl::Sequence<int>         helicities            {Name("Helicities"),             Comment("Helicities that are searched (sign of dphi/dz): [1], [-1] or [-1,1]")};

        // ---- pools
        fhicl::Atom<float>           winWidth              {Name("WindowWidth"),            Comment("Window width [ns]"), 40.0f};
        fhicl::Atom<float>           winStride             {Name("WindowStride"),           Comment("Window stride [ns]"), 10.0f};
        fhicl::Sequence<std::string> winSelBits            {Name("SelectionBits"),          Comment("StrawHitFlag bits a hit must have")};
        fhicl::Sequence<std::string> winBkgBits            {Name("BackgroundBits"),         Comment("StrawHitFlag bits that exclude a hit")};
        fhicl::Atom<unsigned>        nMaxTrkIter           {Name("NMaxTrkIter"),            Comment("Maximum number of helices searched in one pool")};

        // ---- seeds
        fhicl::Atom<float>           minRadCircle          {Name("MinRadCircle"),           Comment("Minimum seed circle radius [mm]")};
        fhicl::Atom<float>           maxRadCircle          {Name("MaxRadCircle"),           Comment("Maximum seed circle radius [mm]")};
        fhicl::Atom<float>           minDZCircle           {Name("MinDZCircle"),            Comment("Minimum z distance between consecutive seed hits [mm]")};
        fhicl::Atom<float>           minDXY2Circle         {Name("MinDXY2Circle"),          Comment("Minimum squared xy distance between seed hits [mm^2]")};
        fhicl::Atom<float>           minDpdz               {Name("MinDpdz"),                Comment("Minimum |dphi/dz| [rad/mm]")};
        fhicl::Atom<float>           maxDpdz               {Name("MaxDpdz"),                Comment("Maximum |dphi/dz| [rad/mm]")};
        fhicl::Atom<float>           seedBudget            {Name("SeedBudget"),             Comment("Approximate number of seed triplets per pool")};

        // ---- candidate
        fhicl::Atom<float>           maxDRCircle           {Name("MaxDRCircle"),            Comment("Maximum distance between a hit and the seed circle [mm]")};
        fhicl::Atom<float>           maxDphi               {Name("MaxDphi"),                Comment("Maximum phi difference between a hit and the phi(z) line of the seed [rad]")};
        fhicl::Atom<float>           selHitRatio           {Name("SelHitRatio"),            Comment("Minimum ratio of hits kept by the phi-z cleaning to hits within MaxDRCircle")};
        fhicl::Atom<float>           resCRad               {Name("ResCRad"),                Comment("Relative radial uncertainty of the helix in the chi2 (x radius)")};
        fhicl::Atom<float>           resCPerp              {Name("ResCPerp"),               Comment("Relative perpendicular uncertainty of the helix in the chi2 (x radius)")};
        fhicl::Atom<float>           maxChi2Recover        {Name("MaxChi2Recover"),         Comment("Maximum chi2 to recover a hit of the pool")};
        fhicl::Atom<float>           maxChi2Remove         {Name("MaxChi2Remove"),          Comment("Maximum chi2 of a hit in an helix to be removed from all windows")};
        fhicl::Atom<unsigned>        minComboHits          {Name("MinComboHits"),           Comment("Minimum number of ComboHits of a helix")};
        fhicl::Atom<unsigned>        minnTotHits           {Name("MinnTotHits"),            Comment("Minimum number of straw hits + calorimeter weight of a candidate")};
        fhicl::Atom<float>           thresholdDir          {Name("ThresholdDir"),           Comment("Minimum significance of the flight direction z-t fit to determine the helix direction")};

        // ---- calorimeter
        fhicl::Atom<float>           ccMinEnergy           {Name("CaloClusterMinE"),        Comment("Minimum cluster energy [MeV]")};
        fhicl::Atom<unsigned>        ccWeight              {Name("CaloClusterWeight"),      Comment("Weight of an associated cluster in the hit count")};
        fhicl::Atom<float>           ccmaxDT               {Name("CaloClustermaxDT"),       Comment("Maximum time difference between the cluster and the pool/helix [ns]")};
        fhicl::Atom<float>           ccmaxChi2             {Name("CaloClusterChi2"),        Comment("Maximum chi2 of the cluster position")};
        fhicl::Atom<float>           ccXYerr               {Name("CaloClusterXYerr"),       Comment("Cluster position error [mm]")};
        fhicl::Atom<float>           ccRmin                {Name("CaloClusterRmin"),        Comment("Effective calorimeter inner radius [mm]")};
        fhicl::Atom<float>           ccRefN                {Name("CaloClusterRefN"),        Comment("Calorimeter tolerances grow by RefN/nStrawHits (at most x3) below RefN straw hits")};

        // ---- diagnostics
        fhicl::Atom<int>             diagLevel             {Name("DiagLevel"),              Comment("Diagnostics level"), 0};
        fhicl::Table<Config_types>   diagPlugin            {Name("DiagPlugin"),             Comment("Diagnostics plugin")};
      };
      explicit RobustMultiHelixFinder(const art::EDProducer::Table<Config>& config);
      virtual void produce(art::Event& event);
      virtual void beginJob();


    private:
      // event and pools
      void      findAllHelices        (art::Event& event, mapHelix& helcols, TimeClusterCollection& tccol,
                                       const art::ValidHandle<ComboHitCollection>& chH, const art::ValidHandle<CaloClusterCollection>& ccH);
      void      fillCaloClusters      (const CaloClusterCollection& cccol);
      void      fillHitFlat           (HitFlat& hitsf, const ComboHitCollection& chcol, const strawHitIndices& idx) const;
      void      findHelicesInWindows  (mapHelix& helcols,  TimeClusterCollection& tccol, const ComboHitCollection& chcol);
      void      findHelicesInPool     (mapHelix& helcols, TimeClusterCollection& tccol, strawHitIndices& pool, float timePool, const ComboHitCollection& chcol);
      void      storeHelix            (mapHelix& helcols, TimeClusterCollection& tccol, const CandHelix& helix, const strawHitIndices& pool,
                                       unsigned poolStrawHits, const ComboHitCollection& chcol) const;
      void      removeHelixHits       (const CandHelix& helix, strawHitIndices& pool);

      // search in a pool
      CandHelix findHelixCandidate    (const ComboHitCollection& chcol, const strawHitIndices& pool, const CaloCluHits& caloHits);
      bool      buildCandidate        (CandHelix& helix, const CaloCluHits& caloHits);
      void      seedFromClusters      (const CaloCluHits& caloHits, CandHelix& helix, CandHelix& best);
      void      initDpdzTriplet       (const HitFlat& hitsf, CandHelix& helix, size_t is, size_t js, size_t ks) const;
      void      assignHitsCircle      (const HitFlat& hitsf, CandHelix& helix, const CaloCluHits& caloHits) const;
      void      setPhiC               (HitFlat& hitsf, const CandHelix& helix) const;
      void      cleanDpdzHits         (const HitFlat& hitsf, CandHelix& helix) const;
      void      helixRecoverChi2      (const HitFlat& hitsf, CandHelix& helix);
      bool      fitHelixGN            (const HitFlat& hitsf, CandHelix& helix) const;
      void      fitTimeZ              (const HitFlat& hitsf, CandHelix& helix) const;
      void      checkCaloHitChi2      (const CaloCluHits& caloHits, CandHelix& helix) const;
      float     hitChi2               (const HitFlat& hitsf, size_t k, const CandHelix& helix, float crad2, float cperp2, float chiCut) const;
      void      chi2Helix             (const HitFlat& hitsf, const CandHelix& helix, float chiCut, std::vector<float>& chisqvec) const;
      float     helixChi2             (const HitFlat& hitsf, const CandHelix& helix) const;
      HelixSeed makeSeed              (const CandHelix& helix, const ComboHitCollection& chcol, const art::Ptr<TimeCluster>& tcPtr) const;
      bool      pitchOK               (float dpdz) const {return std::fabs(dpdz) >= minDpdz_ && std::fabs(dpdz) <= maxDpdz_;}
      bool      enoughHits            (size_t nComboHits) const {return nComboHits >= minComboHits_;}
      bool      enoughHits            (const CandHelix& h) const {return enoughHits(h.nComboHits()) && h.nhitsTot() >= minnTotHits_;}
      Helicity  helicityOf            (const CandHelix& h) const {return h.dpdz_ > 0 ? Helicity::poshel : Helicity::neghel;}

      // diagnostics
      void      printHelix            (const HelixSeed& helix);
      void      fillDiag              (mapHelix& helcols, const ComboHitCollection& chcol);


      const art::ProductToken<ComboHitCollection>    chToken_;
      const art::ProductToken<CaloClusterCollection> ccToken_;

      float                               minRadCircle_, maxRadCircle_;
      float                               minDZCircle_, minDXY2Circle_, maxDXY2Circle_;
      float                               minDpdz_, maxDpdz_, seedBudget_;
      float                               maxDRCircle_, maxDphi_, selHitRatio_;
      float                               resCRad_, resCPerp_, maxChi2Recover_, maxChi2Remove_;
      unsigned                            minComboHits_, minnTotHits_, nMaxTrkIter_;
      float                               thresholdDir_;
      float                               ccMinEnergy_, ccmaxDT_, ccmaxChi2_;
      float                               ccXYerr_, ccRmin2_, ccRefN_;
      unsigned                            ccWeight_;
      float                               winWidth_, winStride_;
      StrawHitFlag                        winHitSel_, winBkgMask_;
      bool                                allowPos_, allowNeg_;
      std::vector<Helicity>               hels_;
      const Calorimeter*                  cal_;
      int                                 iev_;
      int                                 diag_;
      std::unique_ptr<ModuleHistToolBase> diagTool_;
      Data_types                          data_;

      // product ids and getters of the collections that the art::Ptr point to (set once per event)
      art::ProductID                      tcPID_, ccPID_;
      const art::EDProductGetter*         tcGetter_ = nullptr;
      const art::EDProductGetter*         ccGetter_ = nullptr;

      // scratch buffers, reused between candidates, pools and events
      HitFlat                             hitsf_, hitsAll_, seed3_;
      std::vector<CaloSeed>               caloSeeds_;
      std::vector<unsigned>               clusterHits_;
      std::vector<float>                  chiAll_, chiEv_;
      CaloCluHits                         caloAll_, caloHits_;
      std::vector<char>                   usedHit_;
      std::vector<WinHit>                 winHits_, winPool_;
      std::vector<WinRange>               wins_;
      strawHitIndices                     hitsPool_, hitsEvt_;
  };


  RobustMultiHelixFinder::RobustMultiHelixFinder(const art::EDProducer::Table<Config>& config):
    art::EDProducer   {config},
    chToken_          {consumes<ComboHitCollection>   (config().comboHitCollection())},
    ccToken_          {consumes<CaloClusterCollection>(config().caloClusterCollection())},
    minRadCircle_     (config().minRadCircle()),
    maxRadCircle_     (config().maxRadCircle()),
    minDZCircle_      (config().minDZCircle()),
    minDXY2Circle_    (config().minDXY2Circle()),
    maxDXY2Circle_    (4.0f*config().maxRadCircle()*config().maxRadCircle()),
    minDpdz_          (config().minDpdz()),
    maxDpdz_          (config().maxDpdz()),
    seedBudget_       (config().seedBudget()),
    maxDRCircle_      (config().maxDRCircle()),
    maxDphi_          (config().maxDphi()),
    selHitRatio_      (config().selHitRatio()),
    resCRad_          (config().resCRad()),
    resCPerp_         (config().resCPerp()),
    maxChi2Recover_   (config().maxChi2Recover()),
    maxChi2Remove_    (config().maxChi2Remove()),
    minComboHits_     (config().minComboHits()),
    minnTotHits_      (config().minnTotHits()),
    nMaxTrkIter_      (config().nMaxTrkIter()),
    thresholdDir_     (config().thresholdDir()),
    ccMinEnergy_      (config().ccMinEnergy()),
    ccmaxDT_          (config().ccmaxDT()),
    ccmaxChi2_        (config().ccmaxChi2()),
    ccXYerr_          (config().ccXYerr()),
    ccRmin2_          (config().ccRmin()*config().ccRmin()),
    ccRefN_           (config().ccRefN()),
    ccWeight_         (config().ccWeight()),
    winWidth_         (config().winWidth()),
    winStride_        (config().winStride()),
    winHitSel_        (StrawHitFlag(config().winSelBits())),
    winBkgMask_       (StrawHitFlag(config().winBkgBits())),
    allowPos_         (false),
    allowNeg_         (false),
    cal_              (nullptr),
    iev_              (0),
    diag_             (config().diagLevel())
  {

    produces<TimeClusterCollection>();
    const std::vector<int> helvals = config().helicities();
    for (const auto& hv : helvals) {
      Helicity hel(hv);
      hels_.emplace_back(hel);
      produces<HelixSeedCollection>(Helicity::name(hel));
      if (hel == Helicity::poshel) allowPos_=true;
      if (hel == Helicity::neghel) allowNeg_=true;
    }

    if (diag_) diagTool_ = art::make_tool<ModuleHistToolBase>(config().diagPlugin," ");
  }


  void RobustMultiHelixFinder::beginJob()
  {
    if (diag_) {
      art::ServiceHandle<art::TFileService> tfs;
      diagTool_->bookHistograms(tfs);
    }
  }


  void RobustMultiHelixFinder::produce(art::Event& event)
  {
    iev_ = event.id().event();

    const auto& chH = event.getValidHandle(chToken_);
    const auto& ccH = event.getValidHandle(ccToken_);

    mapHelix helcols;
    for (const auto& hel : hels_) helcols[hel] = std::unique_ptr<HelixSeedCollection>(new HelixSeedCollection());
    std::unique_ptr<TimeClusterCollection> tccol(new TimeClusterCollection);

    findAllHelices(event, helcols, *tccol, chH, ccH);

    for (const auto& hel : hels_) event.put(std::move(helcols[hel]),Helicity::name(hel));
    event.put(std::move(tccol));


  }


  //============================================================================================================================
  // Event and pools
  //============================================================================================================================

  void RobustMultiHelixFinder::findAllHelices(art::Event& event, mapHelix& helcols,
                                               TimeClusterCollection& tccol,
                                               const art::ValidHandle<ComboHitCollection>& chH,
                                               const art::ValidHandle<CaloClusterCollection>& ccH)
  {
    cal_ = &(*GeomHandle<Calorimeter>());

    const ComboHitCollection& chcol(*chH);
    if (diag_) {data_.reset(); data_.event_=&event; data_.chcol_ = &chcol;}

    // the Ptr of the TimeCluster (collection produced by this module) and of the CaloCluster (input collection)
    tcPID_    = event.getProductID<TimeClusterCollection>();
    tcGetter_ = event.productGetter(tcPID_);
    ccPID_    = ccH.id();
    ccGetter_ = event.productGetter(ccPID_);

    fillCaloClusters(*ccH);
    findHelicesInWindows(helcols, tccol, chcol);

    if (diag_) {
      fillDiag(helcols,chcol);
      diagTool_->fillHistograms(&data_);
      if (diag_>2) for (const auto& hl : hels_) for (const auto& hel : *helcols[hl]) printHelix(hel);
    }
  }


  // Calorimeter clusters above CaloClusterMinE, in the tracker frame, once per event
  void RobustMultiHelixFinder::fillCaloClusters(const CaloClusterCollection& cccol)
  {
    caloAll_.clear();
    for (unsigned icc=0; icc<cccol.size(); ++icc)
    {
      const auto& ccalo = cccol[icc];
      if (ccalo.energyDep() < ccMinEnergy_) continue;
      const auto pos = cal_->mu2eToTracker(cal_->diskFFToMu2e(ccalo.diskID(),ccalo.cog3Vector()));
      caloAll_.emplace_back(pos.x(),pos.y(),pos.z(),ccalo.time(),ccalo.energyDep(),ccXYerr_, icc);
    }
  }

  // Slide a time window over the selected hits and search every window, the largest first
  void RobustMultiHelixFinder::findHelicesInWindows(mapHelix& helcols, TimeClusterCollection& tccol,
                                                     const ComboHitCollection& chcol)
  {
    usedHit_.assign(chcol.size(), 0);

    // selected hits sorted in time
    winHits_.clear();
    for (size_t i=0; i<chcol.size(); ++i) {
      const auto& ch = chcol[i];
      if (!ch.flag().hasAllProperties(winHitSel_) || ch.flag().hasAnyProperty(winBkgMask_)) continue;
      WinHit wh;
      wh.t   = ch.correctedTime();
      wh.uid = ch.strawId().uniquePanel();
      wh.nsh = ch.nStrawHits();
      wh.idx = i;
      winHits_.push_back(wh);
    }
    std::stable_sort(winHits_.begin(), winHits_.end(), [](const WinHit& a, const WinHit& b) {return a.t < b.t;});

    // flat copy of all the selected hits: after each helix, the hits close to it (in any window) are taken out of the search
    if (maxChi2Remove_ > 0.f) {
      hitsEvt_.clear();
      for (const auto& wh : winHits_) hitsEvt_.push_back(wh.idx);
      fillHitFlat(hitsAll_, chcol, hitsEvt_);
    }

    // window q holds the hits with t in [t0+q*stride, t0+q*stride+width): range [b,e) of winHits_
    wins_.clear();
    if (!winHits_.empty() && winStride_ > 0.f) {
      const float tmin = winHits_.front().t, tmax = winHits_.back().t;
      size_t b = 0, e = 0;
      for (float t0 = tmin - winWidth_ + winStride_; t0 < tmax; t0 += winStride_) {
        while (b < winHits_.size() && winHits_[b].t <  t0)            ++b;
        while (e < winHits_.size() && winHits_[e].t <  t0 + winWidth_) ++e;
        wins_.push_back({b, std::max(b, e)});
      }
    }

    // largest window (in straw hits) first
    std::vector<size_t> order(wins_.size());
    std::vector<float>  swWin(wins_.size(), 0.f);
    for (size_t q=0; q<wins_.size(); ++q) {
      order[q] = q;
      for (size_t k=wins_[q].b; k<wins_[q].e; ++k) swWin[q] += winHits_[k].nsh;
    }
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {return swWin[a] > swWin[b];});

    for (const size_t q : order) {
      const WinRange& w = wins_[q];

      // skip windows that bring no hit that was not already in the previous window
      if (q > 0 && w.e <= std::max(w.b, wins_[q-1].e)) continue;

      // pool: the hits of the window that no helix has taken yet
      winPool_.clear();
      unsigned sw(0);
      float    st(0);
      for (size_t k=w.b; k<w.e; ++k) {
        const WinHit& h = winHits_[k];
        if (usedHit_[h.idx]) continue;
        winPool_.push_back(h);
        sw += h.nsh;
        st += h.nsh*h.t;
      }
      if (winPool_.empty() || !enoughHits(winPool_.size())) continue;

      std::sort(winPool_.begin(), winPool_.end(), [](const WinHit& a, const WinHit& b) {
        return a.uid < b.uid || (a.uid == b.uid && a.idx < b.idx);});
      hitsPool_.clear();
      for (const auto& h : winPool_) hitsPool_.push_back(h.idx);

      findHelicesInPool(helcols, tccol, hitsPool_, st/sw, chcol);
    }
  }


  // Find up to NMaxTrkIter helices in a pool (sorted by unique panel); the hits of each helix leave the pool
  void RobustMultiHelixFinder::findHelicesInPool(mapHelix& helcols, TimeClusterCollection& tccol, strawHitIndices& pool, float timePool, const ComboHitCollection& chcol)
  {
    caloHits_.clear();
    for (const auto& c : caloAll_) if (std::fabs(c.t_ - timePool) <= ccmaxDT_) caloHits_.push_back(c);

    for (size_t it=0; it<nMaxTrkIter_; ++it)
    {
      const unsigned strawHitsToGo = std::accumulate(pool.begin(), pool.end(), 0u,
                                     [&](unsigned acc, auto ich){return acc + chcol[ich].nStrawHits();});
      if (!enoughHits(pool.size())) break;

      const CandHelix best = findHelixCandidate(chcol, pool, caloHits_);
      if (best.hits_.empty()) break;

      storeHelix(helcols, tccol, best, pool, strawHitsToGo, chcol);   // before the helix hits leave the pool
      removeHelixHits(best, pool);
    }
  }


  // The HelixSeed of the candidate and its TimeCluster, stored together (the Ptr of the seed is the position of the cluster in tccol).
  // The TimeCluster holds all the hits of the pool (ComboHit indices), the helix time and, if there is one, the associated CaloCluster.
  void RobustMultiHelixFinder::storeHelix(mapHelix& helcols, TimeClusterCollection& tccol, const CandHelix& helix, const strawHitIndices& pool,
                                           unsigned poolStrawHits, const ComboHitCollection& chcol) const
  {
    const auto itcol = helcols.find(helicityOf(helix));
    if (itcol == helcols.end() || !itcol->second) return;

    TimeCluster tclu;
    tclu._nsh = poolStrawHits;
    tclu._t0  = TrkT0(helix.time_.t0, helix.time_.t0Err);
    for (const auto ih : pool) tclu._strawHitIdxs.emplace_back(ih);
    if (helix.caloIdx_ != NO_CALO) tclu._caloCluster = art::Ptr<CaloCluster>(ccPID_, caloHits_[helix.caloIdx_].origIdx_, ccGetter_);
    tccol.push_back(std::move(tclu));

    const art::Ptr<TimeCluster> tcPtr(tcPID_, tccol.size()-1, tcGetter_);
    itcol->second->push_back(makeSeed(helix, chcol, tcPtr));
  }


  // The hits of the helix are used; the hits of the whole event with a good chi2 are removed from all windows too
  void RobustMultiHelixFinder::removeHelixHits(const CandHelix& helix, strawHitIndices& pool)
  {
    for (const auto ih : helix.hits_) usedHit_[ih] = 1;
    if (maxChi2Remove_ > 0.f) {
      chi2Helix(hitsAll_, helix, maxChi2Remove_, chiEv_);
      for (size_t k=0; k<winHits_.size(); ++k) if (chiEv_[k] < maxChi2Remove_) usedHit_[winHits_[k].idx] = 1;
    }
    pool.erase(std::remove_if(pool.begin(), pool.end(), [this](auto x) {return usedHit_[x] != 0;}), pool.end());
  }


  // The HelixSeed of a candidate (hits indexed in the ComboHitCollection)
  HelixSeed RobustMultiHelixFinder::makeSeed(const CandHelix& best, const ComboHitCollection& chcol, const art::Ptr<TimeCluster>& tcPtr) const
  {
    HelixSeed hseed;
    hseed._helix = RobustHelix(std::sqrt(best.x_*best.x_+best.y_*best.y_), polyAtan2(best.y_,best.x_), best.r_, 1.0/best.dpdz_, best.phi0_);
    hseed._helix._helicity  = helicityOf(best);
    hseed._helix._chi2dXY   = best.chisq_;

    hseed._t0 = TrkT0(best.time_.t0, best.time_.t0Err);
    hseed._hhits.setParent(chcol.parent());
    for (const auto ich : best.hits_) hseed._hhits.emplace_back(chcol[ich]);
    hseed._status.merge(TrkFitFlag::MPRHelix);
    hseed._status.merge(TrkFitFlag::helixOK);
    hseed._timeCluster = tcPtr;

    HelixRecoDir helDir(best.time_.dtdz, best.time_.dtdzErr, best.time_.chi2);
    hseed._recoDir = helDir;
    hseed._propDir = helDir.predictDirection(thresholdDir_);

    return hseed;
  }

  //============================================================================================================================
  // Search in a pool
  //============================================================================================================================

  // Flat copy of the ComboHits idx (indices into the ComboHitCollection)
  void RobustMultiHelixFinder::fillHitFlat(HitFlat& hitsf, const ComboHitCollection& chcol, const strawHitIndices& idx) const
  {
    hitsf.resize(idx.size());
    for (size_t n=0; n<idx.size(); ++n) {
      const auto& ch   = chcol[idx[n]];
      const auto  pos  = ch.pos();
      const auto  vdir = ch.vDir();
      const float te   = ch.posRes(StrawHitPosition::trans);
      hitsf.x[n]    = pos.x();
      hitsf.y[n]    = pos.y();
      hitsf.z[n]    = pos.z();
      hitsf.t[n]    = ch.correctedTime();
      hitsf.twei[n] = 1.0/ch.timeVar();
      hitsf.werr[n] = ch.posRes(StrawHitPosition::wire);
      hitsf.terr[n] = std::sqrt(te*te);
      hitsf.vdx[n]  = -vdir.y();
      hitsf.vdy[n]  =  vdir.x();
      hitsf.uid[n]  = ch.strawId().uniquePanel();
      hitsf.nsh[n]  = ch.nStrawHits();
    }
  }


  // Loop over the triplets of the pool; the best candidate is the one with most hits (ties: lower chi2)
  CandHelix RobustMultiHelixFinder::findHelixCandidate(const ComboHitCollection& chcol, const strawHitIndices& pool, const CaloCluHits& caloHits)
  {
    CandHelix helix(ccWeight_), best(ccWeight_);


    HitFlat& hitsf = hitsf_;
    const size_t nhit = pool.size();
    fillHitFlat(hitsf, chcol, pool);

    // seed budget: strides on the three seed hits so that about seedBudget_ triplets are tried in this pool
    size_t istride(1), jstride(1), kstride(1);
    if (seedBudget_ > 0.f) {
      static const double reduction[8] = {1, 2, 4, 8, 12, 18, 27,64};
      static const size_t sI[8] = {1,1,1,2,2,2,3,4}, sJ[8] = {1,2,2,2,2,3,3,4}, sK[8] = {1,1,2,2,3,3,3,4};
      const double N = double(nhit), r = N*N*N/6.0/double(seedBudget_);
      int pk = 0;
      for (int q=0; q<8; ++q) if (reduction[q] <= r) pk = q;
      istride = sI[pk]; jstride = sJ[pk]; kstride = sK[pk];
    }


    // calorimeter-assisted seeds if there are too many hits
    if (!caloHits.empty()) seedFromClusters(caloHits, helix, best);
    const bool clusterFound = !best.hits_.empty();


    for (size_t i=0; !clusterFound && i+2<nhit; i+=istride)
    {
      for (size_t j=i+1; j+1<nhit; j+=jstride)
      {
        const float x2  = hitsf.x[j] - hitsf.x[i];
        const float y2  = hitsf.y[j] - hitsf.y[i];
        const float d12 = x2*x2 + y2*y2;
        if (std::fabs(hitsf.z[j] - hitsf.z[i]) < minDZCircle_) continue;
        if (d12 < minDXY2Circle_ || d12 > maxDXY2Circle_)      continue;

        for (size_t k=j+1; k<nhit; k+=kstride)
        {
          const float x3  = hitsf.x[k] - hitsf.x[i];
          const float y3  = hitsf.y[k] - hitsf.y[i];
          const float d13 = x3*x3 + y3*y3;
          if (std::fabs(hitsf.z[k] - hitsf.z[j]) < minDZCircle_) continue;
          if (d13 < minDXY2Circle_ || d13 > maxDXY2Circle_)      continue;

          const float x4  = x3 - x2;
          const float y4  = y3 - y2;
          const float d23 = x4*x4 + y4*y4;
          if (d23 < minDXY2Circle_ || d23 > maxDXY2Circle_)      continue;

          // circle through the three hits
          const float denom = 2.0f*(x2*y3 - x3*y2);
          if (denom == 0.0f) continue;

          const float centerX = (d12*y3 - d13*y2)/denom + hitsf.x[i];
          const float centerY = (d13*x2 - d12*x3)/denom + hitsf.y[i];
          const float dcx     = hitsf.x[i] - centerX;
          const float dcy     = hitsf.y[i] - centerY;
          const float radius  = std::sqrt(dcx*dcx + dcy*dcy);
          if (radius < minRadCircle_ || radius > maxRadCircle_) continue;

          helix.clear();
          helix.x_ = centerX;
          helix.y_ = centerY;
          helix.r_ = radius;

          // the pitch of the triplet needs only the centre and the three hits: test it before the O(N) hit assignment
          initDpdzTriplet(hitsf, helix, i, j, k);
          if (!pitchOK(helix.dpdz_)) continue;

          if (!buildCandidate(helix, caloHits)) continue;

          if (helix.betterThan(best)) best = helix;
        }
      }
    }

    if (best.hits_.empty()) return best;

    // the hits are final: refit the parameters
    if (fitHelixGN(hitsf, best)) best.chisq_ = helixChi2(hitsf, best);

    for (auto& ih : best.hits_) ih = pool[ih];
    return best;
  }


  // Seeds from a calorimeter cluster: the circle through the cluster and two hits of the pool. Only the hits that can lie on such a
  // circle (xy distance to the cluster within the chord limits) are paired; the pitch comes from the two hits and the cluster
  // (the cluster z is its phi check, as the third hit of a triplet). Updates best with the acceptable candidate of most hits.
  void RobustMultiHelixFinder::seedFromClusters(const CaloCluHits& caloHits, CandHelix& helix, CandHelix& best)
  {
    const HitFlat& hitsf = hitsf_;
    HitFlat&       tri   = seed3_;
    tri.resize(3);

    for (const auto& cl : caloHits)
    {
      clusterHits_.clear();
      for (size_t n=0; n<hitsf.size(); ++n) {
        const float dx = hitsf.x[n] - cl.x_, dy = hitsf.y[n] - cl.y_, d2 = dx*dx + dy*dy;
        if (d2 >= minDXY2Circle_ && d2 <= maxDXY2Circle_) clusterHits_.push_back(n);
      }

      float N = clusterHits_.size();
      size_t stride = static_cast<size_t>(std::ceil(N*N/2.0/seedBudget_ + 0.5));

      caloSeeds_.clear();
      for (size_t a=0; a+1<clusterHits_.size(); a+= stride)
      {
        const unsigned i = clusterHits_[a];
        for (size_t b=a+1; b<clusterHits_.size(); b+= stride)
        {
          const unsigned j  = clusterHits_[b];
          const float x2  = hitsf.x[j] - hitsf.x[i];
          const float y2  = hitsf.y[j] - hitsf.y[i];
          const float d12 = x2*x2 + y2*y2;
          if (std::fabs(hitsf.z[j] - hitsf.z[i]) < minDZCircle_) continue;
          if (d12 < minDXY2Circle_ || d12 > maxDXY2Circle_)      continue;

          const float x3  = cl.x_ - hitsf.x[i];
          const float y3  = cl.y_ - hitsf.y[i];
          const float d13 = x3*x3 + y3*y3;
          const float denom = 2.0f*(x2*y3 - x3*y2);
          if (denom == 0.0f) continue;

          const float cx = (d12*y3 - d13*y2)/denom + hitsf.x[i];
          const float cy = (d13*x2 - d12*x3)/denom + hitsf.y[i];
          const float r  = std::sqrt((hitsf.x[i]-cx)*(hitsf.x[i]-cx) + (hitsf.y[i]-cy)*(hitsf.y[i]-cy));
          if (r < minRadCircle_ || r > maxRadCircle_) continue;
          caloSeeds_.push_back({i, j, cx, cy});
        }
      }



      tri.x[2] = cl.x_;  tri.y[2] = cl.y_;  tri.z[2] = cl.z_;
      for (size_t q=0; q<caloSeeds_.size(); ++q)
      {
        const CaloSeed& sd = caloSeeds_[q];
        helix.clear();
        helix.x_ = sd.cx;
        helix.y_ = sd.cy;
        helix.r_ = std::sqrt((hitsf.x[sd.i]-sd.cx)*(hitsf.x[sd.i]-sd.cx) + (hitsf.y[sd.i]-sd.cy)*(hitsf.y[sd.i]-sd.cy));

        tri.x[0] = hitsf.x[sd.i];  tri.y[0] = hitsf.y[sd.i];  tri.z[0] = hitsf.z[sd.i];
        tri.x[1] = hitsf.x[sd.j];  tri.y[1] = hitsf.y[sd.j];  tri.z[1] = hitsf.z[sd.j];
        initDpdzTriplet(tri, helix, 0, 1, 2);
        if (!pitchOK(helix.dpdz_)) continue;

        if (!buildCandidate(helix, caloHits)) continue;
        if (helix.betterThan(best)) best = helix;
      }
    }
  }


  // From a seed circle (with its pitch) to a complete candidate. Returns false if the seed does not lead to an acceptable helix.
  bool RobustMultiHelixFinder::buildCandidate(CandHelix& helix, const CaloCluHits& caloHits)
  {
    HitFlat& hitsf = hitsf_;

    assignHitsCircle(hitsf, helix, caloHits);
    if (helix.hits_.empty()) return false;
    const unsigned nshCircle = helix.nStrawHits_;

    // remove the hits that disagree with the phi(z) line of the seed; too many removed: not a helix
    setPhiC(hitsf, helix);
    cleanDpdzHits(hitsf, helix);
    if (helix.hits_.empty() || float(helix.nStrawHits_)/float(nshCircle) < selHitRatio_) return false;

    if (!fitHelixGN(hitsf, helix)) return false;
    helixRecoverChi2(hitsf, helix);
    if (!enoughHits(helix)) return false;

    helix.chisq_ = helixChi2(hitsf, helix);

    fitTimeZ(hitsf, helix);
    checkCaloHitChi2(caloHits, helix);
    return enoughHits(helix);
  }


  // dphi/dz and phi0 of the seed from its three hits (the loop is over the 2pi ambiguity of the phi difference of hits i and j)
  void RobustMultiHelixFinder::initDpdzTriplet(const HitFlat& hitsf, CandHelix& helix, size_t is, size_t js, size_t ks) const
  {
    const float zi   = hitsf.z[is];
    const float zj   = hitsf.z[js];
    const float zk   = hitsf.z[ks];
    const float phii = polyAtan2(hitsf.y[is] - helix.y_, hitsf.x[is] - helix.x_);
    const float phij = polyAtan2(hitsf.y[js] - helix.y_, hitsf.x[js] - helix.x_);
    const float phik = polyAtan2(hitsf.y[ks] - helix.y_, hitsf.x[ks] - helix.x_);

    const int ilmax  = int((zj-zi)*maxDpdz_/kTwoPi - (phij-phii)/kTwoPi);
    const int ilmin  = int((zi-zj)*maxDpdz_/kTwoPi - (phij-phii)/kTwoPi);

    float mindPhi(maxDphi_);
    for (int il=ilmin; il<=ilmax; ++il)
    {
      const float dpdz = (phij-phii + il*kTwoPi)/(zj-zi);
      if (!pitchOK(dpdz)) continue;
      if ((dpdz > 0 && !allowPos_) || (dpdz < 0 && !allowNeg_))     continue;

      const float pOffset = dpdz > 0 ? -3.1415f : 3.1415f;
      const float phi0    = phii - zi*dpdz;
      const float n       = std::trunc((zk*dpdz + phi0 - pOffset)/kTwoPi);
      const float dPhi    = std::fabs(zk*dpdz + phi0 - n*kTwoPi - phik);
      if (dPhi > mindPhi) continue;
      mindPhi = dPhi;

      const float pi = phii;
      const float pj = phij + il*kTwoPi;
      const float pk = phik + n*kTwoPi;
      const float a  = (3.0*(zi*pi+zj*pj+zk*pk)-(pi+pj+pk)*(zi+zj+zk))/(3.0*(zi*zi+zj*zj+zk*zk)-(zi+zj+zk)*(zi+zj+zk));
      const float b  = ((pi+pj+pk) - a*(zi+zj+zk))/3.0;
      helix.dpdz_ = a;
      helix.phi0_ = b;
    }
  }


  // Hits of the pool within MaxDRCircle of the circle (the closest one per panel), and the calorimeter cluster closest to the circle
  void RobustMultiHelixFinder::assignHitsCircle(const HitFlat& hitsf, CandHelix& helix, const CaloCluHits& caloHits) const
  {
    const float invDiameter = 0.5f / helix.r_;
    const float radius2     = helix.r_*helix.r_;
    const float maxDR2      = maxDRCircle_*maxDRCircle_;

    float previousValue2 = 1e12f;
    for (size_t n = 0; n < hitsf.size(); ++n) {
      const float dx = hitsf.x[n] - helix.x_;
      const float dy = hitsf.y[n] - helix.y_;
      const float v  = (dx*dx + dy*dy - radius2)*invDiameter; // ~ radial distance, without a square root
      const float v2 = v*v;
      if (v2 > maxDR2) continue;

      if (helix.hits_.empty() || hitsf.uid[n] != hitsf.uid[helix.hits_.back()]) {
        previousValue2     = v2;
        helix.nStrawHits_ += hitsf.nsh[n];
        helix.hits_.emplace_back(n);
      } else if (v2 < previousValue2) {
        previousValue2     = v2;
        helix.nStrawHits_ += hitsf.nsh[n] - hitsf.nsh[helix.hits_.back()];
        helix.hits_.back() = n;
      }
    }

    // calorimeter: the most energetic cluster within CaloClusterXYerr of the circle
    float caloE(0);
    for (size_t icalo=0; icalo<caloHits.size(); ++icalo) {
      const auto& caloHit = caloHits[icalo];
      const float dx = caloHit.x_ - helix.x_;
      const float dy = caloHit.y_ - helix.y_;
      const float dr = std::fabs((dx*dx+dy*dy-radius2)*invDiameter);
      if (dr < ccXYerr_ && caloHit.e_ > caloE) {
        caloE = caloHit.e_;
        helix.caloIdx_ = icalo;
      }
    }
  }


  // Azimuth of the candidate hits about the circle centre
  void RobustMultiHelixFinder::setPhiC(HitFlat& hitsf, const CandHelix& helix) const
  {
    for (const size_t k : helix.hits_) hitsf.phiC[k] = polyAtan2(hitsf.y[k] - helix.y_, hitsf.x[k] - helix.x_);
  }


  // Remove the hits whose azimuth disagrees with the phi(z) line of the seed by more than MaxDphi
  void RobustMultiHelixFinder::cleanDpdzHits(const HitFlat& hitsf, CandHelix& helix) const
  {
    auto pred = [&](size_t idx)
    {
      const float dPhi = std::fmod(std::fabs(hitsf.z[idx]*helix.dpdz_ + helix.phi0_ - hitsf.phiC[idx]), kTwoPi);
      return dPhi > maxDphi_ && kTwoPi-dPhi > maxDphi_;
    };
    helix.hits_.erase(std::remove_if(helix.hits_.begin(), helix.hits_.end(), pred), helix.hits_.end());
    helix.nStrawHits_ = 0;
    for (const auto i : helix.hits_) helix.nStrawHits_ += hitsf.nsh[i];
  }


  // Rebuild the hit list from the whole pool: the best hit per panel with chi2 < MaxChi2Recover
  void RobustMultiHelixFinder::helixRecoverChi2(const HitFlat& hitsf, CandHelix& helix)
  {
    helix.hits_.clear();
    float previousValue(1e6);

    chi2Helix(hitsf, helix, maxChi2Recover_, chiAll_);
    for (size_t k=0; k<hitsf.size(); ++k)
    {
      if (chiAll_[k] > maxChi2Recover_) continue;

      if (helix.hits_.empty() || hitsf.uid[k] != hitsf.uid[helix.hits_.back()]) {
        helix.hits_.emplace_back(k);
        previousValue = chiAll_[k];
      } else if (chiAll_[k] < previousValue) {
        previousValue = chiAll_[k];
        helix.hits_.back() = k;
      }
    }

    helix.nStrawHits_ = 0;
    for (const auto ih : helix.hits_) helix.nStrawHits_ += hitsf.nsh[ih];
  }


  //============================================================================================================================
  // Helix fit and chi2
  //============================================================================================================================

  // Weighted fit of the five helix parameters (centre, radius, phase, dphi/dz) to the 2D positions of the candidate hits: a few
  // Gauss-Newton steps from the current helix. Model point of a hit: (cx + R cos(phi), cy + R sin(phi)) with phi = phi0 + dpdz z.
  // Each hit has the precision  u u^T/terr^2 + w w^T/werr^2  (u: precise direction, w: wire direction).
  // Returns false and leaves the helix unchanged if the fit is degenerate or leaves the radius / pitch windows or the helicity.
  bool RobustMultiHelixFinder::fitHelixGN(const HitFlat& hitsf, CandHelix& helix) const
  {
    const size_t n = helix.hits_.size();
    if (n < 6) return false;

    double zmean(0);
    for (const auto k : helix.hits_) zmean += hitsf.z[k];
    zmean /= double(n);                                                // z is centred for the conditioning of the fit

    double cx(helix.x_), cy(helix.y_), R(helix.r_), dp(helix.dpdz_);
    double ph0 = double(helix.phi0_) + dp*zmean;                       // phase at zmean

    for (unsigned it=0; it<kFitIter; ++it)
    {
      double N[5][5] = {{0}}, b[5] = {0};
      for (const auto k : helix.hits_)
      {
        const double zc = hitsf.z[k] - zmean;
        const double ph = ph0 + dp*zc, c = std::cos(ph), s = std::sin(ph);
        const double rx = hitsf.x[k] - (cx + R*c), ry = hitsf.y[k] - (cy + R*s);

        const double wx = hitsf.vdx[k], wy = hitsf.vdy[k];
        const double ux = -wy,          uy = wx;
        const double te2 = double(hitsf.terr[k])*hitsf.terr[k];
        const double we2 = double(hitsf.werr[k])*hitsf.werr[k];
        const double P00 = ux*ux/te2 + wx*wx/we2, P01 = ux*uy/te2 + wx*wy/we2, P11 = uy*uy/te2 + wy*wy/we2;

        // d(residual)/d(parameter) for cx, cy, R, phi0, dpdz (residual = hit - model)
        const double Jx[5] = {-1.0,  0.0, -c,  R*s,  R*zc*s};
        const double Jy[5] = { 0.0, -1.0, -s, -R*c, -R*zc*c};
        for (int a=0; a<5; ++a) {
          const double Pa0 = P00*Jx[a] + P01*Jy[a], Pa1 = P01*Jx[a] + P11*Jy[a];
          b[a] += Pa0*rx + Pa1*ry;
          for (int e=a; e<5; ++e) N[a][e] += Pa0*Jx[e] + Pa1*Jy[e];
        }
      }
      for (int a=0; a<5; ++a) for (int e=0; e<a; ++e) N[a][e] = N[e][a];

      // solve N d = -b by Gaussian elimination with partial pivoting
      double d[5], M[5][6];
      for (int a=0; a<5; ++a) {for (int e=0; e<5; ++e) M[a][e] = N[a][e]; M[a][5] = -b[a];}
      for (int col=0; col<5; ++col) {
        int piv = col;
        for (int r=col+1; r<5; ++r) if (std::fabs(M[r][col]) > std::fabs(M[piv][col])) piv = r;
        if (std::fabs(M[piv][col]) < 1e-12) return false;
        if (piv != col) for (int e=0; e<6; ++e) std::swap(M[piv][e], M[col][e]);
        for (int r=col+1; r<5; ++r) {
          const double f = M[r][col]/M[col][col];
          for (int e=col; e<6; ++e) M[r][e] -= f*M[col][e];
        }
      }
      for (int a=4; a>=0; --a) {
        double v = M[a][5];
        for (int e=a+1; e<5; ++e) v -= M[a][e]*d[e];
        d[a] = v/M[a][a];
      }
      cx += d[0]; cy += d[1]; R += d[2]; ph0 += d[3]; dp += d[4];
    }

    if (!(R > minRadCircle_ && R < maxRadCircle_)) return false;
    if (!pitchOK(dp) || (dp > 0) != (helix.dpdz_ > 0)) return false;

    helix.x_ = cx; helix.y_ = cy; helix.r_ = R; helix.dpdz_ = dp; helix.phi0_ = ph0 - dp*zmean;
    return true;
  }


  // chi2 of hit k of hitsf against the helix: the residual along the wire plus the residual across it, each over the hit error plus the
  // helix position error. That error is ResCRad*radius (radial) and ResCPerp*radius (perpendicular to the centre-hit direction), squared
  // in crad2 and cperp2, and is projected on the wire and precise directions of the hit.
  // If chiCut > 0, a hit that cannot reach chi2 <= chiCut gets a huge value without evaluating sin/cos (the gate is exact:
  // chi2 >= (|hit-centre|-r)^2 / (max(werr^2,terr^2) + max(crad2,cperp2))).
  float RobustMultiHelixFinder::hitChi2(const HitFlat& hitsf, size_t k, const CandHelix& helix, float crad2, float cperp2, float chiCut) const
  {
    const float dx   = hitsf.x[k] - helix.x_;
    const float dy   = hitsf.y[k] - helix.y_;
    const float r2   = dx*dx + dy*dy;
    const float werr = hitsf.werr[k], terr = hitsf.terr[k];

    if (chiCut > 0.0f) {
      const float dd  = std::sqrt(r2) - helix.r_;
      const float bnd = (std::max(werr*werr, terr*terr) + std::max(crad2, cperp2))*1.01f;
      if (dd*dd > chiCut*bnd) return kHugeChi2;
    }

    const float vdx  = hitsf.vdx[k], vdy = hitsf.vdy[k];
    const float cdd2 =  dx*vdx + dy*vdy;
    const float cpd2 = -dy*vdx + dx*vdy;

    float s, c;
    polySinCos(hitsf.z[k]*helix.dpdz_ + helix.phi0_, s, c);

    const float dhx    = dx - helix.r_*c;
    const float dhy    = dy - helix.r_*s;
    const float dwire  =  vdx*dhx + vdy*dhy;
    const float dtrans = -vdy*dhx + vdx*dhy;

    const float r2inv  = 1.0f / r2;
    const float wres2  = werr*werr + (crad2*cdd2*cdd2 + cperp2*cpd2*cpd2)*r2inv;
    const float tres2  = terr*terr + (crad2*cpd2*cpd2 + cperp2*cdd2*cdd2)*r2inv;
    return dwire*dwire/wres2 + dtrans*dtrans/tres2;
  }


  // chi2 of every hit of hitsf for the helix hypothesis (gate: see hitChi2)
  void RobustMultiHelixFinder::chi2Helix(const HitFlat& hitsf, const CandHelix& helix, float chiCut, std::vector<float>& chisqvec) const
  {
    const float crad = resCRad_*helix.r_, cperp = resCPerp_*helix.r_;
    chisqvec.resize(hitsf.size());
    for (size_t k = 0; k < hitsf.size(); ++k) chisqvec[k] = hitChi2(hitsf, k, helix, crad*crad, cperp*cperp, chiCut);
  }


  // Mean chi2 per straw hit of the hits of the candidate
  float RobustMultiHelixFinder::helixChi2(const HitFlat& hitsf, const CandHelix& helix) const
  {
    const float crad = resCRad_*helix.r_, cperp = resCPerp_*helix.r_;
    float sum = 0;
    for (const auto k : helix.hits_) sum += hitChi2(hitsf, k, helix, crad*crad, cperp*cperp, 0.0f)*hitsf.nsh[k];
    return sum/std::max(helix.nStrawHits_, 1u);
  }


  // Time parameters of the candidate: the weighted straight line t = t0 + dtdz z through the hits (weight 1/time variance of the
  // ComboHit). chi2 is per degree of freedom; the errors are the formal errors scaled by the fit quality (sqrt(chi2)): the dt/dz
  // error, and the error of t0 (time at z=0).
  void RobustMultiHelixFinder::fitTimeZ(const HitFlat& hitsf, CandHelix& helix) const
  {
    LSFitter ztFitter;
    for (const auto k : helix.hits_) ztFitter.add(hitsf.z[k], hitsf.t[k], hitsf.twei[k]);

    TimeFit& tf = helix.time_;
    tf.dtdz = ztFitter.fa();
    tf.t0   = ztFitter.fb();
    if (helix.nComboHits() < 3) return;

    float chi2(0), szz(0);
    const float zbar = ztFitter.xbar();
    for (const auto k : helix.hits_)
    {
      const float res = tf.t0 + hitsf.z[k]*tf.dtdz - hitsf.t[k];
      const float dz  = hitsf.z[k] - zbar;
      chi2 += res*res*hitsf.twei[k];
      szz  += dz*dz  *hitsf.twei[k];
    }
    tf.chi2     = chi2/float(helix.nComboHits() - 2);
    tf.dtdzErr  = std::sqrt(tf.chi2/szz);
    tf.t0Err    = std::sqrt(tf.chi2*(zbar*zbar/szz + 1.0f/ztFitter.sumw()));
  }


  // Check the associated calorimeter cluster against the full helix: time and position at the cluster z. The tolerances grow
  // (up to x3) for candidates with fewer than CaloClusterRefN straw hits. A cluster that fails is dropped from the candidate.
  void RobustMultiHelixFinder::checkCaloHitChi2(const CaloCluHits& caloHits, CandHelix& helix) const
  {
    if (helix.caloIdx_ == NO_CALO) return;
    const auto& caloHit = caloHits[helix.caloIdx_];

    float csc = 1.0f;
    if (ccRefN_ > 0.f && helix.nStrawHits_ > 0 && helix.nStrawHits_ < ccRefN_) csc = std::min(3.0f, ccRefN_/float(helix.nStrawHits_));

    const float deltaTime = helix.time_.dtdz*caloHit.z_ + helix.time_.t0 - caloHit.t_;
    if (std::fabs(deltaTime) > ccmaxDT_*csc) {helix.caloIdx_ = NO_CALO; return;}

    float phiAtZ = caloHit.z_*helix.dpdz_ + helix.phi0_;
    float s, c;
    polySinCos(phiAtZ, s, c);
    float cx  = helix.x_ + helix.r_*c;
    float cy  = helix.y_ + helix.r_*s;
    float cr2 = cx*cx + cy*cy;

    // the helix may cross the calorimeter radius inside the calorimeter: advance along the helix until it is outside
    for (int niter = 0; cr2 < ccRmin2_ && niter < 10; ++niter) {
      phiAtZ += 20*helix.dpdz_;
      polySinCos(phiAtZ, s, c);
      cx  = helix.x_ + helix.r_*c;
      cy  = helix.y_ + helix.r_*s;
      cr2 = cx*cx + cy*cy;
    }

    const float dhx  = caloHit.x_ - (helix.x_ + helix.r_*c);
    const float dhy  = caloHit.y_ - (helix.y_ + helix.r_*s);
    const float chi2 = (dhx*dhx + dhy*dhy)/(caloHit.xyerr2_*csc*csc);
    if (chi2 > ccmaxChi2_) helix.caloIdx_ = NO_CALO;
  }


  //============================================================================================================================
  // Diagnostics
  //============================================================================================================================

  void RobustMultiHelixFinder::printHelix(const HelixSeed& helix)
  {
    std::cout<<"Helicity   "<<Helicity::name(helix.helix().helicity())<<std::endl;
    std::cout<<"Radius     "<<helix.helix().radius()<<std::endl;
    std::cout<<"Rcent      "<<helix.helix().rcent()<<std::endl;
    std::cout<<"Fcent      "<<helix.helix().fcent()<<std::endl;
    std::cout<<"Lambda     "<<helix.helix().lambda()<<std::endl;
    std::cout<<"fz0        "<<helix.helix().fz0()<<std::endl;
    std::cout<<"Time       "<<helix.t0().t0()<<"  +- "<<helix.t0().t0Err()<<std::endl;
    std::cout<<"Hits       "<<helix.hits().size()<<std::endl;
    std::cout<<"SH indx(0) ";
    for (const auto& ch : helix.hits()) std::cout<<ch.index(0)<<" ";
    std::cout<<std::endl;
  }


  void RobustMultiHelixFinder::fillDiag(mapHelix& helcols, const ComboHitCollection& chcol)
  {
    data_.iev_ = iev_;
    data_.Nch_ = chcol.size();

    std::map<StrawHitIndex,int> firstHit;                  // index(0) of a ComboHit -> its position in the collection
    for (unsigned ich=0; ich<chcol.size(); ++ich)
    {
      data_.chTime_[ich] = chcol[ich].correctedTime();
      data_.chSel_[ich]  = chcol[ich].flag().hasAllProperties(winHitSel_) && !chcol[ich].flag().hasAnyProperty(winBkgMask_);
      data_.chX_[ich]    = chcol[ich].pos().x();
      data_.chY_[ich]    = chcol[ich].pos().y();
      data_.chZ_[ich]    = chcol[ich].pos().z();
      data_.chRad_[ich]  = std::sqrt(data_.chX_[ich]*data_.chX_[ich]+data_.chY_[ich]*data_.chY_[ich]);
      data_.chPhi_[ich]  = chcol[ich].pos().phi();
      data_.chNhit_[ich] = chcol[ich].nStrawHits();
      data_.chUId_[ich]  = chcol[ich].strawId().uniquePanel();
      data_.chTerr_[ich] = chcol[ich].posRes(StrawHitPosition::trans);
      data_.chWerr_[ich] = chcol[ich].posRes(StrawHitPosition::wire);
      data_.chWDX_[ich]  = chcol[ich].uDir2D().x();
      data_.chWDY_[ich]  = chcol[ich].uDir2D().y();
      data_.chEdep_[ich] = chcol[ich].energyDep();

      std::vector<StrawHitIndex> strawHitIdxs;
      chcol.fillStrawHitIndices(ich,strawHitIdxs);
      data_.chStrawId_.push_back(strawHitIdxs);
      firstHit.emplace(chcol[ich].index(0), int(ich));                // emplace keeps the first one
    }

    auto fillHelices = [&](const Helicity& hel, int helSign)
    {
      const auto itcol = helcols.find(hel);
      if (itcol == helcols.end() || !itcol->second) return;           // this helicity may not be configured
      for (const auto& helix : *itcol->second) {
        std::vector<int> hhits;
        for (const auto& hi : helix.hits()) {
          const auto it = firstHit.find(hi.index(0));
          if (it != firstHit.end()) hhits.push_back(it->second);
        }
        data_.helhel_[data_.Nhel_]  = helSign;
        data_.helrad_[data_.Nhel_]  = helix.helix().radius();
        data_.helrcen_[data_.Nhel_] = helix.helix().rcent();
        data_.helfcen_[data_.Nhel_] = helix.helix().fcent();
        data_.hellam_[data_.Nhel_]  = helix.helix().lambda();
        data_.helfz0_[data_.Nhel_]  = helix.helix().fz0();
        data_.heldzdt_[data_.Nhel_] = helix.helix().chi2dXY();   // the ntuple branch name is historical: it holds the helix chi2
        data_.helnhi_[data_.Nhel_]  = hhits.size();
        data_.helchi2_[data_.Nhel_] = helix.helix().chi2dZPhi();
        data_.helhits_.push_back(hhits);
        ++data_.Nhel_;
      }
    };
    fillHelices(Helicity::poshel,  1);
    fillHelices(Helicity::neghel, -1);
  }

}

DEFINE_ART_MODULE(mu2e::RobustMultiHelixFinder);
