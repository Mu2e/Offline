//
// GNNTrackFinder: GNN track finding on panel-level ComboHits (makePH), producing HelixSeeds for KinKal.
//
//   ComboHits -> graph (Δplane map) -> GNN (ONNX Runtime): hit class probabilities and edge scores
//   -> hit groups (score cuts, connected components) -> per group: TimeCluster, then RobustHelixFit
//   (circle fit, then φ-z fit for each helicity, best by φ-z residual) -> HelixSeed (HelixOK) -> KinKal.
//
// Replaces DeltaFinder, the time-cluster finders, the helix search of the helix finders and MergeHelices;
// reuses the helix fit (RobustHelixFit) and the RobustHelixFinder steps needed for a valid seed
// (fillFaceOrderedHits, updateT0, fillGoodHits; copied, as they are private to that module).
// The GNN and its graph definition come from tracking-studies/exatrkx/gnn (model.py, build_graphs.py).
// All candidates are passed on (design option 1); routing by helicity/direction to the KinKal fits is planned.
//
// Calo model (ONNX with 4 inputs, model.IGNCalo): CaloClusters are a second node type with hit -> cluster edges
// (windows CaloWindow, must match build_graphs.py). Each candidate gets the cluster with the largest summed
// hit-cluster score over its hits (edges with score >= MinCaloEdgeScore; sum >= MinCaloScoreSum): it is stored in
// the TimeCluster (so HelixSeed::caloCluster() and KinKal see it) and enters the t0 as in RobustHelixFinder::updateT0.
//
// Track hypotheses (Hypotheses, optional): one HelixSeedCollection per entry (instance name = Instance), e.g. De, Ue,
// Dmu, Umu for the KinKal fits KKDe, KKUe, KKDmu, KKUmu. The seeds are the same candidates and helices; only the
// seed t0 differs: time of flight with |pitch| signed by the hypothesis direction and the hypothesis beta.
// (RobustHelix::pitch() carries the helicity sign, not the direction, so the legacy t0 treats helicity -1 seeds,
// e.g. downstream e+, as upstream.) Without Hypotheses: one unnamed collection, legacy t0 (as before).
// KeepClasses: hits are kept when the summed probability of these node classes is >= MinHitProb (default {0}:
// e+- with p >= 20 MeV/c; add 3 for muons and other track-like particles).
//
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalSequence.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "Offline/DataProducts/inc/Helicity.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/Mu2eUtilities/inc/HelixTool.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/TrkGNN/inc/GNNHitGraph.hh"
#include "Offline/TrkReco/inc/RobustHelixFinderData.hh"
#include "Offline/TrkReco/inc/RobustHelixFit.hh"
#include "Offline/TrkReco/inc/TrkTimeCalculator.hh"

#include "TTree.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>

namespace mu2e {

  class GNNTrackFinder : public art::EDProducer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> chTag{Name("ComboHitCollection"), Comment("panel-level ComboHits (the GNN input)"), art::InputTag("makePH")};
      fhicl::Atom<std::string> onnxFile{Name("ModelFile"), Comment("exported GNN (ONNX), found with ConfigFileLookupPolicy")};
      fhicl::Atom<int> kmax{Name("MaxDeltaPlane"), Comment("graph: max |Δplane| of an edge"), 14};
      fhicl::Atom<float> maxPull{Name("MaxTimePull"), Comment("graph: max |Δt| / sqrt(tvar_i + tvar_j)"), 3.0};
      fhicl::Atom<float> tmax{Name("MaxDeltaT"), Comment("graph: time window for pairs (ns)"), 80.0};
      fhicl::Sequence<float> phiMax{Name("MaxDeltaPhi"), Comment("graph: max |Δφ| per |Δplane| (Δplane map; must match the training graphs)")};
      fhicl::Atom<float> minNodeProb{Name("MinHitProb"), Comment("keep hits with P(e+- p >= 20 MeV/c) >= this"), 0.7};
      fhicl::Atom<float> minEdgeScore{Name("MinEdgeScore"), Comment("join hits by edges with score >= this"), 0.9};
      fhicl::Atom<unsigned> minHits{Name("MinHits"), Comment("min ComboHits per candidate"), 10};
      fhicl::Atom<unsigned> minStrawHits{Name("MinStrawHits"), Comment("min straw hits per candidate"), 10};
      fhicl::Sequence<int> helicities{Name("Helicities"), Comment("helicities to fit; the best phi-z fit is kept"), std::vector<int>{1}};
      fhicl::Atom<bool> unwrapFZ{Name("UnwrapPhiZ"), Comment("replace the fitFZ lambda/fz0 by a fit on phi unwrapped along the candidate (no turn aliasing)"), true};
      fhicl::Atom<float> dzSegment{Name("UnwrapMaxDz"), Comment("max z gap (mm) between consecutive hits unwrapped directly"), 400.0};
      fhicl::Atom<float> minSegSpan{Name("UnwrapMinSegmentSpan"), Comment("min z span (mm) of a stretch used for the slope"), 150.0};
      fhicl::Table<RobustHelixFit::Config> helixFit{Name("HelixFitter"), Comment("RobustHelixFit configuration")};
      fhicl::Table<TrkTimeCalculator::Config> t0Calc{Name("T0Calculator"), Comment("t0 calculator")};
      fhicl::Atom<int> diag{Name("diagLevel"), Comment("1: per-event TTree with counts and timing"), 0};
      fhicl::Atom<art::InputTag> ccTag{Name("CaloClusterCollection"), Comment("CaloClusters (used only by a calo model)"), art::InputTag("CaloClusterMaker")};
      struct CaloWindow {
        fhicl::Atom<float> dtOffset{fhicl::Name("DtOffset"), fhicl::Comment("calo - tracker time offset (ns)"), -3.1};
        fhicl::Atom<float> dtA{fhicl::Name("DtIntercept"), fhicl::Comment("CE dt line at dz = 0 (ns)"), 4.4};
        fhicl::Atom<float> dtB{fhicl::Name("DtSlope"), fhicl::Comment("CE dt line slope (ns/m)"), 5.4};
        fhicl::Atom<float> dtLo{fhicl::Name("MinDtResidual"), fhicl::Comment("ns"), -15.0};
        fhicl::Atom<float> dtHi{fhicl::Name("MaxDtResidual"), fhicl::Comment("ns"), 20.0};
        fhicl::Atom<float> maxDPhi{fhicl::Name("MaxDeltaPhi"), fhicl::Comment("rad"), 1.6};
        fhicl::Atom<float> maxDxy{fhicl::Name("MaxDeltaXY"), fhicl::Comment("mm"), 700.0};
        fhicl::Atom<float> minE{fhicl::Name("MinEnergy"), fhicl::Comment("MeV"), 0.0};
      };
      fhicl::Table<CaloWindow> caloWindow{Name("CaloWindow"), Comment("hit -> cluster edges: must match the training graphs")};
      fhicl::Atom<float> minHCScore{Name("MinCaloEdgeScore"), Comment("hit-cluster edges counted for the candidate's cluster"), 0.5};
      fhicl::Atom<float> minHCSum{Name("MinCaloScoreSum"), Comment("min summed hit-cluster score to attach a cluster"), 3.0};
      fhicl::Atom<bool> useCaloT0{Name("UseCaloT0"), Comment("include the attached cluster's time in the seed t0"), true};
      fhicl::Sequence<unsigned> keepClasses{Name("KeepClasses"), Comment("node classes whose summed probability is compared to MinHitProb"), std::vector<unsigned>{0}};
      struct Hypothesis {
        fhicl::Atom<std::string> instance{fhicl::Name("Instance"), fhicl::Comment("HelixSeedCollection instance name")};
        fhicl::Atom<std::string> direction{fhicl::Name("Direction"), fhicl::Comment("downstream or upstream")};
        fhicl::Atom<double> beta{fhicl::Name("Beta"), fhicl::Comment("particle beta for the time of flight")};
        fhicl::Atom<bool> allHelicities{fhicl::Name("AllHelicities"), fhicl::Comment("seed every good helicity, not only the best (the fit charge follows helicity x direction)"), false};
      };
      fhicl::OptionalSequence<fhicl::Table<Hypothesis>> hypotheses{Name("Hypotheses"), Comment("one seed collection per hypothesis (absent: one unnamed collection, legacy t0)")};
    };
    using Parameters = art::EDProducer::Table<Config>;
    explicit GNNTrackFinder(const Parameters& conf);
    void beginJob() override;
    void beginRun(art::Run& run) override;
    void produce(art::Event& event) override;

  private:
    bool fillHits(ComboHitCollection const& chcol, std::vector<uint16_t> const& idx, RobustHelixFinderData& hd);
    // pitch: signed pitch used for the time of flight (legacy: helix().pitch(); hypotheses: see the header)
    void updateT0(RobustHelixFinderData& hd, CaloCluster const* cc, float pitch);
    void fillGoodHits(RobustHelixFinderData& hd);
    float phizResidual(RobustHelixFinderData const& hd) const;
    bool unwrapFZ(RobustHelixFinderData& hd) const;
    // hits (z, phi around the circle centre) sorted by z, phi unwrapped within stretches of consecutive hits < UnwrapMaxDz apart
    void stretches(RobustHelixFinderData const& hd, std::vector<std::pair<float, float>>& zp, std::vector<float>& phi,
                   std::vector<std::pair<size_t, size_t>>& seg) const;
    float stretchScore(RobustHelixFinderData const& hd) const;

    art::InputTag _chTag, _ccTag;
    GNNEdgeConfig _ecfg;
    GNNCaloConfig _ccfg;
    float _minHCScore, _minHCSum;
    bool _useCaloT0;
    std::vector<unsigned> _keepClasses;
    struct Hyp { std::string instance; float dir; float beta; bool allHel; };
    std::vector<Hyp> _hyps;
    double _calcBeta;  // StrawHitBeta of T0Calculator (the hypothesis beta is applied relative to it)
    const Calorimeter* _calo = nullptr;
    float _minNodeProb, _minEdgeScore;
    unsigned _minHits, _minStrawHits;
    std::vector<int> _helicities;
    bool _unwrap;
    float _dzSeg, _minSegSpan;
    std::unique_ptr<GNNInference> _gnn;
    RobustHelixFit _hfit;
    TrkTimeCalculator _ttcalc;
    ProditionsHandle<Tracker> _alignedTracker_h;
    const Tracker* _tracker = nullptr;
    StrawHitFlag _outlier{StrawHitFlag::outlier};
    int _diag;
    // diagnostics
    TTree* _tree = nullptr;
    TTree* _ctree = nullptr;  // one entry per candidate (TimeCluster)
    int _subrun = 0, _ctc = 0, _cnch = 0, _cnsh = 0, _cfilled = 0, _ccircle = 0, _cseed = 0;
    std::vector<int> _chelok;  // goodHelix per entry of Helicities
    float _cradius = 0;
    int _ccl = -1;          // attached cluster (index in the CaloClusterCollection), -1 none
    float _cclsum = 0;      // its summed hit-cluster score
    int _ncl = 0, _nhc = 0, _ncalo = 0;
    int _event = 0, _nhits = 0, _nedges = 0, _ncand = 0, _ncircle = 0, _nseed = 0;
    float _tgraph = 0, _tinfer = 0, _tfit = 0;
    // reused buffers
    std::vector<float> _x, _escore, _nprob, _pkeep, _xc, _hcscore, _clscore;
    std::vector<int64_t> _eidx, _hcidx;
  };

  GNNTrackFinder::GNNTrackFinder(const Parameters& conf) :
    art::EDProducer{conf},
    _chTag(conf().chTag()), _ccTag(conf().ccTag()),
    _minHCScore(conf().minHCScore()), _minHCSum(conf().minHCSum()), _useCaloT0(conf().useCaloT0()),
    _keepClasses(conf().keepClasses()), _calcBeta(conf().t0Calc().beta()),
    _minNodeProb(conf().minNodeProb()), _minEdgeScore(conf().minEdgeScore()),
    _minHits(conf().minHits()), _minStrawHits(conf().minStrawHits()),
    _helicities(conf().helicities()), _unwrap(conf().unwrapFZ()), _dzSeg(conf().dzSegment()), _minSegSpan(conf().minSegSpan()),
    _hfit(conf().helixFit()), _ttcalc(conf().t0Calc()), _diag(conf().diag()) {
    _ecfg.kmax = conf().kmax();
    _ecfg.maxPull = conf().maxPull();
    _ecfg.tmax = conf().tmax();
    _ecfg.phiMax = conf().phiMax();
    if (_ecfg.phiMax.size() <= size_t(_ecfg.kmax))
      throw cet::exception("GNNTrackFinder") << "MaxDeltaPhi needs an entry for each |Δplane| up to MaxDeltaPlane";
    ConfigFileLookupPolicy lookup;
    _gnn = std::make_unique<GNNInference>(lookup(conf().onnxFile()));
    auto const& cw = conf().caloWindow();
    _ccfg.dtOffset = cw.dtOffset(); _ccfg.dtA = cw.dtA(); _ccfg.dtB = cw.dtB(); _ccfg.dtLo = cw.dtLo(); _ccfg.dtHi = cw.dtHi();
    _ccfg.maxDPhi = cw.maxDPhi(); _ccfg.maxDxy = cw.maxDxy(); _ccfg.minE = cw.minE();
    if (_gnn->hasCalo()) consumes<CaloClusterCollection>(_ccTag);
    consumes<ComboHitCollection>(_chTag);
    if (_keepClasses.empty()) throw cet::exception("GNNTrackFinder") << "KeepClasses is empty";
    std::vector<Config::Hypothesis> hyps;
    conf().hypotheses(hyps);
    for (auto const& h : hyps) {
      const auto d = h.direction();
      if (d != "downstream" && d != "upstream")
        throw cet::exception("GNNTrackFinder") << "Hypotheses: Direction must be downstream or upstream, not " << d;
      if (h.beta() <= 0 || h.beta() > 1) throw cet::exception("GNNTrackFinder") << "Hypotheses: Beta out of range";
      _hyps.push_back({h.instance(), d == "downstream" ? 1.f : -1.f, float(h.beta()), h.allHelicities()});
    }
    produces<TimeClusterCollection>();
    if (_hyps.empty()) produces<HelixSeedCollection>();
    for (auto const& h : _hyps) produces<HelixSeedCollection>(h.instance);
  }

  void GNNTrackFinder::beginJob() {
    if (_diag > 0) {
      art::ServiceHandle<art::TFileService> tfs;
      _tree = tfs->make<TTree>("gnn", "GNNTrackFinder per-event diagnostics");
      _tree->Branch("event", &_event); _tree->Branch("nhits", &_nhits); _tree->Branch("nedges", &_nedges);
      _tree->Branch("ncand", &_ncand); _tree->Branch("ncircle", &_ncircle); _tree->Branch("nseed", &_nseed);
      _tree->Branch("tgraph", &_tgraph); _tree->Branch("tinfer", &_tinfer); _tree->Branch("tfit", &_tfit);
      _tree->Branch("ncl", &_ncl); _tree->Branch("nhc", &_nhc); _tree->Branch("ncalo", &_ncalo);
      _ctree = tfs->make<TTree>("cand", "GNNTrackFinder per-candidate helix fit status");
      _ctree->Branch("subrun", &_subrun); _ctree->Branch("event", &_event); _ctree->Branch("tc", &_ctc);
      _ctree->Branch("nch", &_cnch); _ctree->Branch("nsh", &_cnsh); _ctree->Branch("filled", &_cfilled);
      _ctree->Branch("circleOK", &_ccircle); _ctree->Branch("radius", &_cradius);
      _ctree->Branch("helixOK", &_chelok); _ctree->Branch("seed", &_cseed);
      _ctree->Branch("cl", &_ccl); _ctree->Branch("clsum", &_cclsum);
    }
  }

  void GNNTrackFinder::beginRun(art::Run&) {
    GeomHandle<Calorimeter> cal;
    _calo = cal.get();
    _hfit.setCalorimeter(_calo);
  }

  void GNNTrackFinder::produce(art::Event& event) {
    using clock = std::chrono::steady_clock;
    auto ms = [](auto a, auto b) { return std::chrono::duration<float, std::milli>(b - a).count(); };
    _tracker = _alignedTracker_h.getPtr(event.id()).get();
    _hfit.setTracker(_tracker);
    auto chH = event.getValidHandle<ComboHitCollection>(_chTag);
    auto const& chcol = *chH;
    auto tcs = std::make_unique<TimeClusterCollection>();
    // one output per hypothesis, or one unnamed (legacy)
    std::vector<std::unique_ptr<HelixSeedCollection>> hseeds(std::max<size_t>(1, _hyps.size()));
    for (auto& s : hseeds) s = std::make_unique<HelixSeedCollection>();
    auto tcpid = event.getProductID<TimeClusterCollection>();
    auto tcgetter = event.productGetter(tcpid);

    // 1. graph and GNN
    auto t0 = clock::now();
    gnnNodeFeatures(chcol, _x);
    gnnBuildEdges(chcol, _ecfg, _eidx);
    auto t1 = clock::now();
    size_t nclass = 0;
    art::Handle<CaloClusterCollection> ccH;
    _ncl = _nhc = _ncalo = 0;
    if (_gnn->hasCalo()) {
      ccH = event.getHandle<CaloClusterCollection>(_ccTag);
      _xc.clear();
      if (ccH.isValid()) gnnClusterFeatures(*ccH, *_calo, _xc);
      gnnBuildHCEdges(chcol, _xc, _ccfg, _hcidx);
      _ncl = _xc.size() / kGNNClusterFeatures; _nhc = _hcidx.size() / 2;
      t1 = clock::now();
      _gnn->run(_x, _eidx, _xc, _hcidx, _escore, _nprob, nclass, _hcscore, _clscore);
    } else {
      _gnn->run(_x, _eidx, _escore, _nprob, nclass);
    }
    auto t2 = clock::now();
    // hit -> (cluster, score) lists of the edges above MinCaloEdgeScore, for the candidates' cluster choice
    std::vector<std::vector<std::pair<uint32_t, float>>> hitcl;
    if (_nhc > 0) {
      hitcl.resize(chcol.size());
      for (int e = 0; e < _nhc; ++e)
        if (_hcscore[e] >= _minHCScore) hitcl[_hcidx[e]].emplace_back(_hcidx[_nhc + e], _hcscore[e]);
    }
    // hit filter: summed probability of the KeepClasses (passed to the grouping as a single class)
    const size_t nh = chcol.size();
    _pkeep.assign(nh, 0.f);
    for (auto c : _keepClasses) {
      if (c >= nclass) throw cet::exception("GNNTrackFinder") << "KeepClasses: class " << c << " but the model has " << nclass;
      for (size_t i = 0; i < nh; ++i) _pkeep[i] += _nprob[i * nclass + c];
    }
    auto groups = gnnGroupHits(nh, _eidx, _escore, _pkeep, nclass > 0 ? 1 : 0, _minNodeProb, _minEdgeScore, _minHits);

    // 2. per candidate: TimeCluster, helix fit, HelixSeed
    _ncircle = 0;
    _subrun = event.subRun(); _event = event.event();
    auto fillCand = [&](int filled, int circle, float radius, std::vector<int> const& hok, int seed) {
      if (!_ctree) return;
      _cfilled = filled; _ccircle = circle; _cradius = radius; _chelok = hok; _cseed = seed;
      _ctree->Fill();
    };
    for (auto const& g : groups) {
      TimeCluster tc;
      float tsum = 0, t2sum = 0;
      XYZVectorF psum;
      for (auto i : g) {
        tc._strawHitIdxs.push_back(i);
        tc._nsh += chcol[i].nStrawHits();
        tsum += chcol[i].correctedTime(); t2sum += chcol[i].correctedTime() * chcol[i].correctedTime();
        psum += chcol[i].pos();
      }
      if (tc._nsh < _minStrawHits) continue;
      const float n = g.size(), tmean = tsum / n;
      tc._t0._t0 = tmean;
      tc._t0._t0err = std::sqrt(std::max(0.f, t2sum / n - tmean * tmean) / n);
      tc._pos = psum / n;
      // calo cluster: largest summed hit-cluster score over the candidate's hits
      _ccl = -1; _cclsum = 0;
      CaloCluster const* cc = nullptr;
      if (!hitcl.empty()) {
        std::vector<float> sum(_ncl, 0.f);
        for (auto i : g) for (auto const& [k, s] : hitcl[i]) sum[k] += s;
        auto it = std::max_element(sum.begin(), sum.end());
        if (it != sum.end() && *it >= _minHCSum) {
          _ccl = it - sum.begin(); _cclsum = *it;
          tc._caloCluster = art::Ptr<CaloCluster>(ccH, _ccl);
          cc = &(*ccH)[_ccl];
          ++_ncalo;
        }
      }
      tcs->push_back(tc);
      art::Ptr<TimeCluster> tcptr(tcpid, tcs->size() - 1, tcgetter);
      _ctc = tcs->size() - 1; _cnch = g.size(); _cnsh = tc._nsh;

      RobustHelixFinderData base;
      base.clearTempVariables();
      if (!fillHits(chcol, g, base)) { fillCand(0, 0, 0, {}, 0); continue; }
      base._hseed._status.merge(TrkFitFlag::TPRHelix);
      base._hseed._status.merge(TrkFitFlag::hitsOK);
      base._hseed._hhits.setParent(chcol.parent());
      base._hseed._t0 = tc._t0;
      base._hseed._timeCluster = tcptr;
      // circle fit (helicity independent), then φ-z per helicity
      _hfit.fitCircle(base, false, false);
      if (!base._hseed._status.hasAnyProperty(TrkFitFlag::circleOK)) { fillCand(1, 0, base._hseed._helix.radius(), {}, 0); continue; }
      ++_ncircle;
      std::unique_ptr<RobustHelixFinderData> best;
      std::vector<std::unique_ptr<RobustHelixFinderData>> others;  // good fits of the other helicities
      float bestres = 1e9;
      std::vector<int> hok;
      for (int h : _helicities) {
        auto hd = std::make_unique<RobustHelixFinderData>(base);
        hd->_hseed._helix._helicity = Helicity(h);
        _hfit.fitFZ(*hd);
        // two lambda options: fitFZ (A) and the unwrapped fit (B); keep the good one with the better stretch score
        const bool okA = _hfit.goodHelix(hd->_hseed._helix);
        const float scoreA = okA ? stretchScore(*hd) : 1e9;
        if (_unwrap) {
          auto hb = std::make_unique<RobustHelixFinderData>(*hd);
          if (unwrapFZ(*hb) && _hfit.goodHelix(hb->_hseed._helix) && stretchScore(*hb) < scoreA) {
            hb->_hseed._status.merge(TrkFitFlag::phizOK);
            hd = std::move(hb);
          }
        }
        hok.push_back(_hfit.goodHelix(hd->_hseed._helix));
        if (!hok.back()) continue;
        hd->_hseed._status.merge(TrkFitFlag::helixOK);
        const float r = stretchScore(*hd);
        if (r < bestres) {
          bestres = r;
          if (best) others.push_back(std::move(best));
          best = std::move(hd);
        } else {
          others.push_back(std::move(hd));
        }
      }
      fillCand(1, 1, base._hseed._helix.radius(), hok, best != nullptr);
      if (!best) continue;
      CaloCluster const* tcc = _useCaloT0 ? cc : nullptr;
      if (_hyps.empty()) {
        updateT0(*best, tcc, best->_hseed.helix().pitch());
        fillGoodHits(*best);
        hseeds[0]->push_back(best->_hseed);
      } else {
        // same helix and hits; the t0 per hypothesis (fillGoodHits does not depend on t0).
        // AllHelicities hypotheses also get the other good helicities: KinKal sets the fit charge from
        // helicity x direction, so with only the best helicity an upstream e- (or a downstream e+) is never fit.
        fillGoodHits(*best);
        for (auto& o : others) fillGoodHits(*o);
        for (size_t k = 0; k < _hyps.size(); ++k) {
          auto seed = [&](RobustHelixFinderData& hd) {
            // time of flight z / (pitch * beta_calc * c) with pitch -> dir * |pitch| * beta_hyp / beta_calc
            updateT0(hd, tcc, _hyps[k].dir * std::fabs(hd._hseed.helix().pitch()) * _hyps[k].beta / _calcBeta);
            hseeds[k]->push_back(hd._hseed);
          };
          seed(*best);
          if (_hyps[k].allHel) for (auto& o : others) seed(*o);
        }
      }
    }
    auto t3 = clock::now();
    if (_tree) {
      _event = event.event(); _nhits = chcol.size(); _nedges = _escore.size();
      _ncand = groups.size(); _nseed = hseeds[0]->size();
      _tgraph = ms(t0, t1); _tinfer = ms(t1, t2); _tfit = ms(t2, t3);
      _tree->Fill();
    }
    event.put(std::move(tcs));
    if (_hyps.empty()) event.put(std::move(hseeds[0]));
    for (size_t k = 0; k < _hyps.size(); ++k) event.put(std::move(hseeds[k]), _hyps[k].instance);
  }

  // as RobustHelixFinder::fillFaceOrderedHits, from a list of hit indices instead of a TimeCluster;
  // no flag selection: the GNN replaces the DeltaFinder background flags
  bool GNNTrackFinder::fillHits(ComboHitCollection const& chcol, std::vector<uint16_t> const& idx, RobustHelixFinderData& hd) {
    ComboHitCollection ord;
    for (auto i : idx) ord.push_back(chcol[i]);
    std::sort(ord.begin(), ord.end(), [](ComboHit const& a, ComboHit const& b) {
      auto fa = a.strawId().uniqueFace(), fb = b.strawId().uniqueFace();
      return fa != fb ? fa < fb : a.strawId().uniquePanel() < b.strawId().uniquePanel(); });
    RobustHelixFinderData::ChannelID cx, co;
    int nsh = 0;
    for (auto const& ch : ord) {
      ComboHit hhit(ch);
      hhit._flag.clear(StrawHitFlag::resolvedphi);
      hd._chHitsToProcess.push_back(hhit);
      cx.Station = ch.strawId().station();
      cx.Plane = ch.strawId().plane() % 2;
      cx.Face = ch.strawId().face();
      cx.Panel = ch.strawId().panel();
      hd.orderID(&cx, &co);
      hd._chHitsWPos.push_back(XYWVec(hhit.pos(), co.Face, hhit.nStrawHits()));
      const int faceId = co.Face + co.Station * StrawId::_nfaces * FaceZ_t::kNPlanesPerStation;
      FaceZ_t* fz = &hd._oTracker[faceId];
      PanelZ_t* pz = &fz->panelZs[co.Panel];
      const int last = hd._chHitsToProcess.size();
      if (pz->idChBegin < 0) pz->idChBegin = last - 1;
      pz->idChEnd = last;
      if (fz->idChBegin < 0) fz->idChBegin = last - 1;
      fz->idChEnd = last;
      nsh += ch.nStrawHits();
    }
    hd._nFiltComboHits = ord.size();
    hd._nFiltStrawHits = nsh;
    return nsh >= int(_minStrawHits);
  }

  // as RobustHelixFinder::updateT0. The cluster is passed in: hseed.caloCluster() would dereference the
  // TimeCluster Ptr, whose collection is not in the event yet.
  void GNNTrackFinder::updateT0(RobustHelixFinderData& hd, CaloCluster const* cc, float pitch) {
    double sw = 0, swt = 0, swt2 = 0;
    unsigned n = 0;
    if (cc) {
      const double cw = std::pow(1.0 / _ttcalc.caloClusterTimeErr(), 2);
      const double t = _ttcalc.caloClusterTime(*cc, pitch);
      sw += cw; swt += cw * t; swt2 += cw * t * t; ++n;
    }
    const double w = std::pow(1.0 / _ttcalc.strawHitTimeErr(), 2);
    for (auto const& hit : hd._chHitsToProcess) {
      if (hit._flag.hasAnyProperty(_outlier)) continue;
      const double t = _ttcalc.comboHitTime(hit, pitch);
      sw += w; swt += w * t; swt2 += w * t * t; ++n;
    }
    if (sw > 0) {
      const double mean = swt / sw;
      hd._hseed._t0._t0 = mean;
      hd._hseed._t0._t0err = std::sqrt(std::max(0.0, swt2 / sw - mean * mean) / n);
    }
  }

  // as RobustHelixFinder::fillGoodHits
  void GNNTrackFinder::fillGoodHits(RobustHelixFinderData& hd) {
    for (auto const& hit : hd._chHitsToProcess)
      if (!hit._flag.hasAnyProperty(_outlier)) hd._hseed._hhits.push_back(hit);
    hd._hseed._eDepAvg = hd._hseed._hhits.eDepAvg();
    HelixTool ht(&hd._hseed, _tracker);
    float slope(0), slopeErr(0), chi2ndof(0);
    ht.dirOfProp(slope, slopeErr, chi2ndof);
    hd._hseed._recoDir._slope = slope;
    hd._hseed._recoDir._slopeErr = slopeErr;
    hd._hseed._recoDir._chi2ndof = chi2ndof;
  }

  // phi-z fit without turn aliasing, using that the candidate's hits all belong to one track:
  // hits sorted by z; phi around the circle centre unwrapped hit by hit within stretches whose consecutive
  // hits are < UnwrapMaxDz apart (less than half a turn); the slope of the long stretches gives 1/lambda,
  // which fixes the number of turns across the gaps between stretches; then a straight-line fit of all hits.
  // The sign of lambda must agree with the helicity. Returns false (fitFZ result kept) if it cannot be done.
  bool GNNTrackFinder::unwrapFZ(RobustHelixFinderData& hd) const {
    auto& h = hd._hseed._helix;
    std::vector<std::pair<float, float>> zp;
    std::vector<float> phi;
    std::vector<std::pair<size_t, size_t>> seg;
    stretches(hd, zp, phi, seg);
    if (zp.size() < 5) return false;
    // slope from the stretches long enough, weighted by span^2
    auto linfit = [&](size_t i0, size_t i1, double& slope, double& icpt) {
      double n = 0, sz = 0, sp = 0, szz = 0, szp = 0;
      for (size_t i = i0; i < i1; ++i) { n += 1; sz += zp[i].first; sp += phi[i]; szz += zp[i].first * zp[i].first; szp += zp[i].first * phi[i]; }
      const double d = n * szz - sz * sz;
      if (n < 2 || d <= 0) return false;
      slope = (n * szp - sz * sp) / d; icpt = (sp - slope * sz) / n;
      return true;
    };
    double sw = 0, sws = 0;
    for (auto const& [i0, i1] : seg) {
      const float span = zp[i1 - 1].first - zp[i0].first;
      double sl, ic;
      if (i1 - i0 >= 3 && span >= _minSegSpan && linfit(i0, i1, sl, ic)) { sw += span * span; sws += span * span * sl; }
    }
    if (sw <= 0) return false;
    const double s0 = sws / sw;
    // connect stretches: whole turns across the gaps predicted by s0
    for (size_t k = 1; k < seg.size(); ++k) {
      const size_t prev = seg[k - 1].second - 1, first = seg[k].first;
      const double pred = phi[prev] + s0 * (zp[first].first - zp[prev].first);
      const double shift = 2 * M_PI * std::round((pred - phi[first]) / (2 * M_PI));
      for (size_t i = first; i < seg[k].second; ++i) phi[i] += shift;
    }
    double slope, icpt;
    if (!linfit(0, zp.size(), slope, icpt) || slope == 0) return false;
    const float lambda = 1.0 / slope;
    if (h.helicity().value() * lambda <= 0) return false;  // inconsistent with the helicity being fitted
    h._lambda = lambda;
    h._fz0 = std::remainder(float(icpt), float(2 * M_PI));
    return true;
  }

  void GNNTrackFinder::stretches(RobustHelixFinderData const& hd, std::vector<std::pair<float, float>>& zp, std::vector<float>& phi,
                                 std::vector<std::pair<size_t, size_t>>& seg) const {
    auto const& h = hd._hseed._helix;
    zp.clear(); phi.clear(); seg.clear();
    for (auto const& hit : hd._chHitsToProcess) {
      if (hit._flag.hasAnyProperty(_outlier)) continue;
      zp.emplace_back(hit.pos().z(), std::atan2(hit.pos().y() - h.centery(), hit.pos().x() - h.centerx()));
    }
    if (zp.empty()) return;
    std::sort(zp.begin(), zp.end());
    phi.resize(zp.size());
    phi[0] = zp[0].second;
    size_t b = 0;
    for (size_t i = 1; i <= zp.size(); ++i) {
      if (i == zp.size() || zp[i].first - zp[i - 1].first > _dzSeg) { seg.emplace_back(b, i); b = i; if (i < zp.size()) phi[i] = zp[i].second; continue; }
      phi[i] = phi[i - 1] + std::remainder(zp[i].second - zp[i - 1].second, float(2 * M_PI));
    }
  }

  // median |phi residual| with phi unwrapped within each stretch and one whole-turn offset per stretch:
  // unlike residuals modulo 2 pi, this penalises a lambda with the wrong number of turns (wrong slope in a stretch)
  float GNNTrackFinder::stretchScore(RobustHelixFinderData const& hd) const {
    auto const& h = hd._hseed._helix;
    if (h.lambda() == 0) return 1e9;
    std::vector<std::pair<float, float>> zp;
    std::vector<float> phi;
    std::vector<std::pair<size_t, size_t>> seg;
    stretches(hd, zp, phi, seg);
    std::vector<float> res, d;
    for (auto const& [i0, i1] : seg) {
      d.clear();
      for (size_t i = i0; i < i1; ++i) d.push_back(phi[i] - h.circleAzimuth(zp[i].first));
      std::vector<float> dd(d);
      std::nth_element(dd.begin(), dd.begin() + dd.size() / 2, dd.end());
      const float off = 2 * M_PI * std::round(dd[dd.size() / 2] / (2 * M_PI));
      for (float x : d) res.push_back(std::fabs(x - off));
    }
    if (res.empty()) return 1e9;
    std::nth_element(res.begin(), res.begin() + res.size() / 2, res.end());
    return res[res.size() / 2];
  }

  // median |φ residual| of the non-outlier hits around the helix, to choose the helicity
  float GNNTrackFinder::phizResidual(RobustHelixFinderData const& hd) const {
    auto const& h = hd._hseed._helix;
    std::vector<float> r;
    for (auto const& hit : hd._chHitsToProcess) {
      if (hit._flag.hasAnyProperty(_outlier)) continue;
      const float phi = std::atan2(hit.pos().y() - h.centery(), hit.pos().x() - h.centerx());
      const float d = std::remainder(phi - h.circleAzimuth(hit.pos().z()), float(2 * M_PI));
      r.push_back(std::fabs(d));
    }
    if (r.empty()) return 1e9;
    std::nth_element(r.begin(), r.begin() + r.size() / 2, r.end());
    return r[r.size() / 2];
  }
}

DEFINE_ART_MODULE(mu2e::GNNTrackFinder)
