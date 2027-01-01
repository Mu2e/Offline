///////////////////////////////////////////////////////////////////////////////
// GNNHelixFinder: machine-learning helix pattern recognition for the trigger.
//
// Consumes time clusters and the combo hits they index and produces HelixSeeds; it is an opt-in
// alternative to AgnosticHelixFinder (APR) and writes the same data product, so the output can be
// merged (MergeHelices) and fitted (KinematicLineFit / KalSeedFit) by the unchanged downstream modules.
//
// Algorithm (per time cluster; the code is in TrkPatRec/inc/GNNHelixFinderCore.hh):
//   1. Graph: nodes are the combo hits of the cluster, edges connect hits in nearby tracker planes
//      (plane distance <= max_dplane of the weights file) that are compatible in phi. Node features are
//      position, time relative to the cluster t0, energy deposit, number of straw hits, resolutions, ...;
//      edge features are dz, dphi, dr, dt, ... (see loadNetwork for the full list).
//   2. An interaction network (2-layer MLP encoders, n_iter message-passing iterations with LayerNorm and ReLU,
//      sigmoid edge-score head) gives every edge the probability that both hits belong to the same track.
//   3. Edges with score above the threshold are joined with union-find into fragments (candidates).
//   4. Fragments are merged greedily when a joint circle + phi-z fit (with a (0,0) target pseudo-point) is
//      good; each merged candidate gets a final helix fit (circle: Kasa + Gauss-Newton, phi-z with 2pi
//      resolution), optionally refitted through the target point if the transverse impact parameter is large.
//   5. Optional grow pass: every candidate and every leftover fragment is used as a seed of a fit followed by
//      a hit attachment from the whole cluster; the grown candidates supersede the ones they contain.
//   6. Each fitted candidate becomes a HelixSeed (hit phi, t0 from a t-z fit, propagation direction from the
//      t-z slope as in AgnosticHelixFinder).
//
// Weights file (text, ConfigFileLookupPolicy, e.g. "Offline/TrkPatRec/data/GNNHelixFinder_h32i4.weights.txt"):
//   line 1 "HELIXML_IN 1" (only a format identifier, historical name); '#' lines are comments; "key value ..." lines "model" (architecture), "graph"
//   (feature scales, max_dplane, background-flag bit), "tracking" (default thresholds and fit settings), the node
//   and edge feature name lists (checked against the C++ implementation), then one "tensor <name> <ndim> <shape>"
//   line per tensor followed by its values in row-major order. The file is written by the training scripts in
//   the MLTrain branch (GNNHelixFinder training package, export_weights.py), not by Offline code.
//
// The default edge threshold, minimum hits, merge settings, ... come from the weights file; the fhicl
// parameters below override them. No external ML library is used: the network is evaluated with the plain C++
// kernels of GNNHelixFinderCore.hh, and the result does not depend on the CPU.
///////////////////////////////////////////////////////////////////////////////

// art
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
// Offline
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "Offline/Mu2eUtilities/inc/LsqSums2.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/HelixRecoDir.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/RecoDataProducts/inc/TrkFitDirection.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "Offline/TrkPatRec/inc/GNNHelixFinderCore.hh"
// C++
#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace mu2e {

  // second pass behind the fragment merge (TrackConfig::Grow in GNNHelixFinderCore.hh)
  struct GNNHelixGrowConfig {
    using Name = fhicl::Name;
    using Comment = fhicl::Comment;
    fhicl::Atom<bool> enable {Name("enable"), Comment("grow every merged candidate and every leftover fragment by a seed fit + hit attachment"), false};
    fhicl::Atom<int> seedMinHits {Name("seedMinHits"), Comment("smallest pre-merge fragment used as a seed"), 3};
    fhicl::Atom<int> minHits {Name("minHits"), Comment("smallest accepted grown candidate"), 6};
    fhicl::Atom<int> iterations {Name("iterations"), Comment("fit/attach iterations after the first"), 2};
    fhicl::Atom<double> attachPullCircle {Name("attachPullCircle"), Comment("attach hits with circle pull below this"), 3.};
    fhicl::Atom<double> attachPullPhiZ {Name("attachPullPhiZ"), Comment("attach hits with phi-z pull below this"), 3.};
    fhicl::Atom<double> attachTimeWindow {Name("attachTimeWindow"), Comment("attach hits within this |t - median seed t| (ns)"), 40.};
    fhicl::Atom<double> maxChi2XY {Name("maxChi2XY"), Comment("circle chi2/ndf limit of the grown fit"), 5.};
    fhicl::Atom<double> maxChi2ZPhi {Name("maxChi2ZPhi"), Comment("phi-z chi2/ndf limit of the grown fit"), 5.};
    fhicl::Atom<double> minUsedFrac {Name("minUsedFrac"), Comment("minimum fraction of the grown hits kept by the fit"), 0.8};
    fhicl::Atom<double> overlap {Name("overlap"), Comment("drop a grown candidate sharing at least this fraction of its hits with a larger one"), 0.5};
    fhicl::Atom<double> targetSigma {Name("targetSigma"), Comment("sigma (mm) of the (0,0) pseudo-point of the seed fits"), 100.};
    fhicl::Atom<int> newMinHits {Name("newMinHits"), Comment("stricter minimum hits of grown candidates containing no merged candidate; <= 0: as minHits"), 0};
    fhicl::Atom<double> newMaxChi2XY {Name("newMaxChi2XY"), Comment("stricter circle chi2/ndf limit of such new candidates; <= 0: as maxChi2XY"), 0.};
    fhicl::Atom<double> newMaxChi2ZPhi {Name("newMaxChi2ZPhi"), Comment("stricter phi-z chi2/ndf limit of such new candidates; <= 0: as maxChi2ZPhi"), 0.};
  };

  class GNNHelixFinder : public art::EDProducer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> chTag {Name("comboHitTag"), Comment("combo hit collection")};
      fhicl::Atom<art::InputTag> tcTag {Name("timeClusterTag"), Comment("time cluster collection (indices into the combo hit collection)")};
      fhicl::Atom<std::string> weightsFile {Name("weightsFile"), Comment("network weights file, e.g. Offline/TrkPatRec/data/GNNHelixFinder_h32i4.weights.txt (ConfigFileLookupPolicy)")};
      fhicl::OptionalAtom<double> edgeThreshold {Name("edgeThreshold"), Comment("override the edge score threshold of the weights file")};
      fhicl::OptionalAtom<int> minHits {Name("minHits"), Comment("override the minimum number of combo hits of a helix")};
      fhicl::OptionalAtom<int> minFragmentHits {Name("minFragmentHits"), Comment("override the minimum number of hits of a fragment before merging")};
      fhicl::OptionalAtom<double> mergeChi2 {Name("mergeChi2"), Comment("override the fragment merging chi2/ndf cut")};
      fhicl::OptionalAtom<double> mergeMinUsedFrac {Name("mergeMinUsedFrac"), Comment("override the minimum fraction of the joint-fit candidate's hits that a merged fit must keep; lower accepts more merges")};
      fhicl::Atom<double> targetRefitD0 {Name("targetRefitD0"), Comment("refit through the (0,0) target point if the fit fails or |d0| (mm) exceeds this; <= 0: off"), 0.};
      fhicl::Atom<double> targetRefitSigma {Name("targetRefitSigma"), Comment("sigma (mm) of the target pseudo-point in the refit"), 30.};
      fhicl::Atom<double> targetRefitChi2 {Name("targetRefitChi2"), Comment("keep the refit only if both chi2/ndf are below this"), 3.};
      fhicl::Atom<int> targetRefitMaxLoss {Name("targetRefitMaxLoss"), Comment("accept the target refit only if it uses at least (seed-fit hits - this) combo hits"), 0};
      fhicl::Atom<int> maxHitsPerTC {Name("maxHitsPerTC"), Comment("skip time clusters with more combo hits than this; <= 0: no limit"), 0};
      fhicl::Atom<double> maxAbsLambda {Name("maxAbsLambda"), Comment("drop helices with |lambda| (mm, helix fit dz/dphi, as in HelixFilter) above this")};
      fhicl::Atom<double> maxEDepAvg {Name("maxEDepAvg"), Comment("drop helices with an average edep (MeV) above this"), 1.e9};
      fhicl::Atom<double> tzSlopeSigThresh {Name("tzSlopeSigThresh"), Comment("propagation direction ambiguous if the t-z slope significance is below this"), 5.0};
      fhicl::Sequence<std::string> validHelixDirections {Name("validHelixDirections"), Comment("only save helices with these propagation directions"),
                                                        std::vector<std::string>{"downstream", "upstream", "unknown"}};
      fhicl::Table<GNNHelixGrowConfig> growPass {Name("growPass")};
    };
    using Parameters = art::EDProducer::Table<Config>;
    explicit GNNHelixFinder(const Parameters& conf);
    void produce(art::Event& event) override;
    void endJob() override;

  private:
    art::InputTag _chTag, _tcTag;
    gnnhelix::Network _net;
    gnnhelix::TrackConfig _tc;
    gnnhelix::Workspace _ws;
    gnnhelix::Graph _g;
    std::vector<gnnhelix::HitIn> _hin;
    std::vector<gnnhelix::Candidate> _cands;
    int _maxHits;
    double _maxAbsLambda, _maxEDepAvg, _tzSig;
    std::vector<TrkFitDirection::FitDirection> _validDirs;
    long _nEvt = 0, _nTC = 0, _nTCProc = 0, _nHelix = 0, _nNoFit = 0, _nLambda = 0;
  };

  GNNHelixFinder::GNNHelixFinder(const Parameters& conf) :
    art::EDProducer{conf}, _chTag(conf().chTag()), _tcTag(conf().tcTag()), _maxHits(conf().maxHitsPerTC()),
    _maxAbsLambda(conf().maxAbsLambda()), _maxEDepAvg(conf().maxEDepAvg()), _tzSig(conf().tzSlopeSigThresh()) {
    ConfigFileLookupPolicy resolve;
    const std::string fn = resolve(conf().weightsFile());
    _net = gnnhelix::loadNetwork(fn);
    _tc = _net.tc;
    double v = 0.; int iv = 0;
    if (conf().edgeThreshold(v)) _tc.thr = v;
    if (conf().mergeChi2(v)) _tc.merge_chi2 = v;
    if (conf().mergeMinUsedFrac(v)) _tc.merge_min_used_frac = v;
    if (conf().minHits(iv)) _tc.min_hits = iv;
    if (conf().minFragmentHits(iv)) _tc.min_frag = iv;
    _tc.fit.min_hits = _tc.min_hits;
    _ws.nodeScores = _tc.node_thr >= 0.;  // node scores are only used by the node threshold of the weights file
    _tc.fit.target_refit_d0 = conf().targetRefitD0();
    _tc.fit.target_refit_sigma = conf().targetRefitSigma();
    _tc.fit.target_refit_chi2 = conf().targetRefitChi2();
    _tc.fit.target_refit_max_loss = conf().targetRefitMaxLoss();
    {
      const auto& g = conf().growPass;
      auto& G = _tc.grow;
      G.on = g().enable(); G.seed_min = g().seedMinHits(); G.min_hits = g().minHits(); G.iters = g().iterations();
      G.kc = g().attachPullCircle(); G.kz = g().attachPullPhiZ(); G.tw = g().attachTimeWindow();
      G.chi_xy = g().maxChi2XY(); G.chi_zp = g().maxChi2ZPhi(); G.used_frac = g().minUsedFrac(); G.overlap = g().overlap();
      G.sigma_target = g().targetSigma(); G.new_min_hits = g().newMinHits(); G.new_chi_xy = g().newMaxChi2XY(); G.new_chi_zp = g().newMaxChi2ZPhi();
    }
    for (const auto& s : conf().validHelixDirections()) _validDirs.push_back(TrkFitDirection::fitDirectionFromName(s));
    consumes<ComboHitCollection>(_chTag);
    consumes<TimeClusterCollection>(_tcTag);
    produces<HelixSeedCollection>();
    mf::LogInfo("GNNHelixFinder") << "weights " << fn << ": hidden " << _net.hidden << ", " << _net.n_iter << " iterations; edge thr " << _tc.thr
                                 << ", min hits " << _tc.min_hits << ", min fragment " << _tc.min_frag << ", merge chi2 " << _tc.merge_chi2
                                 << ", merge min used frac " << _tc.merge_min_used_frac << ", grow pass " << (_tc.grow.on ? "on" : "off")
                                 << ", target refit d0 " << _tc.fit.target_refit_d0 << ", max dplane " << _net.gc.max_dplane;
  }

  void GNNHelixFinder::produce(art::Event& event) {
    auto hsColl = std::make_unique<HelixSeedCollection>();
    auto chH = event.getValidHandle<ComboHitCollection>(_chTag);
    const ComboHitCollection& chcol = *chH;
    auto tcH = event.getValidHandle<TimeClusterCollection>(_tcTag);
    ++_nEvt;
    const TimeClusterCollection& tcs = *tcH;
    constexpr double twopi = 2. * M_PI;
    for (size_t itc = 0; itc < tcs.size(); ++itc) {
      const TimeCluster& tc = tcs[itc];
      ++_nTC;
      std::vector<int> idx;
      idx.reserve(tc.hits().size());
      bool badIndex = false;
      for (auto i : tc.hits()) {
        if (i < chcol.size()) idx.push_back((int)i);
        else { badIndex = true; break; }
      }
      if (badIndex) {  // the time clusters do not index this combo hit collection: skip rather than use the wrong hits
        mf::LogError("GNNHelixFinder") << "time cluster " << itc << " of " << _tcTag << " has a hit index beyond the size ("
                                       << chcol.size() << ") of the combo hit collection " << _chTag << ": cluster skipped";
        continue;
      }
      std::sort(idx.begin(), idx.end());  // ascending combo hit index, duplicates removed
      idx.erase(std::unique(idx.begin(), idx.end()), idx.end());
      const int n = (int)idx.size();
      if (n < std::max(_tc.min_hits, 3)) continue;
      if (_maxHits > 0 && n > _maxHits) continue;
      ++_nTCProc;
      _hin.resize(n);
      for (int k = 0; k < n; ++k) {
        const ComboHit& h = chcol[idx[k]];
        auto& o = _hin[k];
        o.x = h.pos().x(); o.y = h.pos().y(); o.z = h.pos().z(); o.t = h.time(); o.edep = h.energyDep();
        o.ures = h.wireRes(); o.vres = h.transRes(); o.ux = h.uDir2D().x(); o.uy = h.uDir2D().y();
        o.nsh = h.nStrawHits(); o.plane = h.strawId().plane(); o.face = h.strawId().face();
        o.bkg = _net.gc.bkg_bit >= 0 && h.flag().hasAnyProperty(StrawHitFlag(static_cast<StrawHitFlagDetail::bit_type>(_net.gc.bkg_bit)));
      }
      const float t0 = tc.t0().t0();
      gnnhelix::buildGraph(_hin.data(), n, t0, _net.gc, _g);
      gnnhelix::findHelices(_net, _g, _ws, _tc, _cands);
      for (const auto& c : _cands) {
        if (!c.hasFit) { ++_nNoFit; continue; }
        const auto& f = c.fit;
        HelixSeed hseed;
        hseed._timeCluster = art::Ptr<TimeCluster>(tcH, itc);
        hseed._hhits.setParent(chcol.parent());
        double fz0 = std::fmod(f.fz0, twopi);
        if (fz0 > M_PI) fz0 -= twopi; else if (fz0 < -M_PI) fz0 += twopi;
        ::LsqSums2 tfit;
        for (size_t q = 0; q < c.nodes.size(); ++q) {
          const ComboHit& src = chcol[idx[c.nodes[q]]];
          ComboHit hh(src);
          const double ph = std::atan2(src.pos().y() - f.yc, src.pos().x() - f.xc);
          const double pred = fz0 + src.pos().z() / f.lam;
          hh._hphi = ph + twopi * std::nearbyint((pred - ph) / twopi);
          if (!f.used[q]) hh._flag.merge(StrawHitFlag::outlier);
          else tfit.addPoint(src.pos().z(), src.correctedTime(), 1. / (src.timeRes() * src.timeRes()));
          hseed._hhits.push_back(hh);
        }
        // t0 as AgnosticHelixFinder: t(z = 0) from a linear fit of the corrected hit times vs z
        const double ty = tfit.y0(), tye = tfit.y0Err();
        hseed._t0 = (tfit.qn() >= 2 && std::isfinite(ty) && std::isfinite(tye)) ? TrkT0(ty, tye) : tc._t0;
        hseed._helix._fz0 = fz0;
        hseed._helix._rcent = std::hypot(f.xc, f.yc);
        hseed._helix._fcent = std::atan2(f.yc, f.xc);
        hseed._helix._radius = f.R;
        hseed._helix._lambda = f.lam;
        hseed._helix._helicity = f.lam > 0 ? Helicity::poshel : Helicity::neghel;
        hseed._helix._chi2dXY = f.chi2xy;
        hseed._helix._chi2dZPhi = f.chi2zphi;
        hseed._status.merge(TrkFitFlag::hitsOK);
        hseed._status.merge(TrkFitFlag::circleOK);
        hseed._status.merge(TrkFitFlag::phizOK);
        hseed._status.merge(TrkFitFlag::helixOK);
        if (std::fabs(f.lam) > _maxAbsLambda) { ++_nLambda; continue; }
        hseed._eDepAvg = hseed._hhits.eDepAvg();
        if (hseed._eDepAvg > _maxEDepAvg) continue;
        // propagation direction from the t-z slope of the non-outlier hits (HelixTool::dirOfProp)
        ::LsqSums2 dtdz;
        for (const auto& hh : hseed._hhits)
          if (!hh._flag.hasAnyProperty(StrawHitFlag::outlier)) dtdz.addPoint(hh.pos().z(), hh.correctedTime(), 1. / hh.timeVar());
        hseed._recoDir = HelixRecoDir(dtdz.dydx(), dtdz.dydxErr(), dtdz.chi2Dof());
        hseed._propDir = hseed._recoDir.predictDirection(_tzSig);
        if (std::find(_validDirs.begin(), _validDirs.end(), hseed._propDir) == _validDirs.end()) continue;
        hsColl->emplace_back(std::move(hseed));
        ++_nHelix;
      }
    }
    event.put(std::move(hsColl));
  }

  void GNNHelixFinder::endJob() {
    mf::LogInfo("GNNHelixFinder") << "events " << _nEvt << ", time clusters " << _nTC << " (processed " << _nTCProc << "), helices " << _nHelix
                                 << " (candidates without a fit: " << _nNoFit << ", rejected by maxAbsLambda: " << _nLambda << ")";
  }

}  // namespace mu2e

DEFINE_ART_MODULE(mu2e::GNNHelixFinder)
