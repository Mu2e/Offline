//
// KalSeedTruthCompare: compare KinKal track collections (e.g. KKDe from the standard chain and KKDeGNN from
// GNNTrackFinder) against MC truth on the same events.
//
// Truth: each panel-level ComboHit (makePH) gets the dominant SimParticle (largest ionization energy over the
// StrawGasSteps that fired its straws), as in ComboHitDump. A reconstructable CE (definition (a) of the GNN
// study) is an e- with creation code mu2eCeMinusEndpoint/LeadingLog, >= MinDownHits downstream (pz > 0)
// ComboHits and |p| > MinPFront at the tracker-front virtual detector.
// Tracks: each KalSeed's active straw hits are matched to SimParticles through the StrawDigiMCs (the straw hit
// index is the StrawDigiMC index). Purity = fraction of active straw hits from the dominant particle;
// completeness = its active straw hits / its downstream straw hits. Matched when both >= 0.5.
// Calo: each KalSeed's CaloCluster is matched through CaloClusterMCTruthAssn (particle with the largest deposit);
// cl_same = that particle is the track's dominant particle.
// Trees: "ce" (one entry per reconstructable CE, with per-collection results) and "trk" (one entry per KalSeed).
//
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "Offline/DataProducts/inc/VirtualDetectorId.hh"
#include "Offline/MCDataProducts/inc/CaloClusterMC.hh"
#include "Offline/MCDataProducts/inc/CaloMCTruthAssns.hh"
#include "Offline/MCDataProducts/inc/ProcessCode.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"

#include "TTree.h"

#include <map>
#include <set>

namespace mu2e {

  class KalSeedTruthCompare : public art::EDAnalyzer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Sequence<std::string> ksTags{Name("KalSeedCollections"), Comment("KalSeed collections to compare")};
      fhicl::Atom<art::InputTag> chTag{Name("ComboHitCollection"), Comment("panel-level hits for the CE definition"), art::InputTag("makePH")};
      fhicl::Atom<art::InputTag> sdmcTag{Name("StrawDigiMCCollection"), Comment(""), art::InputTag("compressDigiMCs")};
      fhicl::Atom<art::InputTag> vdTag{Name("VDStepPointMCs"), Comment(""), art::InputTag("compressDigiMCs:virtualdetector")};
      fhicl::Atom<unsigned> minDown{Name("MinDownHits"), Comment("reconstructable CE: min downstream ComboHits"), 15};
      fhicl::Atom<std::string> clmcTag{Name("CaloClusterMCTag"), Comment("CaloCluster -> CaloClusterMC Assns (empty: no calo truth)"), "CaloClusterTruthMatch"};
      fhicl::Atom<float> minPFront{Name("MinPFront"), Comment("reconstructable CE: min |p| at tracker front"), 90.0};
    };
    using Parameters = art::EDAnalyzer::Table<Config>;
    explicit KalSeedTruthCompare(const Parameters& conf);
    void beginJob() override;
    void analyze(const art::Event& event) override;

  private:
    using SPP = art::Ptr<SimParticle>;
    std::vector<std::string> _ksTags;
    art::InputTag _chTag, _sdmcTag, _vdTag;
    std::string _clmcTag;
    unsigned _minDown;
    float _minPFront;
    TTree *_ce = nullptr, *_trk = nullptr;
    // ce tree
    int _run, _subrun, _event, _cendown, _censh;
    float _pfront, _tfront;
    std::vector<int> _found, _nmatch, _nactive;
    std::vector<float> _pfit, _fitcon, _purity, _compl;
    std::vector<int> _hascl, _clsame;
    int _cecl;  // the CE has a cluster it dominates
    float _ceclE;
    // trk tree
    int _coll, _tnactive, _tpdg, _tproc, _tisce, _tmatched;
    float _tp, _tfitcon, _tpurity, _tcompl, _tptrue;
    int _thascl, _tclsame, _tclce;
    float _tcle, _tt0;
  };

  KalSeedTruthCompare::KalSeedTruthCompare(const Parameters& conf) :
    art::EDAnalyzer{conf}, _ksTags(conf().ksTags()), _chTag(conf().chTag()), _sdmcTag(conf().sdmcTag()),
    _vdTag(conf().vdTag()), _clmcTag(conf().clmcTag()), _minDown(conf().minDown()), _minPFront(conf().minPFront()) {}

  void KalSeedTruthCompare::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    const size_t n = _ksTags.size();
    _found.resize(n); _nmatch.resize(n); _nactive.resize(n); _pfit.resize(n); _fitcon.resize(n); _purity.resize(n); _compl.resize(n); _hascl.resize(n); _clsame.resize(n);
    _ce = tfs->make<TTree>("ce", "reconstructable CEs and the best matching track per collection");
    _ce->Branch("run", &_run); _ce->Branch("subrun", &_subrun); _ce->Branch("event", &_event);
    _ce->Branch("pfront", &_pfront); _ce->Branch("tfront", &_tfront);
    _ce->Branch("ndown", &_cendown); _ce->Branch("nsh_down", &_censh);
    _ce->Branch("cecl", &_cecl); _ce->Branch("cecl_e", &_ceclE);
    for (size_t i = 0; i < n; ++i) {
      auto b = [&](const char* v, auto* a) { _ce->Branch((_ksTags[i] + "_" + v).c_str(), a); };
      b("found", &_found[i]); b("nmatch", &_nmatch[i]); b("nactive", &_nactive[i]);
      b("p", &_pfit[i]); b("fitcon", &_fitcon[i]); b("purity", &_purity[i]); b("compl", &_compl[i]);
      b("hascl", &_hascl[i]); b("clsame", &_clsame[i]);
    }
    _trk = tfs->make<TTree>("trk", "every KalSeed with its truth match");
    _trk->Branch("run", &_run); _trk->Branch("subrun", &_subrun); _trk->Branch("event", &_event);
    _trk->Branch("coll", &_coll); _trk->Branch("p", &_tp); _trk->Branch("fitcon", &_tfitcon); _trk->Branch("nactive", &_tnactive);
    _trk->Branch("pdg", &_tpdg); _trk->Branch("proc", &_tproc); _trk->Branch("isce", &_tisce);
    _trk->Branch("purity", &_tpurity); _trk->Branch("compl", &_tcompl); _trk->Branch("matched", &_tmatched);
    _trk->Branch("ptrue", &_tptrue); _trk->Branch("t0", &_tt0);
    _trk->Branch("hascl", &_thascl); _trk->Branch("cl_e", &_tcle); _trk->Branch("cl_same", &_tclsame); _trk->Branch("cl_ce", &_tclce);
  }

  void KalSeedTruthCompare::analyze(const art::Event& event) {
    _run = event.run(); _subrun = event.subRun(); _event = event.event();
    auto const& sdmcs = *event.getValidHandle<StrawDigiMCCollection>(_sdmcTag);
    auto const& chcol = *event.getValidHandle<ComboHitCollection>(_chTag);

    // straw level: particle of the early-end step and whether it is downstream-going
    std::vector<SPP> strawP(sdmcs.size());
    std::map<SPP, int> nshDown;
    for (size_t i = 0; i < sdmcs.size(); ++i) {
      auto const& s = sdmcs[i].earlyStrawGasStep();
      if (s.isNull()) continue;
      strawP[i] = s->simParticle();
      if (s->momvec().z() > 0) ++nshDown[strawP[i]];
    }
    // panel level: dominant particle by ionization energy (as ComboHitDump), downstream ComboHit counts
    std::map<SPP, int> nchDown;
    std::vector<StrawHitIndex> shids;
    for (size_t ich = 0; ich < chcol.size(); ++ich) {
      shids.clear();
      chcol.fillStrawHitIndices(ich, shids);
      std::map<SPP, float> edep;
      std::map<SPP, std::pair<float, float>> first; // particle -> (time, pz) of its earliest step
      for (auto sh : shids) {
        if (sh >= sdmcs.size()) continue;
        auto const& mc = sdmcs[sh];
        if (mc.isNoise() || !mc.containsSimulation()) continue;
        auto const& s0 = mc.strawGasStep(StrawEnd::cal);
        auto const& s1 = mc.strawGasStep(StrawEnd::hv);
        for (auto end : {StrawEnd::cal, StrawEnd::hv}) {
          auto const& s = mc.strawGasStep(end);
          if (s.isNull() || (end == StrawEnd::hv && s1 == s0)) continue;
          edep[s->simParticle()] += s->ionizingEdep();
          auto it = first.find(s->simParticle());
          if (it == first.end() || mc.clusterTime(end) < it->second.first)
            first[s->simParticle()] = {mc.clusterTime(end), float(s->momvec().z())};
        }
      }
      SPP dom; float emax = -1;
      for (auto const& [p, e] : edep) if (e > emax) { emax = e; dom = p; }
      if (dom.isNonnull() && first[dom].second > 0) ++nchDown[dom];
    }
    // reconstructable CEs
    std::map<SPP, std::pair<float, float>> front; // |p|, time at the tracker front
    art::Handle<StepPointMCCollection> vdH;
    if (event.getByLabel(_vdTag, vdH)) {
      for (auto const& step : *vdH) {
        if (!VirtualDetectorId(step.volumeId()).isTrackerFront()) continue;
        auto it = front.find(step.simParticle());
        if (it == front.end() || step.time() < it->second.second) front[step.simParticle()] = {float(step.momentum().mag()), float(step.time())};
      }
    }
    auto isCE = [](SPP const& p) {
      return p->pdgId() == PDGCode::e_minus && (p->creationCode() == ProcessCode::mu2eCeMinusEndpoint || p->creationCode() == ProcessCode::mu2eCeMinusLeadingLog); };
    std::vector<SPP> ces;
    for (auto const& [p, n] : nchDown) {
      if (!isCE(p) || n < int(_minDown)) continue;
      auto it = front.find(p);
      if (it != front.end() && it->second.first > _minPFront) ces.push_back(p);
    }

    // calo clusters: dominant particle; best (highest-energy) cluster each particle dominates
    std::map<art::Ptr<CaloCluster>, SPP> clP;
    std::map<SPP, float> pClE;
    art::Handle<CaloClusterMCTruthAssn> mcH;
    if (!_clmcTag.empty() && event.getByLabel(art::InputTag(_clmcTag), mcH)) {
      for (auto const& [clp, mcp] : *mcH) {
        float emax = -1; SPP dom;
        for (auto const& ed : mcp->energyDeposits())
          if (ed.energyDep() > emax && ed.sim().isNonnull()) { emax = ed.energyDep(); dom = ed.sim(); }
        if (dom.isNull()) continue;
        clP[clp] = dom;
        pClE[dom] = std::max(pClE[dom], float(clp->energyDep()));
      }
    }

    // tracks
    std::vector<std::map<SPP, std::vector<std::tuple<float, int, float, float, float, int, int>>>> matches(_ksTags.size());
    for (size_t ic = 0; ic < _ksTags.size(); ++ic) {
      art::Handle<KalSeedCollection> ksH;
      if (!event.getByLabel(art::InputTag(_ksTags[ic]), ksH)) continue;
      for (auto const& ks : *ksH) {
        std::map<SPP, int> cnt;
        int nact = 0;
        for (auto const& h : ks.hits()) {
          if (!h.flag().hasAllProperties(StrawHitFlag::active)) continue;
          ++nact;
          if (h.index() < strawP.size() && strawP[h.index()].isNonnull()) ++cnt[strawP[h.index()]];
        }
        SPP dom; int nd = 0;
        for (auto const& [p, n] : cnt) if (n > nd) { nd = n; dom = p; }
        float pf = -1;
        double tbest = 1e30;
        for (auto const& inter : ks.intersections())
          if (inter.surfaceId() == SurfaceIdDetail::TT_Front && inter.time() < tbest) { tbest = inter.time(); pf = inter.mom(); }
        _coll = ic; _tp = pf; _tfitcon = ks.fitConsistency(); _tnactive = nact;
        _tpurity = nact > 0 ? float(nd) / nact : 0;
        _tcompl = dom.isNonnull() && nshDown[dom] > 0 ? float(nd) / nshDown[dom] : 0;
        _tpdg = dom.isNonnull() ? dom->pdgId() : 0;
        _tproc = dom.isNonnull() ? dom->creationCode().id() : -1;
        _tisce = dom.isNonnull() && isCE(dom);
        _tmatched = _tpurity >= 0.5 && _tcompl >= 0.5;
        _tptrue = dom.isNonnull() && front.count(dom) ? front[dom].first : -1;
        _tt0 = ks.t0Val();
        _thascl = ks.hasCaloCluster();
        _tcle = _thascl ? ks.caloCluster()->energyDep() : -1;
        SPP cdom;
        if (_thascl) { auto it = clP.find(ks.caloCluster()); if (it != clP.end()) cdom = it->second; }
        _tclsame = cdom.isNonnull() && cdom == dom;
        _tclce = cdom.isNonnull() && isCE(cdom);
        _trk->Fill();
        if (_tmatched) matches[ic][dom].emplace_back(_tcompl, nact, pf, _tfitcon, _tpurity, _thascl, _tclsame);
      }
    }
    for (auto const& ce : ces) {
      _pfront = front[ce].first; _tfront = front[ce].second;
      _cendown = nchDown[ce]; _censh = nshDown[ce];
      _cecl = pClE.count(ce); _ceclE = _cecl ? pClE[ce] : -1;
      for (size_t ic = 0; ic < _ksTags.size(); ++ic) {
        auto it = matches[ic].find(ce);
        _found[ic] = it != matches[ic].end();
        _nmatch[ic] = _found[ic] ? it->second.size() : 0;
        _pfit[ic] = _fitcon[ic] = _purity[ic] = _compl[ic] = -1; _nactive[ic] = _hascl[ic] = _clsame[ic] = 0;
        if (_found[ic]) {  // best = most complete
          auto best = *std::max_element(it->second.begin(), it->second.end());
          std::tie(_compl[ic], _nactive[ic], _pfit[ic], _fitcon[ic], _purity[ic], _hascl[ic], _clsame[ic]) = best;
        }
      }
      _ce->Fill();
    }
  }
}

DEFINE_ART_MODULE(mu2e::KalSeedTruthCompare)
