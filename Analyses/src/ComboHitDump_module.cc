///////////////////////////////////////////////////////////////////////////////
// ComboHitDump: per-event TTree of every panel-level ComboHit with its MC truth,
// plus the output of the existing pattern recognition (time clusters, helix
// seeds) as hit-index lists, for training/evaluating GNN track finding
// (Exa.TrkX-style) and comparing it to the standard chain on the same events.
//
// One entry per event; per-hit quantities are vectors indexed by the position
// of the hit in the input ComboHitCollection (default flagPH).
//
// Truth: each ComboHit is followed to its straw hits -> StrawDigiMC -> the
// StrawGasSteps that fired each end. The dominant particle is the one with the
// largest summed ionization energy over those steps; mcfrac is its fraction.
// Particles get an event-unique index (SimParticle keys are not unique in
// mixed events); the particle table (p_*) is indexed by it.
//
// Pattern recognition: all TimeCluster and HelixSeed collections in the event
// (or only those listed) are dumped. Each object gets one entry in tc_* / hs_*;
// its hits are the flattened pairs (tch_tc, tch_hit) / (hsh_hs, hsh_hit), hit
// being the index into the input ComboHitCollection. The collection names
// for tc_coll / hs_coll are written to the "collections" tree at endJob.
//
// Calorimeter clusters (cl_*): every cluster of caloClusterTag, position of the
// centre of gravity at the disk front face in the tracker frame (same frame as
// the hits). Truth from CaloClusterTruthMatch: the SimParticle with the largest
// energy deposit in the cluster (the particle that entered the calorimeter,
// as CaloShowerSim records it), as an index into p_*. tc_cl gives the cluster
// of each TimeCluster as an index into cl_* (-1 none, -2 another collection).
///////////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Provenance.h"
#include "art/Framework/Principal/Selector.h"
#include "canvas/Utilities/Exception.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/DataProducts/inc/VirtualDetectorId.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/MCDataProducts/inc/CaloClusterMC.hh"
#include "Offline/MCDataProducts/inc/CaloMCTruthAssns.hh"
#include "Offline/MCDataProducts/inc/ProtonBunchIntensity.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/ProtonBunchTime.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"

#include "TTree.h"

#include <map>
#include <string>
#include <vector>

namespace mu2e {

  class ComboHitDump : public art::EDAnalyzer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> chTag {Name("comboHitTag"), Comment("panel-level ComboHits to dump"), art::InputTag("flagPH")};
      fhicl::Atom<art::InputTag> sdmcTag {Name("strawDigiMCTag"), Comment("StrawDigiMC collection"), art::InputTag("compressDigiMCs")};
      fhicl::Atom<std::string> vdTag {Name("vdStepTag"), Comment("virtual detector StepPointMCs (empty: skip)"), "compressDigiMCs:virtualdetector"};
      fhicl::Atom<std::string> pbtTag {Name("pbtTag"), Comment("ProtonBunchTime (empty: skip)"), "PBTFSD"};
      fhicl::Atom<std::string> pbiTag {Name("pbiTag"), Comment("ProtonBunchIntensity (empty: skip)"), "PBISim"};
      fhicl::Sequence<std::string> tcTags {Name("timeClusterTags"), Comment("TimeCluster collections; empty: all in the event"), std::vector<std::string>{}};
      fhicl::Sequence<std::string> hsTags {Name("helixSeedTags"), Comment("HelixSeed collections; empty: all in the event"), std::vector<std::string>{}};
      fhicl::Atom<std::string> clTag {Name("caloClusterTag"), Comment("CaloCluster collection (empty: skip)"), "CaloClusterMaker"};
      fhicl::Atom<std::string> clmcTag {Name("caloClusterMCTag"), Comment("CaloCluster -> CaloClusterMC truth Assns (empty: skip)"), "CaloClusterTruthMatch"};
      fhicl::Atom<bool> currentOnly {Name("currentProcessOnly"), Comment("with empty tag lists, take only collections made by this process (input-file trigger helices reference dropped hit collections)"), true};
    };
    using Parameters = art::EDAnalyzer::Table<Config>;
    explicit ComboHitDump(const Parameters& config);
    void beginJob() override;
    void endJob() override;
    void analyze(const art::Event& event) override;

  private:
    using SPP = art::Ptr<SimParticle>;
    int particleIndex(const SPP& sp); // event-unique index, adding the particle to the table if new
    int collectionId(const art::Provenance& prov, const std::string& type);
    void clearEvent();

    art::InputTag _chTag, _sdmcTag;
    std::string _vdTag, _pbtTag, _pbiTag, _clTag, _clmcTag;
    std::vector<std::string> _tcTags, _hsTags;
    bool _currentOnly;
    int _nbadhs = 0; // helix hits that could not be mapped back to the input hits
    TTree* _tree = nullptr;
    std::map<std::string, int> _collIds; // "type label:instance:process" -> id
    std::map<SPP, int> _pindex;
    bool _warnedLevel = false;

    // event
    int _run, _subrun, _event;
    float _pbtime;
    long long _pbi;
    int _nch;
    // hits
    std::vector<float> _x, _y, _z, _ux, _uy, _uvar, _vvar, _wvar, _wdist, _t, _tvar, _edep, _qual;
    std::vector<float> _tcal, _thv, _totcal, _tothv, _dtime, _ptime;
    std::vector<int> _nsh, _plane, _panel, _straw;
    std::vector<unsigned> _flag;
    // hit truth
    std::vector<int> _mcidx, _mcnoise, _mcnsh;
    std::vector<float> _mcfrac, _mcx, _mcy, _mcz, _mct, _mcpx, _mcpy, _mcpz;
    // particles
    std::vector<int> _ppdg, _pproc, _pgen, _pparent, _pparentpdg, _pkey, _pnch, _pnsh;
    std::vector<float> _ppx, _ppy, _ppz, _pt0, _pfront, _ptfront, _pmid;
    // calorimeter clusters
    int _ncl;
    std::vector<int> _cldisk, _clsize, _clsplit, _clmcidx;
    std::vector<float> _clx, _cly, _clz, _clt, _clterr, _cle, _cleerr, _clmcfrac, _clmce, _clmcpin, _clmct;
    // time clusters
    std::vector<int> _tccoll, _tcnch, _tcnsh, _tccalo, _tccl, _tchtc, _tchhit;
    std::vector<float> _tct0, _tct0err;
    // helix seeds
    std::vector<int> _hscoll, _hsnch, _hshel, _hsflag, _hshhs, _hshhit;
    std::vector<float> _hst0, _hsrad, _hslam, _hsfz0, _hscx, _hscy;
  };

  ComboHitDump::ComboHitDump(const Parameters& config) :
    art::EDAnalyzer{config},
    _chTag(config().chTag()), _sdmcTag(config().sdmcTag()),
    _vdTag(config().vdTag()), _pbtTag(config().pbtTag()), _pbiTag(config().pbiTag()),
    _clTag(config().clTag()), _clmcTag(config().clmcTag()),
    _tcTags(config().tcTags()), _hsTags(config().hsTags()), _currentOnly(config().currentOnly()) {}

  void ComboHitDump::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    _tree = tfs->make<TTree>("hits", "ComboHits with MC truth and pattern recognition output");
    auto b = [this](const char* name, auto* addr) { _tree->Branch(name, addr); };
    b("run", &_run); b("subrun", &_subrun); b("event", &_event);
    b("pbtime", &_pbtime); b("pbi", &_pbi); b("nch", &_nch);
    // hit features
    b("x", &_x); b("y", &_y); b("z", &_z);
    b("ux", &_ux); b("uy", &_uy);                     // wire direction
    b("uvar", &_uvar); b("vvar", &_vvar); b("wvar", &_wvar);
    b("wdist", &_wdist);                              // distance along the wire from its center
    b("t", &_t); b("tvar", &_tvar);                   // corrected time and variance
    b("edep", &_edep); b("qual", &_qual);
    b("tcal", &_tcal); b("thv", &_thv); b("totcal", &_totcal); b("tothv", &_tothv);
    b("dtime", &_dtime); b("ptime", &_ptime);
    b("nsh", &_nsh); b("plane", &_plane); b("panel", &_panel); b("straw", &_straw);
    b("flag", &_flag);                                // StrawHitFlag bits (bit = StrawHitFlagDetail::bit_type)
    // hit truth
    b("mcidx", &_mcidx);     // dominant particle (index into p_*), -1 if none
    b("mcfrac", &_mcfrac);   // its fraction of the ionization energy of the hit
    b("mcnoise", &_mcnoise); // N straw hits without MC (noise)
    b("mcnsh", &_mcnsh);     // N straw hits from the dominant particle
    b("mcx", &_mcx); b("mcy", &_mcy); b("mcz", &_mcz); b("mct", &_mct); // earliest step of the dominant particle
    b("mcpx", &_mcpx); b("mcpy", &_mcpy); b("mcpz", &_mcpz);
    // particles
    b("p_pdg", &_ppdg); b("p_proc", &_pproc); b("p_gen", &_pgen);
    b("p_parent", &_pparent); b("p_parentpdg", &_pparentpdg); b("p_key", &_pkey);
    b("p_px", &_ppx); b("p_py", &_ppy); b("p_pz", &_ppz); b("p_t0", &_pt0); // at creation
    b("p_pfront", &_pfront); b("p_tfront", &_ptfront);   // |p| and time at the tracker front VD (-1: none)
    b("p_pmid", &_pmid);                                  // |p| at the tracker middle VD (-1: none)
    b("p_nch", &_pnch); b("p_nsh", &_pnsh);               // N combo hits it dominates, N its straw hits
    // calorimeter clusters
    b("ncl", &_ncl);
    b("cl_disk", &_cldisk); b("cl_x", &_clx); b("cl_y", &_cly); b("cl_z", &_clz); // cog at the disk front face, tracker frame
    b("cl_t", &_clt); b("cl_terr", &_clterr); b("cl_e", &_cle); b("cl_eerr", &_cleerr);
    b("cl_size", &_clsize); b("cl_split", &_clsplit);
    b("cl_mcidx", &_clmcidx);   // particle with the largest energy deposit (index into p_*), -1 if none
    b("cl_mcfrac", &_clmcfrac); // its fraction of the cluster's true energy deposit
    b("cl_mce", &_clmce); b("cl_mcpin", &_clmcpin); b("cl_mct", &_clmct); // its deposit, |p| entering the calo, earliest time
    // pattern recognition
    b("tc_coll", &_tccoll); b("tc_t0", &_tct0); b("tc_t0err", &_tct0err);
    b("tc_nch", &_tcnch); b("tc_nsh", &_tcnsh); b("tc_calo", &_tccalo); b("tc_cl", &_tccl);
    b("tch_tc", &_tchtc); b("tch_hit", &_tchhit);
    b("hs_coll", &_hscoll); b("hs_t0", &_hst0); b("hs_rad", &_hsrad); b("hs_lam", &_hslam);
    b("hs_fz0", &_hsfz0); b("hs_cx", &_hscx); b("hs_cy", &_hscy);
    b("hs_nch", &_hsnch); b("hs_hel", &_hshel); b("hs_flag", &_hsflag);
    b("hsh_hs", &_hshhs); b("hsh_hit", &_hshhit);
  }

  void ComboHitDump::endJob() {
    art::ServiceHandle<art::TFileService> tfs;
    auto* coll = tfs->make<TTree>("collections", "collection ids used in tc_coll / hs_coll");
    int id;
    std::string name;
    coll->Branch("id", &id);
    coll->Branch("name", &name);
    for (const auto& [n, i] : _collIds) { id = i; name = n; coll->Fill(); }
    if (_nbadhs > 0) mf::LogWarning("ComboHitDump") << _nbadhs << " helix hits could not be mapped to input hits (hsh_hit = -1)";
  }

  int ComboHitDump::collectionId(const art::Provenance& prov, const std::string& type) {
    const std::string key = type + " " + prov.moduleLabel() + ":" + prov.productInstanceName() + ":" + prov.processName();
    auto it = _collIds.find(key);
    if (it != _collIds.end()) return it->second;
    const int id = _collIds.size();
    _collIds[key] = id;
    return id;
  }

  int ComboHitDump::particleIndex(const SPP& sp) {
    auto it = _pindex.find(sp);
    if (it != _pindex.end()) return it->second;
    const int idx = _ppdg.size();
    _pindex[sp] = idx;
    _ppdg.push_back(sp->pdgId());
    _pproc.push_back(sp->creationCode().id());
    _pgen.push_back(sp->genParticle().isNonnull() ? int(sp->genParticle()->generatorId().id()) : -1);
    _pparent.push_back(-1); // filled once all hit particles are known
    _pparentpdg.push_back(sp->parent().isNonnull() ? int(sp->parent()->pdgId()) : 0);
    _pkey.push_back(sp.key());
    const auto mom = sp->startMomentum();
    _ppx.push_back(mom.x()); _ppy.push_back(mom.y()); _ppz.push_back(mom.z());
    _pt0.push_back(sp->startGlobalTime());
    _pfront.push_back(-1.); _ptfront.push_back(-1.); _pmid.push_back(-1.);
    _pnch.push_back(0); _pnsh.push_back(0);
    return idx;
  }

  void ComboHitDump::clearEvent() {
    _pindex.clear();
    for (auto* v : {&_x, &_y, &_z, &_ux, &_uy, &_uvar, &_vvar, &_wvar, &_wdist, &_t, &_tvar, &_edep, &_qual,
                    &_tcal, &_thv, &_totcal, &_tothv, &_dtime, &_ptime,
                    &_mcfrac, &_mcx, &_mcy, &_mcz, &_mct, &_mcpx, &_mcpy, &_mcpz,
                    &_ppx, &_ppy, &_ppz, &_pt0, &_pfront, &_ptfront, &_pmid,
                    &_clx, &_cly, &_clz, &_clt, &_clterr, &_cle, &_cleerr, &_clmcfrac, &_clmce, &_clmcpin, &_clmct,
                    &_tct0, &_tct0err, &_hst0, &_hsrad, &_hslam, &_hsfz0, &_hscx, &_hscy}) v->clear();
    for (auto* v : {&_nsh, &_plane, &_panel, &_straw, &_mcidx, &_mcnoise, &_mcnsh,
                    &_ppdg, &_pproc, &_pgen, &_pparent, &_pparentpdg, &_pkey, &_pnch, &_pnsh,
                    &_cldisk, &_clsize, &_clsplit, &_clmcidx,
                    &_tccoll, &_tcnch, &_tcnsh, &_tccalo, &_tccl, &_tchtc, &_tchhit,
                    &_hscoll, &_hsnch, &_hshel, &_hsflag, &_hshhs, &_hshhit}) v->clear();
    _flag.clear();
  }

  void ComboHitDump::analyze(const art::Event& event) {
    clearEvent();
    _run = event.run(); _subrun = event.subRun(); _event = event.event();

    _pbtime = -1.;
    if (!_pbtTag.empty()) {
      art::Handle<ProtonBunchTime> h;
      if (event.getByLabel(art::InputTag(_pbtTag), h)) _pbtime = h->pbtime_;
    }
    _pbi = -1;
    if (!_pbiTag.empty()) {
      art::Handle<ProtonBunchIntensity> h;
      if (event.getByLabel(art::InputTag(_pbiTag), h)) _pbi = h->intensity();
    }

    const auto& chcol = *event.getValidHandle<ComboHitCollection>(_chTag);
    const auto& sdmcs = *event.getValidHandle<StrawDigiMCCollection>(_sdmcTag);
    _nch = chcol.size();

    // straw hit index -> index of the combo hit containing it (to map helix hits back)
    std::map<StrawHitIndex, int> straw2ch;
    std::vector<StrawHitIndex> shids;

    for (size_t ich = 0; ich < chcol.size(); ++ich) {
      const auto& ch = chcol[ich];
      _x.push_back(ch.pos().x()); _y.push_back(ch.pos().y()); _z.push_back(ch.pos().z());
      _ux.push_back(ch.uDir2D().x()); _uy.push_back(ch.uDir2D().y());
      _uvar.push_back(ch.uVar()); _vvar.push_back(ch.vVar()); _wvar.push_back(ch.wVar());
      _wdist.push_back(ch.wireDist());
      _t.push_back(ch.correctedTime()); _tvar.push_back(ch.timeVar());
      _edep.push_back(ch.energyDep()); _qual.push_back(ch.qual());
      _tcal.push_back(ch.endTime(StrawEnd::cal)); _thv.push_back(ch.endTime(StrawEnd::hv));
      _totcal.push_back(ch.TOT(StrawEnd::cal)); _tothv.push_back(ch.TOT(StrawEnd::hv));
      _dtime.push_back(ch.driftTime()); _ptime.push_back(ch.propTime());
      _nsh.push_back(ch.nStrawHits());
      _plane.push_back(ch.strawId().plane()); _panel.push_back(ch.strawId().panel()); _straw.push_back(ch.strawId().straw());
      unsigned bits = 0;
      for (const auto& [name, mask] : StrawHitFlagDetail::bitNames())
        if (ch.flag().hasAnyProperty(StrawHitFlag(name))) bits |= mask;
      _flag.push_back(bits);

      // truth
      shids.clear();
      const auto* scol = chcol.fillStrawHitIndices(ich, shids);
      if (scol && scol->size() != sdmcs.size() && !_warnedLevel) {
        mf::LogWarning("ComboHitDump") << "straw-level hit collection size " << scol->size()
          << " != StrawDigiMC size " << sdmcs.size() << ": truth matching assumes no straw hit filtering";
        _warnedLevel = true;
      }
      std::map<SPP, std::pair<float, int>> edep; // particle -> (ionization energy, N straw hits)
      int nnoise = 0;
      float etot = 0.;
      for (auto sh : shids) {
        straw2ch[sh] = ich;
        if (sh >= sdmcs.size()) { ++nnoise; continue; }
        const auto& mc = sdmcs[sh];
        if (mc.isNoise() || !mc.containsSimulation()) { ++nnoise; continue; }
        const auto& s0 = mc.strawGasStep(StrawEnd::cal);
        const auto& s1 = mc.strawGasStep(StrawEnd::hv);
        std::map<SPP, bool> seen;
        for (const auto* s : {&s0, &s1}) {
          if (s->isNull() || (s == &s1 && s1 == s0)) continue;
          const float e = (*s)->ionizingEdep();
          edep[(*s)->simParticle()].first += e;
          etot += e;
          seen[(*s)->simParticle()] = true;
        }
        for (const auto& [sp, x] : seen) ++edep[sp].second;
      }
      SPP dom;
      float emax = -1.;
      for (const auto& [sp, en] : edep) if (en.first > emax) { emax = en.first; dom = sp; }
      _mcnoise.push_back(nnoise);
      if (dom.isNull()) {
        _mcidx.push_back(-1); _mcfrac.push_back(0.); _mcnsh.push_back(0);
        for (auto* v : {&_mcx, &_mcy, &_mcz, &_mct, &_mcpx, &_mcpy, &_mcpz}) v->push_back(0.);
        continue;
      }
      const int idx = particleIndex(dom);
      _mcidx.push_back(idx);
      _mcfrac.push_back(etot > 0. ? emax / etot : 0.);
      _mcnsh.push_back(edep[dom].second);
      ++_pnch[idx];
      _pnsh[idx] += edep[dom].second;
      // earliest step of the dominant particle in this hit
      art::Ptr<StrawGasStep> first;
      float tfirst = 0.;
      for (auto sh : shids) {
        if (sh >= sdmcs.size()) continue;
        const auto& mc = sdmcs[sh];
        for (auto end : {StrawEnd::cal, StrawEnd::hv}) {
          const auto& s = mc.strawGasStep(end);
          if (s.isNull() || s->simParticle() != dom) continue;
          if (first.isNull() || mc.clusterTime(end) < tfirst) { first = s; tfirst = mc.clusterTime(end); }
        }
      }
      const auto pos = first->position();
      const auto mom = first->momvec();
      _mcx.push_back(pos.x()); _mcy.push_back(pos.y()); _mcz.push_back(pos.z());
      _mct.push_back(tfirst);
      _mcpx.push_back(mom.x()); _mcpy.push_back(mom.y()); _mcpz.push_back(mom.z());
    }

    // calorimeter clusters (before the parent and VD loops, so their particles get filled there too)
    _ncl = 0;
    art::ProductID clPid;
    if (!_clTag.empty()) {
      art::Handle<CaloClusterCollection> clH;
      if (event.getByLabel(art::InputTag(_clTag), clH)) {
        clPid = clH.id();
        GeomHandle<Calorimeter> cal;
        _ncl = clH->size();
        for (const auto& cl : *clH) {
          const auto pos = cal->mu2eToTracker(cal->diskFFToMu2e(cl.diskID(), cl.cog3Vector()));
          _cldisk.push_back(cl.diskID());
          _clx.push_back(pos.x()); _cly.push_back(pos.y()); _clz.push_back(pos.z());
          _clt.push_back(cl.time()); _clterr.push_back(cl.timeErr());
          _cle.push_back(cl.energyDep()); _cleerr.push_back(cl.energyDepErr());
          _clsize.push_back(cl.size()); _clsplit.push_back(cl.isSplit());
          _clmcidx.push_back(-1);
          for (auto* v : {&_clmcfrac, &_clmce, &_clmcpin, &_clmct}) v->push_back(0.);
        }
        art::Handle<CaloClusterMCTruthAssn> mcH;
        if (!_clmcTag.empty() && event.getByLabel(art::InputTag(_clmcTag), mcH)) {
          for (const auto& [clp, mcp] : *mcH) {
            if (clp.id() != clPid || clp.key() >= _clx.size()) continue;
            const size_t i = clp.key();
            float etot = 0., emax = -1.;
            const CaloEDepMC* dom = nullptr;
            const auto edeps = mcp->energyDeposits();
            for (const auto& ed : edeps) {
              etot += ed.energyDep();
              if (ed.energyDep() > emax && ed.sim().isNonnull()) { emax = ed.energyDep(); dom = &ed; }
            }
            if (!dom) continue;
            _clmcidx[i] = particleIndex(dom->sim());
            _clmcfrac[i] = etot > 0. ? emax / etot : 0.;
            _clmce[i] = emax; _clmcpin[i] = dom->momentumIn(); _clmct[i] = dom->time();
          }
        }
      }
    }

    // parents among the particles of this event
    for (const auto& [sp, idx] : _pindex) {
      if (sp->parent().isNull()) continue;
      auto it = _pindex.find(sp->parent());
      if (it != _pindex.end()) _pparent[idx] = it->second;
    }

    // momentum at the tracker front and middle (earliest crossing)
    if (!_vdTag.empty()) {
      art::Handle<StepPointMCCollection> vdH;
      if (event.getByLabel(art::InputTag(_vdTag), vdH)) {
        for (const auto& step : *vdH) {
          auto it = _pindex.find(step.simParticle());
          if (it == _pindex.end()) continue;
          const VirtualDetectorId vid(step.volumeId());
          const int idx = it->second;
          if (vid.isTrackerFront() && (_ptfront[idx] < 0. || step.time() < _ptfront[idx])) {
            _pfront[idx] = step.momentum().mag();
            _ptfront[idx] = step.time();
          } else if (vid.isTrackerMid() && _pmid[idx] < 0.) {
            _pmid[idx] = step.momentum().mag();
          }
        }
      }
    }

    // time clusters: hit indices refer to the input ComboHitCollection
    std::vector<art::Handle<TimeClusterCollection>> tcHandles;
    const art::ProcessNameSelector thisProcess(moduleDescription().processName());
    if (_tcTags.empty()) tcHandles = _currentOnly ? event.getMany<TimeClusterCollection>(thisProcess) : event.getMany<TimeClusterCollection>();
    else for (const auto& tag : _tcTags) {
      art::Handle<TimeClusterCollection> h;
      if (event.getByLabel(art::InputTag(tag), h)) tcHandles.push_back(h);
    }
    for (const auto& h : tcHandles) {
      const int cid = collectionId(*h.provenance(), "TimeCluster");
      for (const auto& tc : *h) {
        const int itc = _tccoll.size();
        _tccoll.push_back(cid);
        _tct0.push_back(tc.t0().t0()); _tct0err.push_back(tc.t0().t0Err());
        _tcnch.push_back(tc.nhits()); _tcnsh.push_back(tc.nStrawHits());
        _tccalo.push_back(tc.hasCaloCluster());
        _tccl.push_back(!tc.hasCaloCluster() ? -1 : tc.caloCluster().id() == clPid ? int(tc.caloCluster().key()) : -2);
        for (auto ih : tc.hits()) { _tchtc.push_back(itc); _tchhit.push_back(ih < chcol.size() ? int(ih) : -1); }
      }
    }

    // helix seeds: hits are copies; map back through their straw hits
    std::vector<art::Handle<HelixSeedCollection>> hsHandles;
    if (_hsTags.empty()) hsHandles = _currentOnly ? event.getMany<HelixSeedCollection>(thisProcess) : event.getMany<HelixSeedCollection>();
    else for (const auto& tag : _hsTags) {
      art::Handle<HelixSeedCollection> h;
      if (event.getByLabel(art::InputTag(tag), h)) hsHandles.push_back(h);
    }
    for (const auto& h : hsHandles) {
      const int cid = collectionId(*h.provenance(), "HelixSeed");
      for (const auto& hs : *h) {
        const int ihs = _hscoll.size();
        const auto& helix = hs.helix();
        _hscoll.push_back(cid);
        _hst0.push_back(hs.t0().t0());
        _hsrad.push_back(helix.radius()); _hslam.push_back(helix.lambda()); _hsfz0.push_back(helix.fz0());
        _hscx.push_back(helix.centerx()); _hscy.push_back(helix.centery());
        _hshel.push_back(int(helix.helicity().value()));
        unsigned fbits = 0;
        for (const auto& [name, mask] : TrkFitFlagDetail::bitNames())
          if (hs.status().hasAnyProperty(TrkFitFlag(name))) fbits |= mask;
        _hsflag.push_back(fbits);
        const auto& hits = hs.hits();
        _hsnch.push_back(hits.size());
        for (size_t i = 0; i < hits.size(); ++i) {
          shids.clear();
          try { hits.fillStrawHitIndices(i, shids); }
          catch (const art::Exception&) { shids.clear(); } // parent hit collection not available
          int ich = -1;
          for (auto sh : shids) {
            auto it = straw2ch.find(sh);
            if (it != straw2ch.end()) { ich = it->second; break; }
          }
          if (ich < 0) ++_nbadhs;
          _hshhs.push_back(ihs);
          _hshhit.push_back(ich);
        }
      }
    }

    _tree->Fill();
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::ComboHitDump)
