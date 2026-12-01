// FamilySplitSource: one pass over cosmic stage-2 dts files made with Geant4 secondary splitting
// (Mu2eG4 physics.processCopies), writing for every input event
//   j = 0      the event with every split ("forced") family removed (the "stripped" event), and
//   j = 1..k   one event per forced family, holding the rest of the event plus that family only.
// Output event number = input event number * stride + j. Configuration: Production/JobConfig/cosmic/S2FamilySplitMain.fcl.
// One family per event lets downstream stages count events, and keeps two split alternatives of one interaction
// out of one event. Which particles are forced, and the muon-decay rule: FamilySplitRules.hh.
// One approximation, exact for single-particle rates: two forced particles never share an event, also when they
// came together (the e+ and e- of one pair-production draw, two copied stage-1 particles of one event, a copied
// interaction inside another family), so effects of one on the reconstruction of the other are lost.
//
// Every output event carries an EventWeight (label `weightLabel`), times the base weight of the muon-decay rule:
//   family event:   the weight of its forced particle (1/N);
//   stripped event: 1 - (sum of the weights of this input event's forced families).
// Everything outside the families (the muon, particles not copied) is in all k+1 events, so its weights add up to
// exactly 1 in every input event. The stripped weight is negative when an event's families add up to more than 1
// (several copied interactions, or the e+ and e- of copied pair production); such events must be kept and summed
// like any other. Each input event's weights add up to 1, so the dataset keeps the livetime of its input: normalize
// with the SubRun CosmicLivetime (copied unchanged; every SubRun is written, also those left without events) and the
// EventWeight. Event counts, the SubRun GenEventCount and StageNormalization, and the event-level CosmicLivetime
// (copied into each of the k+1 events) count input events.
//
// The muon-decay stream of each input file is read from the stage-2 g4run configuration stored in it
// (physics.muonMaxPreAssignedDecayProperTime, FamilySplitRules.hh).
//
// Products are re-created with their stage-2 names, so the job's process_name must be the stage-2 one
// (`inputProcessName`): art derives a ProductID from the product name, so the art::Ptr in the copied products
// still point to the right collections. Ptr into the SimParticles and GenParticles get the output event as their
// getter. Detector steps (StrawGas, CaloShower, Crv, Surface, virtual-detector StepPointMC) and MC trajectories
// are filtered; all other products are copied, and any other input branch stops the job.
// The SimParticles are copied whole into each of the k+1 events, also those of the families written to the other
// events: pruning them would leave dangling Ptr (daughter lists, PrimaryParticle). Digitization keeps only the
// SimParticles its steps point to, so this matters only for truth-level work on this job's output.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

#include "TBranch.h"
#include "TFile.h"
#include "TList.h"
#include "TObjArray.h"
#include "TStreamerInfo.h"
#include "TTree.h"

#include "art/Framework/Core/InputSourceMacros.h"
#include "art/Framework/Core/ProductRegistryHelper.h"
#include "art/Framework/IO/Sources/Source.h"
#include "art/Framework/IO/Sources/SourceHelper.h"
#include "art/Framework/IO/Sources/put_product_in_principal.h"
#include "art/Framework/Principal/EventPrincipal.h"
#include "art/Framework/Principal/RunPrincipal.h"
#include "art/Framework/Principal/SubRunPrincipal.h"
#include "canvas/Persistency/Common/Wrapper.h"
#include "canvas/Persistency/Provenance/EventAuxiliary.h"
#include "canvas/Persistency/Provenance/EventID.h"
#include "canvas/Persistency/Provenance/FileFormatVersion.h"
#include "canvas/Persistency/Provenance/ProductID.h"
#include "canvas/Persistency/Provenance/SubRunAuxiliary.h"
#include "canvas/Persistency/Provenance/canonicalProductName.h"
#include "canvas/Utilities/TypeID.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/TableFragment.h"
#include "art/Framework/Core/FileBlock.h"
#include "art_root_io/RootDB/SQLite3Wrapper.h"
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/ParameterSetRegistry.h"
#include "sqlite3.h"

#include "Offline/DataProducts/inc/StageNormalization.hh"
#include "Offline/MCDataProducts/inc/CaloShowerStep.hh"
#include "Offline/MCDataProducts/inc/CosmicLivetime.hh"
#include "Offline/MCDataProducts/inc/CrvStep.hh"
#include "Offline/MCDataProducts/inc/EventWeight.hh"
#include "Offline/MCDataProducts/inc/GenEventCount.hh"
#include "Offline/MCDataProducts/inc/GenParticle.hh"
#include "Offline/MCDataProducts/inc/MCTrajectory.hh"
#include "Offline/MCDataProducts/inc/PrimaryParticle.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/StatusG4.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"
#include "Offline/MCDataProducts/inc/StrawGasStep.hh"
#include "Offline/MCDataProducts/inc/SurfaceStep.hh"
#include "Offline/Sources/inc/FamilySplitRules.hh"

namespace mu2e {

  namespace {
    // One art product branch of the input Events (BT = art::InEvent) or SubRuns (art::InSubRun) tree, by module
    // label and instance name.
    template <typename T, art::BranchType BT = art::InEvent>
    struct Branch {
      std::string label, instance, name;
      TBranch* branch = nullptr;
      art::Wrapper<T>* wrapper = nullptr;
      Branch(std::string l, std::string i) : label(std::move(l)), instance(std::move(i)) {}
      // the branch name is the canonical product name (it ends in '.')
      void setName(std::string const& process) {
        name = art::canonicalProductName(art::TypeID(typeid(T)).friendlyClassName(), label, instance, process);
      }
      // ROOT allocates the wrapper it reads into, and leaves it to us (TTree::SetBranchAddress)
      void attach(TTree* tree) {
        branch = tree->GetBranch(name.c_str());
        release();
        if (branch == nullptr) {
          throw cet::exception("FamilySplitSource") << "no branch " << name << " in tree " << tree->GetName() << "\n";
        }
        branch->SetAddress(&wrapper);
      }
      // nullptr if the entry has the product marked not present
      T const* readIfPresent(Long64_t entry) {
        if (branch->GetEntry(entry) <= 0 || wrapper == nullptr) {
          throw cet::exception("FamilySplitSource") << "cannot read " << name << " entry " << entry << "\n";
        }
        return wrapper->isPresent() ? wrapper->product() : nullptr;
      }
      T const& read(Long64_t entry) {
        T const* p = readIfPresent(entry);
        if (p == nullptr) {
          throw cet::exception("FamilySplitSource") << "no " << name << " in entry " << entry << "\n";
        }
        return *p;
      }
      T const& product() const { return *wrapper->product(); }              // of the entry read last
      // after the tree's branch addresses are reset
      void release() {
        delete wrapper;
        wrapper = nullptr;
      }
      void reconstitute(art::ProductRegistryHelper& rh) const { rh.reconstitutes<T, BT>(label, instance); }
      template <typename P>
      void put(std::unique_ptr<T> p, P& principal) const {
        art::put_product_in_principal(std::move(p), principal, label, instance);
      }
      void putCopy(art::EventPrincipal& e) const { put(std::make_unique<T>(product()), e); }
    };

    // calls f on each branch of a tuple of branches
    template <typename Tuple, typename F>
    void forEach(Tuple&& branches, F&& f) {
      std::apply([&](auto&... b) { (f(b), ...); }, std::forward<Tuple>(branches));
    }

    // a step's SimParticle Ptr (CaloShowerStep has a setter only)
    void setSimParticle(CaloShowerStep& s, art::Ptr<SimParticle> const& p) { s.setSimParticle(p); }
    template <typename S>
    void setSimParticle(S& s, art::Ptr<SimParticle> const& p) { s.simParticle() = p; }

    // the steps of `in` whose SimParticle `wanted` accepts, their SimParticle Ptr passed through `repoint`
    template <typename C, typename F, typename R>
    std::unique_ptr<C> keepIf(C const& in, F const& wanted, R const& repoint) {
      auto out = std::make_unique<C>();
      for (auto const& s : in) {
        if (!wanted(s.simParticle())) { continue; }
        out->push_back(s);
        setSimParticle(out->back(), repoint(s.simParticle()));
      }
      return out;
    }

    // stops the job on a branch of `tree` that is not in `known`: it would be lost
    void requireKnownBranches(TTree* tree, std::set<std::string> const& known) {
      for (auto* obj : *tree->GetListOfBranches()) {
        if (known.count(obj->GetName()) == 0) {
          throw cet::exception("FamilySplitSource") << "input " << tree->GetName() << " branch " << obj->GetName()
                                                    << " is not handled; it would be lost\n";
        }
      }
    }
  } // namespace

  class FamilySplitSourceDetail {
  public:
    struct Config {
      fhicl::TableFragment<FamilySplitRules::Config> rules;
      fhicl::Atom<unsigned> stride{fhicl::Name("stride"), 1000};
      fhicl::Atom<std::string> weightLabel{fhicl::Name("weightLabel"), "FamilySplit"};
      fhicl::Atom<std::string> inputProcessName{fhicl::Name("inputProcessName"),
          fhicl::Comment("process name of the stage-2 products; must equal this job's process_name"), "CosmicS2"};
    };
    using Parameters = fhicl::TableFragment<Config>;   // art::Source adds fileNames, maxEvents, maxSubRuns

    FamilySplitSourceDetail(Parameters const& conf, art::ProductRegistryHelper& rh, art::SourceHelper const& sh);
    ~FamilySplitSourceDetail();

    void readFile(std::string const& filename, art::FileBlock*& fb);
    bool readNext(art::RunPrincipal* const& inR, art::SubRunPrincipal* const& inSR,
                  art::RunPrincipal*& outR, art::SubRunPrincipal*& outSR, art::EventPrincipal*& outE);
    void closeCurrentFile();

  private:
    using Forced = FamilySplitRules::Forced;
    art::SourceHelper const& sh_;
    FamilySplitRules rules_;
    unsigned stride_;
    std::string weightLabel_, process_;
    art::ProductID simsPID_, genPID_;

    // input
    std::unique_ptr<TFile> file_;
    TTree* events_ = nullptr;
    TBranch* eventAuxBranch_ = nullptr;
    art::EventAuxiliary* eventAux_ = nullptr;
    Branch<SimParticleCollection> sims_{"compressDetStepMCs", ""};
    Branch<StrawGasStepCollection> sgs_{"compressDetStepMCs", ""};
    Branch<CaloShowerStepCollection> css_{"compressDetStepMCs", ""};
    Branch<CrvStepCollection> crv_{"compressDetStepMCs", ""};
    Branch<SurfaceStepCollection> surf_{"compressDetStepMCs", ""};
    Branch<StepPointMCCollection> vd_{"compressDetStepMCs", "virtualdetector"};
    Branch<MCTrajectoryCollection> traj_{"compressDetStepMCs", ""};
    Branch<GenParticleCollection> gen_{"compressDetStepMCs", ""};
    Branch<StatusG4> status_{"g4run", ""};
    Branch<StepPointMCCollection> crvStage1_{"CosmicResampler", "crvStage1"};
    Branch<std::vector<art::EventID>> eids_{"CosmicResampler", ""};
    Branch<CosmicLivetime> evLive_{"CosmicResampler", ""};
    Branch<PrimaryParticle> primary_{"FindMCPrimary", ""};
    // every Events product passed on, in the order they are registered
    auto eventBranches() {
      return std::tie(sims_, sgs_, css_, crv_, surf_, vd_, traj_, gen_, status_, crvStage1_, eids_, evLive_, primary_);
    }
    Branch<CosmicLivetime, art::InSubRun> srLive_{"CosmicResampler", "mixed"};
    Branch<GenEventCount, art::InSubRun> srCount_{"genCounter", ""};
    Branch<StageNormalization, art::InSubRun> srNorm_{"s2Counter", ""};
    // every SubRuns product passed on
    auto subRunBranches() { return std::tie(srLive_, srCount_, srNorm_); }
    std::string triggerResultsName_;
    struct SubRunProducts {
      art::Timestamp begin;
      CosmicLivetime livetime;
      std::optional<GenEventCount> count;          // not present in every SubRun
      std::optional<StageNormalization> norm;
      bool written = false;
    };
    std::map<art::SubRunID, SubRunProducts> subRunProducts_;

    // state
    Long64_t nEntries_ = 0, entry_ = -1;
    std::vector<Forced> forced_;                              // the forced particles of the current input event
    std::unordered_map<size_t, long> family_;                 // particle key -> forced key or -1
    size_t j_ = 1;                                            // next output index of the current input event
    double stripWeight_ = 1.;                                 // of the current input event
    art::RunNumber_t lastRun_ = 0;
    art::SubRunID lastSubRun_;
    bool checkedProcess_ = false;

    // totals
    unsigned long nIn_ = 0, nOut_ = 0, nFamilies_ = 0, nNegative_ = 0;

    void writeSubRun(art::SubRunID const& id, art::Timestamp const& ts,
                     art::RunPrincipal*& outR, art::SubRunPrincipal*& outSR);
    long familyOf(art::Ptr<SimParticle> const& ptr, SimParticleCollection const& sims);
    void checkBranches();
    double stage2DecayWindow(std::string const& filename);
  };

  FamilySplitSourceDetail::FamilySplitSourceDetail(Parameters const& conf, art::ProductRegistryHelper& rh,
                                                   art::SourceHelper const& sh)
    : sh_(sh)
    , rules_(conf().rules())
    , stride_(conf().stride())
    , weightLabel_(conf().weightLabel())
    , process_(conf().inputProcessName()) {
    forEach(eventBranches(), [&](auto& b) { b.setName(process_); });
    forEach(subRunBranches(), [&](auto& b) { b.setName(process_); });
    simsPID_ = art::ProductID{sims_.name};
    genPID_ = art::ProductID{gen_.name};
    triggerResultsName_ = art::canonicalProductName("art::TriggerResults", "TriggerResults", "", process_);

    forEach(eventBranches(), [&](auto const& b) { b.reconstitute(rh); });
    rh.reconstitutes<EventWeight, art::InEvent>(weightLabel_);
    forEach(subRunBranches(), [&](auto const& b) { b.reconstitute(rh); });
  }

  FamilySplitSourceDetail::~FamilySplitSourceDetail() {
    std::cout << "FamilySplitSource: input events " << nIn_ << " output events " << nOut_
              << " family events " << nFamilies_ << " negative stripped weights " << nNegative_
              << "; events with several primary muons (approximate) "
              << rules_.nMultiMuon() << ", primary muon decays later than the window " << rules_.nLateForced()
              << std::endl;
  }

  void FamilySplitSourceDetail::writeSubRun(art::SubRunID const& id, art::Timestamp const& ts,
                                            art::RunPrincipal*& outR, art::SubRunPrincipal*& outSR) {
    auto it = subRunProducts_.find(id);
    if (it == subRunProducts_.end()) {
      throw cet::exception("FamilySplitSource") << "no SubRuns entry for " << id << "\n";
    }
    if (it->second.written) {
      throw cet::exception("FamilySplitSource") << "events of " << id
                                                << " come back after another subrun; not handled\n";
    }
    if (id.run() != lastRun_) {
      outR = sh_.makeRunPrincipal(id.run(), ts);
      lastRun_ = id.run();
    }
    outSR = sh_.makeSubRunPrincipal(id.run(), id.subRun(), ts);
    // copied unchanged: the livetime is that of the input, so the EventWeights normalize to it. The
    // StageNormalization still counts input events (nPassed), not the events written here.
    srLive_.put(std::make_unique<CosmicLivetime>(it->second.livetime), *outSR);
    if (it->second.count) { srCount_.put(std::make_unique<GenEventCount>(*it->second.count), *outSR); }
    if (it->second.norm) { srNorm_.put(std::make_unique<StageNormalization>(*it->second.norm), *outSR); }
    it->second.written = true;
    lastSubRun_ = id;
  }

  long FamilySplitSourceDetail::familyOf(art::Ptr<SimParticle> const& ptr, SimParticleCollection const& sims) {
    if (ptr.id() != simsPID_) {
      throw cet::exception("FamilySplitSource") << "a step points to product " << ptr.id()
                                                << ", not to the SimParticles " << simsPID_ << "\n";
    }
    std::vector<size_t> path;
    long result = -1;
    size_t k = ptr.key();
    while (true) {
      auto it = family_.find(k);
      if (it != family_.end()) { result = it->second; break; }
      path.push_back(k);
      SimParticle const* p = sims.getOrNull(cet::map_vector_key(k));
      if (p == nullptr) {
        throw cet::exception("FamilySplitSource") << "SimParticle key " << k << " not in the collection\n";
      }
      if (!p->hasParent() || p->parent().id() != simsPID_) { result = -1; break; }
      k = p->parent().key();
    }
    for (size_t q : path) { family_[q] = result; }
    return result;
  }

  void FamilySplitSourceDetail::checkBranches() {
    std::set<std::string> known{"EventAuxiliary", triggerResultsName_};
    forEach(eventBranches(), [&](auto const& b) { known.insert(b.name); });
    requireKnownBranches(events_, known);
  }

  // The g4run physics.muonMaxPreAssignedDecayProperTime (0 if not set) of the stage-2 process, from the
  // configurations art stores in the file: it decides the file's muon-decay stream.
  double FamilySplitSourceDetail::stage2DecayWindow(std::string const& filename) {
    art::SQLite3Wrapper db(file_.get(), "RootFileDB", SQLITE_OPEN_READONLY);
    fhicl::ParameterSetRegistry::importFrom(db);   // nested tables are stored by ID, as RootInput reads them
    sqlite3_stmt* stmt = nullptr;
    if (sqlite3_prepare_v2(db, "SELECT PSetBlob FROM ParameterSets", -1, &stmt, nullptr) != SQLITE_OK) {
      throw cet::exception("FamilySplitSource") << filename << ": cannot read its stored configurations\n";
    }
    std::set<double> windows;
    while (sqlite3_step(stmt) == SQLITE_ROW) {
      auto const pset = fhicl::ParameterSet::make(reinterpret_cast<char const*>(sqlite3_column_text(stmt, 0)));
      if (pset.get<std::string>("process_name", "") != process_) { continue; }
      auto const g4 = pset.get<fhicl::ParameterSet>("physics.producers.g4run");   // throws if there is none
      windows.insert(g4.get<double>("physics.muonMaxPreAssignedDecayProperTime", 0.));
    }
    sqlite3_finalize(stmt);
    if (windows.size() != 1) {
      throw cet::exception("FamilySplitSource") << filename << ": " << windows.size() << " stage-2 (" << process_
                                                << ") configurations with a g4run, need one\n";
    }
    return *windows.begin();
  }

  void FamilySplitSourceDetail::readFile(std::string const& filename, art::FileBlock*& fb) {
    file_.reset(TFile::Open(filename.c_str()));
    if (!file_ || file_->IsZombie()) {
      throw cet::exception("FamilySplitSource") << "cannot open " << filename << "\n";
    }
    events_ = file_->Get<TTree>("Events");
    TTree* subRuns = file_->Get<TTree>("SubRuns");
    TTree* runs = file_->Get<TTree>("Runs");
    if (!events_ || !subRuns || !runs) {
      throw cet::exception("FamilySplitSource") << filename << ": missing Events, SubRuns or Runs tree\n";
    }
    checkBranches();
    // a file written before SimParticle had a weight reads weight 1 everywhere, so no family would be found
    bool hasWeight = false;
    if (TList const* infos = file_->GetStreamerInfoCache()) {
      for (TObject const* obj : *infos) {
        auto const* info = dynamic_cast<TStreamerInfo const*>(obj);
        if (info != nullptr && std::string(info->GetName()) == "mu2e::SimParticle" &&
            info->GetElements()->FindObject("_weight") != nullptr) {
          hasWeight = true;
          break;
        }
      }
    }
    if (!hasWeight) {
      throw cet::exception("FamilySplitSource") << filename << ": its SimParticles have no weight (written before "
                                                << "SimParticle::weight), so the split particles cannot be found\n";
    }
    rules_.setStream(stage2DecayWindow(filename), filename);
    requireKnownBranches(runs, {"RunAuxiliary"});
    std::set<std::string> knownSubRun{"SubRunAuxiliary"};
    forEach(subRunBranches(), [&](auto const& b) { knownSubRun.insert(b.name); });
    requireKnownBranches(subRuns, knownSubRun);
    delete eventAux_;   // ours, as the wrappers (Branch::attach)
    eventAux_ = nullptr;
    eventAuxBranch_ = events_->GetBranch("EventAuxiliary");
    eventAuxBranch_->SetAddress(&eventAux_);
    forEach(eventBranches(), [&](auto& b) { b.attach(events_); });

    // subrun products
    subRunProducts_.clear();
    art::SubRunAuxiliary* srAux = nullptr;
    subRuns->GetBranch("SubRunAuxiliary")->SetAddress(&srAux);
    forEach(subRunBranches(), [&](auto& b) { b.attach(subRuns); });
    for (Long64_t i = 0; i < subRuns->GetEntries(); ++i) {
      subRuns->GetBranch("SubRunAuxiliary")->GetEntry(i);
      SubRunProducts sp{srAux->beginTime(), srLive_.read(i), std::nullopt, std::nullopt};
      if (auto const* c = srCount_.readIfPresent(i)) { sp.count = *c; }
      if (auto const* n = srNorm_.readIfPresent(i)) { sp.norm = *n; }
      subRunProducts_.emplace(srAux->id(), sp);
    }
    subRuns->ResetBranchAddresses();
    forEach(subRunBranches(), [](auto& b) { b.release(); });
    delete srAux;
    if (subRunProducts_.count(lastSubRun_) != 0) {
      throw cet::exception("FamilySplitSource") << filename << ": " << lastSubRun_
                                                << " continues from the previous file; not handled\n";
    }

    nEntries_ = events_->GetEntries();
    entry_ = -1;
    j_ = 1;
    forced_.clear();
    fb = new art::FileBlock(art::FileFormatVersion(1, "FamilySplitSource"), filename);
  }

  void FamilySplitSourceDetail::closeCurrentFile() {
    if (events_) { events_->ResetBranchAddresses(); }
    forEach(eventBranches(), [](auto& b) { b.release(); });
    delete eventAux_;
    eventAux_ = nullptr;
    events_ = nullptr;
    file_.reset();
    lastRun_ = 0;   // art drops its run at a file boundary, so the next event needs a new one, also for the same run
  }

  bool FamilySplitSourceDetail::readNext(art::RunPrincipal* const&, art::SubRunPrincipal* const&,
                                         art::RunPrincipal*& outR, art::SubRunPrincipal*& outSR,
                                         art::EventPrincipal*& outE) {
    if (j_ > forced_.size()) {
      // the next input event that the muon-decay rule keeps
      do { ++entry_; } while (entry_ < nEntries_ && !rules_.keepByDecay(sims_.read(entry_)));
      if (entry_ >= nEntries_) {
        // subruns left without events are written alone, so that their livetime is kept
        for (auto const& [id, sp] : subRunProducts_) {
          if (!sp.written) {
            writeSubRun(id, sp.begin, outR, outSR);
            return true;
          }
        }
        return false;
      }
      if (eventAuxBranch_->GetEntry(entry_) <= 0 || eventAux_ == nullptr) {
        throw cet::exception("FamilySplitSource") << "cannot read EventAuxiliary entry " << entry_ << "\n";
      }
      // read every product of this input event once; the wrappers stay valid until the next entry
      forEach(eventBranches(), [&](auto& b) { b.read(entry_); });
      rules_.findForced(sims_.product(), simsPID_, forced_);
      if (forced_.size() + 1 > stride_) {
        throw cet::exception("FamilySplitSource") << forced_.size() << " families in one event, stride "
                                                  << stride_ << " too small\n";
      }
      // this event's own stripped weight: everything outside the families then adds up to exactly 1
      stripWeight_ = 1.;
      for (auto const& x : forced_) { stripWeight_ -= x.weight; }
      if (stripWeight_ < 0.) { ++nNegative_; }
      family_.clear();
      for (auto const& x : forced_) { family_[x.key] = static_cast<long>(x.key); }   // a family's own root
      j_ = 0;
      ++nIn_;
    }
    art::EventAuxiliary const& aux = *eventAux_;
    const art::Timestamp ts = aux.time();
    if (aux.subRunID() != lastSubRun_) { writeSubRun(aux.subRunID(), ts, outR, outSR); }
    const unsigned long ev = static_cast<unsigned long>(aux.event()) * stride_ + j_;
    if (ev > static_cast<unsigned long>(std::numeric_limits<int>::max())) {   // EventNtuple stores an int
      throw cet::exception("FamilySplitSource") << "event number " << aux.event() << " * stride overflows\n";
    }
    outE = sh_.makeEventPrincipal(aux.run(), aux.subRun(), static_cast<art::EventNumber_t>(ev), ts, false,
                                  art::EventAuxiliary::Mc);
    if (!checkedProcess_) {
      if (outE->processConfiguration().processName() != process_) {
        throw cet::exception("CONFIG") << "FamilySplitSource: process_name must be " << process_
                                       << " so that copied art::Ptr stay valid, not "
                                       << outE->processConfiguration().processName() << "\n";
      }
      checkedProcess_ = true;
    }

    SimParticleCollection const& sims = sims_.product();
    const long kept = j_ == 0 ? -2 : static_cast<long>(forced_[j_ - 1].key);
    auto wanted = [&](art::Ptr<SimParticle> const& p) {
      const long f = familyOf(p, sims);
      return f == -1 || f == kept;
    };
    // the copied Ptr into this event's SimParticles and GenParticles get this event as their getter (Ptr into the
    // stage-1 products keep theirs: those products are not in the event)
    art::EDProductGetter const* simsGetter = outE->productGetter(simsPID_);
    art::EDProductGetter const* genGetter = outE->productGetter(genPID_);
    auto repoint = [&](art::Ptr<SimParticle> const& p) {
      return p.id() == simsPID_ ? art::Ptr<SimParticle>(simsPID_, p.key(), simsGetter) : p;
    };
    // detector steps and trajectories are filtered, everything else is copied
    forEach(std::tie(sgs_, css_, crv_, surf_, vd_),
            [&](auto const& b) { b.put(keepIf(b.product(), wanted, repoint), *outE); });
    auto traj = std::make_unique<MCTrajectoryCollection>();
    for (auto const& [sim, t] : traj_.product()) {
      if (!wanted(sim)) { continue; }
      MCTrajectory copy(t);
      copy.sim() = repoint(t.sim());
      traj->emplace_hint(traj->end(), repoint(sim), std::move(copy));
    }
    traj_.put(std::move(traj), *outE);
    auto simsOut = std::make_unique<SimParticleCollection>(sims);
    for (auto& [key, p] : *simsOut) {
      p.parent() = repoint(p.parent());
      for (auto& d : p.daughters()) { d = repoint(d); }
      if (p.genParticle().id() == genPID_) { p.genParticle() = art::Ptr<GenParticle>(genPID_, p.genParticle().key(), genGetter); }
    }
    sims_.put(std::move(simsOut), *outE);
    auto primary = std::make_unique<PrimaryParticle>(primary_.product());
    for (auto& p : primary->modifySimParticles()) { p = repoint(p); }
    primary_.put(std::move(primary), *outE);
    forEach(std::tie(gen_, status_, crvStage1_, eids_, evLive_), [&](auto const& b) { b.putCopy(*outE); });
    const double w = rules_.baseWeight() * (j_ == 0 ? stripWeight_ : forced_[j_ - 1].weight);
    art::put_product_in_principal(std::make_unique<EventWeight>(w), *outE, weightLabel_);
    ++nOut_;
    if (j_ > 0) { ++nFamilies_; }
    ++j_;
    return true;
  }

} // namespace mu2e

DEFINE_ART_INPUT_SOURCE(art::Source<mu2e::FamilySplitSourceDetail>)
