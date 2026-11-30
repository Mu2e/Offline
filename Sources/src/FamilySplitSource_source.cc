// FamilySplitSource: one pass over cosmic stage-2 dts files made with Geant4 secondary splitting
// (Mu2eG4 physics.processCopies), writing for every input event
//   j = 0      the event with every split ("forced") family removed (the "stripped" event), and
//   j = 1..k   one event per forced family, holding the rest of the event plus that family only.
// Output event number = input event number * stride + j. Configuration: Production/JobConfig/cosmic/S2FamilySplitMain.fcl.
// One family per event lets downstream stages count events, and keeps two split alternatives of one interaction
// out of one event. Which particles are forced, and the muon-decay rule: FamilySplitRules.hh.
// Two approximations, both exact for single-particle rates: the stripped-event weight is a file average (below),
// and two forced particles never share an event, also when they came together (the e+ and e- of one pair-production
// draw, two copied stage-1 particles of one event), so effects of one on the reconstruction of the other are lost.
//
// Every output event carries an EventWeight (label `weightLabel`), times the base weight of the muon-decay rule:
//   family event:   the weight of its forced particle (1/N);
//   stripped event: 1 - S/E, S the sum of the forced families' weights and E the events kept, both from the
//                   FamilySplitSummary of the stage-2 FamilySplitCounter (`countsLabel`), summed over the file's
//                   SubRuns. The counter runs before the stage-2 event selection, so stage 2 may write only the
//                   events a later selection needs; the file's own events can only give less (checked).
// The weights add up to the events kept, so the dataset keeps the livetime of its input (CosmicLivetime is copied
// unchanged; every SubRun is written, also those left without events).
//
// Products are re-created with their stage-2 names, so the job's process_name must be the stage-2 one
// (`inputProcessName`): art derives a ProductID from the product name, so the art::Ptr in the copied products
// still point to the right collections. Ptr into the SimParticles and GenParticles get the output event as their
// getter. Detector steps (StrawGas, CaloShower, Crv, Surface, virtual-detector StepPointMC) and MC trajectories
// are filtered; all other products are copied, and any other input branch stops the job.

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

#include "Offline/DataProducts/inc/StageNormalization.hh"
#include "Offline/MCDataProducts/inc/CaloShowerStep.hh"
#include "Offline/MCDataProducts/inc/CosmicLivetime.hh"
#include "Offline/MCDataProducts/inc/CrvStep.hh"
#include "Offline/MCDataProducts/inc/EventWeight.hh"
#include "Offline/MCDataProducts/inc/FamilySplitSummary.hh"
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
      void attach(TTree* tree) {
        branch = tree->GetBranch(name.c_str());
        wrapper = nullptr;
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
      fhicl::Atom<std::string> countsLabel{fhicl::Name("countsLabel"),
          fhicl::Comment("module label of the stage-2 FamilySplitCounter (its FamilySplitSummary, in every SubRun)")};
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
    Branch<FamilySplitSummary, art::InSubRun> srSummary_{"", ""};   // stage-2 counts: read, not passed on
    std::string triggerResultsName_;
    struct SubRunProducts {
      art::Timestamp begin;
      CosmicLivetime livetime;
      std::optional<GenEventCount> count;          // not present in every SubRun
      std::optional<StageNormalization> norm;
      FamilySplitSummary summary;
      bool written = false;
    };
    std::map<art::SubRunID, SubRunProducts> subRunProducts_;

    // state
    Long64_t nEntries_ = 0, entry_ = -1;
    std::vector<char> keep_;                                  // per input entry, after the muon-decay rule
    std::vector<Forced> forced_;                              // the forced particles of the current input event
    std::unordered_map<size_t, long> family_;                 // particle key -> forced key or -1
    size_t j_ = 1;                                            // next output index of the current input event
    double stripWeight_ = 1.;
    art::RunNumber_t lastRun_ = 0;
    art::SubRunID lastSubRun_;
    bool checkedProcess_ = false;

    // totals
    unsigned long nIn_ = 0, nOut_ = 0, nFamilies_ = 0;

    void writeSubRun(art::SubRunID const& id, art::Timestamp const& ts,
                     art::RunPrincipal*& outR, art::SubRunPrincipal*& outSR);
    long familyOf(art::Ptr<SimParticle> const& ptr, SimParticleCollection const& sims);
    void checkBranches();
  };

  FamilySplitSourceDetail::FamilySplitSourceDetail(Parameters const& conf, art::ProductRegistryHelper& rh,
                                                   art::SourceHelper const& sh)
    : sh_(sh)
    , rules_(conf().rules())
    , stride_(conf().stride())
    , weightLabel_(conf().weightLabel())
    , process_(conf().inputProcessName()) {
    srSummary_ = Branch<FamilySplitSummary, art::InSubRun>(conf().countsLabel(), "");
    srSummary_.setName(process_);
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
              << " family events " << nFamilies_ << "; events with several primary muons (approximate) "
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
    requireKnownBranches(runs, {"RunAuxiliary"});
    std::set<std::string> knownSubRun{"SubRunAuxiliary", srSummary_.name};
    forEach(subRunBranches(), [&](auto const& b) { knownSubRun.insert(b.name); });
    requireKnownBranches(subRuns, knownSubRun);
    eventAux_ = nullptr;
    eventAuxBranch_ = events_->GetBranch("EventAuxiliary");
    eventAuxBranch_->SetAddress(&eventAux_);
    forEach(eventBranches(), [&](auto& b) { b.attach(events_); });

    // subrun products, and the stage-2 counts (FamilySplitSummary: read, not passed on)
    subRunProducts_.clear();
    art::SubRunAuxiliary* srAux = nullptr;
    subRuns->GetBranch("SubRunAuxiliary")->SetAddress(&srAux);
    forEach(subRunBranches(), [&](auto& b) { b.attach(subRuns); });
    srSummary_.attach(subRuns);
    for (Long64_t i = 0; i < subRuns->GetEntries(); ++i) {
      subRuns->GetBranch("SubRunAuxiliary")->GetEntry(i);
      SubRunProducts sp{srAux->beginTime(), srLive_.read(i), std::nullopt, std::nullopt, srSummary_.read(i)};
      if (auto const* c = srCount_.readIfPresent(i)) { sp.count = *c; }
      if (auto const* n = srNorm_.readIfPresent(i)) { sp.norm = *n; }
      rules_.checkRule(sp.summary, filename);
      subRunProducts_.emplace(srAux->id(), sp);
    }
    subRuns->ResetBranchAddresses();
    if (subRunProducts_.count(lastSubRun_) != 0) {
      throw cet::exception("FamilySplitSource") << filename << ": " << lastSubRun_
                                                << " continues from the previous file; not handled\n";
    }

    // first pass over the SimParticles: the muon-decay rule, and the file's own counts, which can only be less
    // than the stage-2 counts (taken before the stage-2 event selection)
    nEntries_ = events_->GetEntries();
    keep_.assign(nEntries_, 0);
    FamilySplitSummary file, s2;
    for (Long64_t i = 0; i < nEntries_; ++i) {
      keep_[i] = rules_.count(sims_.read(i), simsPID_, file);
    }
    for (auto const& [id, sp] : subRunProducts_) { s2.aggregate(sp.summary); }
    const double tol = 1.e-9 * std::max(1., s2.sumWeights());
    if (file.nEvents() > s2.nEvents() || file.nKept() > s2.nKept() || file.sumWeights() > s2.sumWeights() + tol) {
      throw cet::exception("FamilySplitSource") << filename << ": the file has more than its stage-2 counts "
                                                << srSummary_.name << ": events " << file.nEvents() << " > "
                                                << s2.nEvents() << " or kept " << file.nKept() << " > " << s2.nKept()
                                                << " or family weights " << file.sumWeights() << " > "
                                                << s2.sumWeights() << "\n";
    }
    stripWeight_ = s2.nKept() > 0 ? 1. - s2.sumWeights() / static_cast<double>(s2.nKept()) : 1.;
    std::cout << "FamilySplitSource: " << filename << ": stage-2 counts (" << srSummary_.name << ") "
              << s2.nEvents() << " events, " << s2.nKept() << " kept, sum of family weights " << s2.sumWeights()
              << ", stripped-event weight " << stripWeight_ << ", base weight " << rules_.baseWeight() << "; file "
              << file.nEvents() << " events, " << file.nKept() << " kept, sum of family weights "
              << file.sumWeights() << std::endl;
    entry_ = -1;
    j_ = 1;
    forced_.clear();
    fb = new art::FileBlock(art::FileFormatVersion(1, "FamilySplitSource"), filename);
  }

  void FamilySplitSourceDetail::closeCurrentFile() {
    if (events_) { events_->ResetBranchAddresses(); }
    events_ = nullptr;
    file_.reset();
    lastRun_ = 0;   // art drops its run at a file boundary, so the next event needs a new one, also for the same run
  }

  bool FamilySplitSourceDetail::readNext(art::RunPrincipal* const&, art::SubRunPrincipal* const&,
                                         art::RunPrincipal*& outR, art::SubRunPrincipal*& outSR,
                                         art::EventPrincipal*& outE) {
    if (j_ > forced_.size()) {
      do { ++entry_; } while (entry_ < nEntries_ && !keep_[entry_]);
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
