// FamilySplitRules: which particles of a cosmic stage-2 event made with Geant4 secondary splitting are forced
// (split) and with which factor, and which events the muon-decay rule keeps. Used by FamilySplitSource, which
// writes one event per forced family.
//
// A forced particle is one of N alternatives Geant4 made, each with 1/N of its parent's weight: a secondary of a
// copied interaction (Mu2eG4 physics.processCopies) or a copied stage-1 e+-/gamma primary (StepPointMCCopier,
// inputs.primaryWeights). Its family is itself and its descendants, which inherit its weight (SimParticle::weight),
// so a forced particle is one whose weight is below its parent's (1 for a primary) by an integer factor N >= 2.
// The family's weight is the forced particle's own weight.
//
// Muon decays in flight (muonDecayWindow = T > 0, proper time in ns) can come from a second stage-2 stream in which
// Mu2eG4 physics.muonMaxPreAssignedDecayProperTime = T makes every stage-2 muon decay within T. The stream of an
// input file is that stage-2 setting (setStream). Only stage-2 primary muons that decay in flight count (end
// momentum > 0):
//   main stream   (not set):  events whose primary muon decays in flight before T are dropped;
//   forced stream (set to T): only those events are kept, every weight times 1 - exp(-T / 2196.98 ns).
// Each stream normalized to its own livetime, the two add up to the unbiased sample: exact for one primary muon per
// event, approximate (and counted) for several. Approximate also for muons made in the event: the forced stream
// forces their decays too, without a weight for it (rare: they must decay in flight to matter).
#ifndef Sources_inc_FamilySplitRules_hh
#define Sources_inc_FamilySplitRules_hh

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "canvas/Persistency/Provenance/ProductID.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"

#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/MCDataProducts/inc/ProcessCode.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"

namespace mu2e {

  class FamilySplitRules {
  public:
    struct Config {
      fhicl::Atom<double> muonDecayWindow{fhicl::Name("muonDecayWindow"),
          fhicl::Comment("[ns] proper time; 0: muon decays not treated. Main-stream input: drop events whose stage-2\n"
                         "primary muon decays in flight before it. Forced-stream input (made with\n"
                         "muonMaxPreAssignedDecayProperTime, which must equal it): keep only those events, weight times\n"
                         "1 - exp(-muonDecayWindow / 2196.98 ns)"), 0.};
    };

    struct Forced { size_t key; double weight; };    // weight: the forced particle's track weight

    explicit FamilySplitRules(Config const& conf) : window_(conf.muonDecayWindow()) {
      if (window_ < 0.) { throw cet::exception("CONFIG") << "FamilySplitRules: muonDecayWindow < 0\n"; }
    }

    // the stream of an input file from its stage-2 Mu2eG4 muonMaxPreAssignedDecayProperTime (0: not set); all files
    // of a job must be of one stream, each normalized to its own livetime
    void setStream(double stage2Window, std::string const& where) {
      const bool forced = stage2Window > 0.;
      if (forced && std::abs(stage2Window - window_) > 1.e-9 * stage2Window) {
        throw cet::exception("FamilySplitRules") << where << ": stage 2 forced muon decays within " << stage2Window
                                                 << " ns, but muonDecayWindow is " << window_ << "\n";
      }
      if (streamSet_ && forced != forcedStream_) {
        throw cet::exception("FamilySplitRules") << where << ": the main and forced muon-decay streams in one job\n";
      }
      streamSet_ = true;
      forcedStream_ = forced;
      baseWeight_ = forced ? -std::expm1(-window_ / 2196.98) : 1.;   // the muon lifetime in Geant4, ns
    }

    double baseWeight() const { return baseWeight_; }
    unsigned long nMultiMuon() const { return nMultiMuon_; }
    unsigned long nLateForced() const { return nLateForced_; }

    // the muon-decay rule of the stream (setStream): false if the event is dropped
    bool keepByDecay(SimParticleCollection const& sims) {
      if (window_ <= 0.) { return true; }
      unsigned nMu = 0;
      double first = std::numeric_limits<double>::max();     // earliest decay of a primary muon, proper time
      for (auto const& kv : sims) {
        SimParticle const& p = kv.second;
        if (std::abs(p.pdgId()) != PDGCode::mu_minus || !isPrimary(p)) { continue; }
        ++nMu;
        if (isDecay(p.stoppingCode()) && inFlight(p)) {
          first = std::min(first, static_cast<double>(p.endProperTime() - p.startProperTime()));
        }
      }
      if (nMu > 1) { ++nMultiMuon_; }
      bool keep;
      if (!forcedStream_) {
        keep = !(first < window_);
      } else {
        keep = first <= window_ * (1. + 1.e-6);
        if (!keep && first < std::numeric_limits<double>::max()) { ++nLateForced_; }
      }
      return keep;
    }

    // the forced particles of an event; simsPID is the ProductID of `sims`
    void findForced(SimParticleCollection const& sims, art::ProductID const& simsPID, std::vector<Forced>& out) const {
      out.clear();
      for (auto const& kv : sims) {
        SimParticle const& p = kv.second;
        if (static_cast<int>(p.simStage()) != kStage2) { continue; }   // the collection holds stage-1 particles too
        // a stage-2 primary's parent is a stage-1 particle, in another collection
        SimParticle const* par = (p.hasParent() && p.parent().id() == simsPID) ?
                                 sims.getOrNull(cet::map_vector_key(p.parent().key())) : nullptr;
        Forced x{};
        if (isForced(p, kv.first.asUint(), par, x)) { out.push_back(x); }
      }
    }

  private:
    static bool isDecay(ProcessCode const& c) { return c == ProcessCode::Decay || c == ProcessCode::DecayWithSpin; }
    static bool inFlight(SimParticle const& muon) { return muon.endMomentum().vect().mag() > 0.; }
    static constexpr int kStage2 = 1;   // simStage of the stage-2 particles (S2Inputs.simStageOverride)
    static bool isPrimary(SimParticle const& p) {
      return static_cast<int>(p.simStage()) == kStage2 && p.creationCode() == ProcessCode::mu2ePrimary;
    }
    // is p (key `key`, parent `par` in the same collection, or nullptr if the parent is not in it) a forced
    // particle (see the top of this file)?
    bool isForced(SimParticle const& p, size_t key, SimParticle const* par, Forced& out) const {
      constexpr double tol = 1.e-6;
      const double w = p.weight();
      if (!(w > 0.)) {
        throw cet::exception("FamilySplitRules") << "SimParticle " << key << " has weight " << w << "\n";
      }
      const bool primary = isPrimary(p);
      if (par == nullptr && !primary) {
        if (std::abs(w - 1.) > tol) {
          throw cet::exception("FamilySplitRules") << "SimParticle " << key << " has weight " << w
                                                   << " but its parent is not in the collection\n";
        }
        return false;
      }
      const double wp = primary ? 1. : par->weight();                // a stage-2 primary against weight 1
      if (!(wp > 0.) || w > wp * (1. + tol)) {
        throw cet::exception("FamilySplitRules") << "SimParticle " << key << " has weight " << w << ", its parent "
                                                 << p.parent().key() << " " << wp
                                                 << ": a weight above the parent's (Russian roulette) is not handled\n";
      }
      if (w >= wp * (1. - tol)) { return false; }
      const double f = wp / w;
      const double n = std::round(f);
      if (n < 2. || std::abs(f - n) > tol * n) {
        throw cet::exception("FamilySplitRules") << "SimParticle " << key << ": weight " << w << ", parent weight " << wp
                                                 << ", split factor " << f << " is not an integer >= 2\n";
      }
      out = {key, w};
      return true;
    }

    double window_ = 0., baseWeight_ = 1.;
    bool forcedStream_ = false, streamSet_ = false;
    unsigned long nMultiMuon_ = 0, nLateForced_ = 0;
  };

} // namespace mu2e

#endif /* Sources_inc_FamilySplitRules_hh */
