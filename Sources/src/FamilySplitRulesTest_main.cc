// FamilySplitRulesTest: checks FamilySplitRules (Sources/inc/FamilySplitRules.hh) on hand-made SimParticle
// collections: which particles are forced and with which weight, the throws, and the muon-decay rule of each stream.
// Prints one line per failed check; exits 0 if every check passes. Run it by hand after a change to the rules.

#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "CLHEP/Vector/LorentzVector.h"
#include "CLHEP/Vector/ThreeVector.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "canvas/Persistency/Provenance/ProductID.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/types/Table.h"

#include "Offline/Sources/inc/FamilySplitRules.hh"

using namespace mu2e;

namespace {
  int nFailed = 0, nChecks = 0;
  void check(bool ok, std::string const& what) {
    ++nChecks;
    if (!ok) {
      ++nFailed;
      std::cout << "FAILED: " << what << std::endl;
    }
  }
  void checkThrows(std::function<void()> const& f, std::string const& what) {
    bool threw = false;
    try { f(); } catch (cet::exception const&) { threw = true; }
    check(threw, what + " throws");
  }

  const art::ProductID kSims{1};        // the collection's own ProductID
  const art::ProductID kStage1{2};      // a stage-1 collection, not in the event
  constexpr unsigned kStage2 = 1;

  FamilySplitRules makeRules(double window) {
    fhicl::ParameterSet ps;
    ps.put("muonDecayWindow", window);
    fhicl::Table<FamilySplitRules::Config> t{ps};
    return FamilySplitRules{t()};
  }

  // a particle of key `key`, stage `stage`, parent `parent` (a key in kSims, or -1: a stage-2 primary, whose parent
  // is a stage-1 particle in another collection)
  void add(SimParticleCollection& sims, size_t key, unsigned stage, long parent, PDGCode::type pdg, double weight) {
    const bool primary = parent < 0;
    art::Ptr<SimParticle> par = primary ? art::Ptr<SimParticle>(kStage1, 7, nullptr)
                                        : art::Ptr<SimParticle>(kSims, static_cast<size_t>(parent), nullptr);
    SimParticle p(cet::map_vector_key(key), stage, par, pdg, art::Ptr<GenParticle>(), CLHEP::Hep3Vector(),
                  CLHEP::HepLorentzVector(), 0., 0., 0, 0,
                  primary ? ProcessCode(ProcessCode::mu2ePrimary) : ProcessCode(ProcessCode::muIoni));
    p.setWeight(weight);
    sims[cet::map_vector_key(key)] = p;
  }

  // a stage-2 primary muon that ends at proper time `tau` (ns) by `code`, in flight if `inFlight`
  void addMuon(SimParticleCollection& sims, size_t key, double tau, ProcessCode::enum_type code, bool inFlight) {
    add(sims, key, kStage2, -1, PDGCode::mu_minus, 1.);
    SimParticle& m = sims[cet::map_vector_key(key)];
    m.addEndInfo(CLHEP::Hep3Vector(), CLHEP::HepLorentzVector(inFlight ? 100. : 0., 0., 0., 150.), 0., tau, 0, 0,
                 ProcessCode(code), 0., 1, 1.);
  }

  std::vector<FamilySplitRules::Forced> forcedOf(SimParticleCollection const& sims) {
    std::vector<FamilySplitRules::Forced> out;
    makeRules(0.).findForced(sims, kSims, out);
    return out;
  }
} // namespace

int main() {
  // which particles are forced
  {
    SimParticleCollection sims;
    add(sims, 1, kStage2, -1, PDGCode::mu_minus, 1.);       // the primary muon
    add(sims, 2, kStage2, 1, PDGCode::e_minus, 0.1);        // a knock-on of a 10-fold copied interaction: forced
    add(sims, 3, kStage2, 2, PDGCode::gamma, 0.1);          // its bremsstrahlung gamma: in its family, not forced
    add(sims, 4, kStage2, 1, PDGCode::e_minus, 1.);         // a knock-on not copied
    add(sims, 5, kStage2, -1, PDGCode::gamma, 0.25);        // a stage-1 gamma copied 4 times: forced
    add(sims, 6, 0, -1, PDGCode::mu_minus, 1.);             // a stage-1 particle: skipped
    add(sims, 7, kStage2, 4, PDGCode::e_minus, 0.5);        // a 2-fold copy below a weight-1 particle: forced
    add(sims, 8, kStage2, 2, PDGCode::e_minus, 0.02);       // a 5-fold copy inside a family (nested): forced
    auto f = forcedOf(sims);
    check(f.size() == 4, "four forced particles, found " + std::to_string(f.size()));
    if (f.size() == 4) {
      check(f[0].key == 2 && std::abs(f[0].weight - 0.1) < 1e-12, "knock-on forced with weight 0.1");
      check(f[1].key == 5 && std::abs(f[1].weight - 0.25) < 1e-12, "copied stage-1 primary forced with weight 0.25");
      check(f[2].key == 7 && std::abs(f[2].weight - 0.5) < 1e-12, "2-fold copy forced with weight 0.5");
      check(f[3].key == 8 && std::abs(f[3].weight - 0.02) < 1e-12, "nested copy forced with its own weight 0.02");
    }
    SimParticleCollection none;
    add(none, 1, kStage2, -1, PDGCode::mu_minus, 1.);
    add(none, 2, kStage2, 1, PDGCode::e_minus, 1.);
    check(forcedOf(none).empty(), "no forced particle without splitting");
  }

  // the throws
  {
    SimParticleCollection up;                               // Russian roulette: a weight above the parent's
    add(up, 1, kStage2, -1, PDGCode::mu_minus, 0.5);
    add(up, 2, kStage2, 1, PDGCode::e_minus, 1.);
    checkThrows([&] { forcedOf(up); }, "a weight above the parent's");
    SimParticleCollection frac;                             // factor 2.5
    add(frac, 1, kStage2, -1, PDGCode::mu_minus, 1.);
    add(frac, 2, kStage2, 1, PDGCode::e_minus, 0.4);
    checkThrows([&] { forcedOf(frac); }, "a non-integer split factor");
    SimParticleCollection orphan;                           // parent key 9 not in the collection, weight not 1
    add(orphan, 2, kStage2, 9, PDGCode::e_minus, 0.1);
    checkThrows([&] { forcedOf(orphan); }, "a weight below 1 with the parent missing");
    SimParticleCollection orphan1;                          // the same with weight 1: not forced, no throw
    add(orphan1, 2, kStage2, 9, PDGCode::e_minus, 1.);
    check(forcedOf(orphan1).empty(), "weight 1 with the parent missing is not forced");
    SimParticleCollection zero;
    add(zero, 1, kStage2, -1, PDGCode::mu_minus, 0.);
    checkThrows([&] { forcedOf(zero); }, "weight 0");
    checkThrows([] { makeRules(-1.); }, "muonDecayWindow < 0");
  }

  // the muon-decay rule
  {
    auto event = [](double tau, ProcessCode::enum_type code, bool inFlight) {
      SimParticleCollection sims;
      addMuon(sims, 1, tau, code, inFlight);
      return sims;
    };
    const auto early = event(30., ProcessCode::Decay, true);         // decays in flight within 50 ns
    const auto late = event(70., ProcessCode::Decay, true);          // after 50 ns
    const auto atRest = event(30., ProcessCode::Decay, false);       // a decay at rest does not count
    const auto spin = event(30., ProcessCode::DecayWithSpin, true);
    const auto captured = event(30., ProcessCode::muMinusCaptureAtRest, true);

    auto off = makeRules(0.);
    off.setStream(0., "test");
    check(off.keepByDecay(early) && off.keepByDecay(late), "window 0 keeps every event");
    check(off.baseWeight() == 1., "window 0: base weight 1");

    auto mainStream = makeRules(50.);
    mainStream.setStream(0., "test");
    check(!mainStream.keepByDecay(early), "main stream drops a decay in flight within the window");
    check(!mainStream.keepByDecay(spin), "main stream drops a DecayWithSpin in flight within the window");
    check(mainStream.keepByDecay(late), "main stream keeps a decay after the window");
    check(mainStream.keepByDecay(atRest), "main stream keeps a decay at rest");
    check(mainStream.keepByDecay(captured), "main stream keeps a muon that does not decay");
    check(mainStream.baseWeight() == 1., "main stream: base weight 1");

    auto forced = makeRules(50.);
    forced.setStream(50., "test");
    check(forced.keepByDecay(early), "forced stream keeps a decay in flight within the window");
    check(!forced.keepByDecay(late), "forced stream drops a decay after the window");
    check(!forced.keepByDecay(atRest), "forced stream drops a decay at rest");
    check(forced.nLateForced() == 1, "forced stream counts the late decay");
    check(std::abs(forced.baseWeight() - (1. - std::exp(-50. / 2196.98))) < 1e-15,
          "forced stream: base weight 1 - exp(-T / 2196.98 ns)");

    SimParticleCollection two = early;                    // two primary muons: counted as approximate
    addMuon(two, 2, 70., ProcessCode::Decay, true);
    mainStream.keepByDecay(two);
    check(mainStream.nMultiMuon() == 1, "an event with two primary muons is counted");

    checkThrows([] { makeRules(50.).setStream(40., "test"); }, "a stage-2 window other than muonDecayWindow");
    checkThrows([] { auto r = makeRules(50.); r.setStream(0., "a"); r.setStream(50., "b"); }, "main then forced stream");
    checkThrows([] { auto r = makeRules(50.); r.setStream(50., "a"); r.setStream(0., "b"); }, "forced then main stream");
    checkThrows([] { makeRules(0.).setStream(50., "test"); }, "a forced-stream file with muonDecayWindow 0");
  }

  std::cout << "FamilySplitRulesTest: " << nChecks - nFailed << " of " << nChecks << " checks passed" << std::endl;
  return nFailed == 0 ? 0 : 1;
}
