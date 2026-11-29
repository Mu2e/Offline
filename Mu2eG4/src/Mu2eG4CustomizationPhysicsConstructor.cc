// Original author  K.L.Genser
// A constructor implementing Mu2e specific customizations

// C++ includes
#include <map>
#include <string>
#include <utility>
#include <vector>

// Mu2e includes
#include "Offline/Mu2eG4/inc/Mu2eG4CustomizationPhysicsConstructor.hh"
#include "Offline/Mu2eG4/inc/Mu2eG4ProcessCopier.hh"
#include "Offline/Mu2eG4/inc/customizeChargedPionDecay.hh"
#include "Offline/Mu2eG4/inc/toggleProcesses.hh"

// Framework includes
#include "cetlib_except/exception.h"

// G4 includes
#include "Geant4/G4BuilderType.hh"
#include "Geant4/G4Threading.hh"
#include "Geant4/G4EmParameters.hh"
#include "Geant4/G4ParticleTable.hh"
#include "Geant4/G4ProcessManager.hh"
#include "Geant4/G4Region.hh"
#include "Geant4/G4RegionStore.hh"

// factory
#include "Geant4/G4PhysicsConstructorFactory.hh"
//

namespace {

  // Replace each requested process of each requested particle by a Mu2eG4ProcessCopier that wraps it.
  // Runs on the master and on every worker thread in the same order, so the process lists stay aligned
  // (Geant4 pairs a worker's process with the master's one by its index in the list).
  void activateProcessCopies(const mu2e::Mu2eG4Config::Physics& phys,
                             const mu2e::Mu2eG4Config::Debug& debug) {

    std::vector<mu2e::Mu2eG4Config::ProcessCopies> requests;
    if (!phys.processCopies(requests)) { return; }

    using Copies = mu2e::Mu2eG4ProcessCopier::Copies;
    struct Plan {
      Copies everywhere;   // factor 1: not requested everywhere
      std::vector<std::pair<const G4Region*, Copies>> regions;
    };
    std::map<std::pair<std::string, std::string>, Plan> plans;   // (particle, process)
    G4RegionStore* regionStore = G4RegionStore::GetInstance();
    for (const auto& req : requests) {
      const std::string pname = req.process();
      const Copies copies{req.factor(), req.maxEnergy()};
      if (copies.factor < 2) {
        throw cet::exception("BADINPUT")
          << "physics.processCopies: factor for " << pname << " must be >= 2, got " << copies.factor << "\n";
      }
      if (copies.maxEnergy < 0.) {
        throw cet::exception("BADINPUT")
          << "physics.processCopies: maxEnergy for " << pname << " must be >= 0, got " << copies.maxEnergy << "\n";
      }
      if (req.particles().empty()) {
        throw cet::exception("BADINPUT") << "physics.processCopies: no particles for " << pname << "\n";
      }
      std::vector<std::string> rnames;
      const bool hasRegions = req.regions(rnames);
      if (hasRegions && rnames.empty()) {
        throw cet::exception("BADINPUT")
          << "physics.processCopies: empty region list for " << pname << " (leave it out for everywhere)\n";
      }
      for (const auto& part : req.particles()) {
        Plan& plan = plans[{part, pname}];
        if (plan.everywhere.factor > 1 || (!hasRegions && !plan.regions.empty())) {
          throw cet::exception("BADINPUT")
            << "physics.processCopies: " << pname << " of " << part
            << " is requested everywhere and again in other entries\n";
        }
        if (!hasRegions) { plan.everywhere = copies; continue; }
        for (const auto& rname : rnames) {
          const G4Region* region = regionStore->GetRegion(rname, false);
          if (region == nullptr) {
            throw cet::exception("BADINPUT") << "physics.processCopies: unknown G4Region " << rname << "\n";
          }
          for (const auto& r : plan.regions) {
            if (r.first == region) {
              throw cet::exception("BADINPUT") << "physics.processCopies: G4Region " << rname << " given twice for "
                                               << pname << " of " << part << "\n";
            }
          }
          plan.regions.emplace_back(region, copies);
        }
      }
    }

    const bool print = G4Threading::IsMasterThread() || debug.diagLevel() > 0;
    G4ParticleTable* ptable = G4ParticleTable::GetParticleTable();
    for (const auto& [key, plan] : plans) {
      const auto& [part, pname] = key;
      G4ParticleDefinition* particle = ptable->FindParticle(part);
      if (particle == nullptr) {
        throw cet::exception("BADINPUT") << "physics.processCopies: unknown particle " << part << "\n";
      }
      G4ProcessManager* pmanager = particle->GetProcessManager();
      if (pmanager == nullptr) {
        throw cet::exception("BADINPUT") << "physics.processCopies: " << part << " has no process manager\n";
      }
      G4VProcess* proc = nullptr;
      G4ProcessVector* plist = pmanager->GetProcessList();
      for (G4int j = 0; j < pmanager->GetProcessListLength(); ++j) {
        if ((*plist)[j]->GetProcessName() == pname) {
          if (proc != nullptr) {
            throw cet::exception("BADINPUT") << "physics.processCopies: " << part << " has two processes named "
                                             << pname << "\n";
          }
          proc = (*plist)[j];
        }
      }
      if (proc == nullptr) {
        throw cet::exception("BADINPUT") << "physics.processCopies: " << part << " has no process named " << pname << "\n";
      }
      if (dynamic_cast<G4WrapperProcess*>(proc) != nullptr) {
        throw cet::exception("BADINPUT") << "physics.processCopies: " << pname << " of " << part
                                         << " is already wrapped\n";
      }
      const G4int ordAtRest = pmanager->GetProcessOrdering(proc, idxAtRest);
      const G4int ordAlongStep = pmanager->GetProcessOrdering(proc, idxAlongStep);
      const G4int ordPostStep = pmanager->GetProcessOrdering(proc, idxPostStep);
      if (ordPostStep < 0) {
        throw cet::exception("BADINPUT") << "physics.processCopies: " << pname << " of " << part
                                         << " has no discrete (PostStep) part\n";
      }
      if (pmanager->RemoveProcess(proc) != proc) {
        throw cet::exception("BADINPUT") << "physics.processCopies: could not remove " << pname << " of " << part << "\n";
      }
      auto* copier = new mu2e::Mu2eG4ProcessCopier(proc, plan.everywhere, plan.regions);
      if (pmanager->AddProcess(copier, ordAtRest, ordAlongStep, ordPostStep) < 0) {
        throw cet::exception("BADINPUT") << "physics.processCopies: could not add the copier of " << pname
                                         << " to " << part << "\n";
      }
      if (copier->GetProcessName() != pname) {
        throw cet::exception("BADINPUT") << "physics.processCopies: copier of " << pname << " is named "
                                         << copier->GetProcessName() << "\n";
      }
      if (print) {
        G4cout << "Mu2eG4 processCopies: " << pname << " of " << part << " (ordering " << ordAtRest << " "
               << ordAlongStep << " " << ordPostStep << ")";
        auto show = [](const Copies& c) {
          G4cout << c.factor;
          if (c.maxEnergy > 0.) { G4cout << " (once above " << c.maxEnergy << " MeV)"; }
        };
        if (plan.everywhere.factor > 1) { G4cout << " factor "; show(plan.everywhere); G4cout << " everywhere"; }
        for (const auto& r : plan.regions) { G4cout << " " << r.first->GetName() << ":"; show(r.second); }
        G4cout << G4endl;
      }
    }
  }

} // namespace

namespace mu2e {

  G4_DECLARE_PHYSCONSTR_FACTORY(Mu2eG4CustomizationPhysicsConstructor);

  Mu2eG4CustomizationPhysicsConstructor::
  Mu2eG4CustomizationPhysicsConstructor(const Mu2eG4Config::Physics* phys
                                        , const Mu2eG4Config::Debug* debug
                                        , const Mu2eG4ResourceLimits* lim
                                        )
    : G4VPhysicsConstructor("Mu2eCustomizations",bUnknown)
    , phys_(phys)
    , debug_(debug)
    , mu2elimits_(lim)
      // bUnknown disables duplication check for physics builder type
  {}

  // default constructor required by G4PhysicsConstructorFactory; fixme: check, also pset_?
  Mu2eG4CustomizationPhysicsConstructor::
  Mu2eG4CustomizationPhysicsConstructor()
    : G4VPhysicsConstructor("Mu2eCustomizations",bUnknown)
    , phys_(nullptr)
    , debug_(nullptr)
    , mu2elimits_(nullptr)
  {}

  void Mu2eG4CustomizationPhysicsConstructor::ConstructParticle()
  {
    // Empty on purpose, for now
  }

  void Mu2eG4CustomizationPhysicsConstructor::ConstructProcess()
  {

    if (debug_->diagLevel()>0) {
      G4cout << "Mu2eG4CustomizationPhysicsConstructor::"
             << __func__ << " Called" << G4endl;
    }

    if(G4Threading::IsMasterThread()) {

      // G4 does not include pi+ -> e+ nu + cc. Fix that in one of several ways.
      // decay tables are common
      customizeChargedPionDecay(*phys_, *debug_);

    }

    // Switch off the decay of some particles
    switchDecayOff(*phys_, *debug_);

    // add conditional and special mu2e processes
    addUserProcesses(*phys_, *debug_, *mu2elimits_);

    // swap Bertini Cascade with Precompound model in G4MuonMinusCapture if requested
    switchCaptureDModel(*phys_, *debug_);

    // repeat the interactions of some processes (muon knock-ons, bremsstrahlung, pair production, decays in
    // flight) if requested: Geant4 secondary splitting with any number of secondaries
    activateProcessCopies(*phys_, *debug_);

    // use more accurate boundary crossing algorithm for muons and hadrons
    // place this late in the setup sequence to avoid a subsequent change
    if (phys_->setMuHadLateralDisplacement()) {
      G4EmParameters* params = G4EmParameters::Instance();
      params->SetMuHadLateralDisplacement(true);
    }

    { bool disableEnergyLossFluctuations = false; // they are enabled by deafult
      if (phys_->disableEnergyLossFluctuations(disableEnergyLossFluctuations)) {
        if (disableEnergyLossFluctuations) {
          if (debug_->diagLevel()>0) {
            G4cout << __func__
                   << " Turning off energy loss fluctuations "
                   << G4endl;
          }
          G4EmParameters* params = G4EmParameters::Instance();
          params->SetLossFluctuations(!disableEnergyLossFluctuations);
        }
      }
    }

#if G4VERSION>4110
    { unsigned int energyLossFluctuationModel = 2; // 2 is geant4 11.1 default
      if (phys_->setEnergyLossFluctuationModel(energyLossFluctuationModel)) {
        if (debug_->diagLevel()>0) {
          G4cout << __func__
                 << " Setting energy loss fluctuations model to: "
                 << energyLossFluctuationModel
                 << G4endl;
        }
        G4EmParameters* params = G4EmParameters::Instance();
        // a potential maintance point, 3 options as of Geant4 11.1
        G4EmFluctuationType fluctType = fDummyFluctuation; // actually a model
        if (energyLossFluctuationModel == 0) { fluctType = fDummyFluctuation; }
        else if (energyLossFluctuationModel == 1) { fluctType = fUniversalFluctuation; }
        else if (energyLossFluctuationModel == 2) { fluctType = fUrbanFluctuation; }
        else {
          throw cet::exception("BADINPUT")
            << "Mu2eG4CustomizationPhysicsConstructor::ConstructProcess() Error: unknown energyLossFluctuationModel: "
            << energyLossFluctuationModel
            << "\n";
        }
        params->SetFluctuationType(fluctType);
      }
    }
#endif

  }

}
