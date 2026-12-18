#ifndef Mu2eG4_Mu2eG4ProcessCopier_hh
#define Mu2eG4_Mu2eG4ProcessCopier_hh
//
// Mu2eG4ProcessCopier wraps a Geant4 process and makes its discrete interaction (PostStepDoIt) N times
// where it happens. The secondaries of all N samples are kept, each with its weight divided by N; the
// primary continues with the final state of the last sample. Each sample is an independent draw of the
// same interaction, so every quantity carried by the secondaries keeps its expectation, and the primary
// is as after one unbiased interaction.
//
// With an energy limit, a secondary whose kinetic energy is above it is kept only from the last sample,
// with its weight not divided; those of the other samples are deleted. The last sample is one unbiased
// draw, so the hard secondaries keep their expectation too, and they are made once, as without copies,
// together with the primary's final state. This stops a rare hard interaction (a 100 GeV bremsstrahlung
// photon) from starting N showers in one event.
//
// It works for any number of secondaries (pair production) and for decays in flight. Decays at rest
// (AtRestDoIt) and the continuous part (AlongStepDoIt) are passed through unchanged.
//
// The wrapper keeps the name, type and subtype of the wrapped process and gives the secondaries the creator process
// the wrapped one names, so the creation codes of the secondaries and the stopping code of the primary do not
// change. Transportation and the combined processes (GammaGeneralProc, NeutronGeneralProc) are refused: the first
// is not an interaction, and the second pick a sub-process per sample while Geant4 gives every secondary of a step
// the creator of the last sample. N depends on the G4Region of the volume
// in which the interaction happens, or is one factor everywhere (an entry without regions); elsewhere the
// wrapped process runs once (N = 1).
//
// Configured by Mu2eG4 physics.processCopies (Mu2eG4CustomizationPhysicsConstructor).
//

#include <vector>

#include "Geant4/G4WrapperProcess.hh"

class G4Region;
class G4Track;

namespace mu2e {

  class Mu2eG4ProcessCopier : public G4WrapperProcess {
  public:
    struct Copies {
      unsigned factor = 1;     // N; 1: run once
      double maxEnergy = 0.;   // [MeV] kinetic energy above which secondaries are made once; 0: no limit
    };

    // per G4Region in `regions`, `elsewhere` in every other volume
    Mu2eG4ProcessCopier(G4VProcess* wrapped, Copies elsewhere,
                        std::vector<std::pair<const G4Region*, Copies>> const& regions);

    G4VParticleChange* PostStepDoIt(const G4Track& track, const G4Step& step) override;
    const G4VProcess* GetCreatorProcess() const override { return pRegProcess->GetCreatorProcess(); }

    // G4WrapperProcess would call the master versions of the wrapped process
    void PrepareWorkerPhysicsTable(const G4ParticleDefinition& particle) override;
    void BuildWorkerPhysicsTable(const G4ParticleDefinition& particle) override;

  private:
    Copies const& copies(const G4Step& step) const;

    Copies elsewhere_;
    std::vector<std::pair<const G4Region*, Copies>> regions_;
    std::vector<G4Track*> saved_;
  };

} // namespace mu2e

#endif
