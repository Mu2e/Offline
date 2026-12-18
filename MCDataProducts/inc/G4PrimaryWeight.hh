// G4PrimaryWeight: the Geant4 weight of the primary Mu2eG4 makes from one StepPointMC, with a Ptr to that step.
// StepPointMCCopier writes a G4PrimaryWeightCollection next to its StepPointMC output, one element per written step,
// in the same order, with the same module label and instance. Mu2eG4 reads it with inputs.primaryWeights, checks
// that element i points at step i of inputs.primaryTag, and gives that primary the weight, which
// SimParticle::weight() then records.

#ifndef MCDataProducts_inc_G4PrimaryWeight_hh
#define MCDataProducts_inc_G4PrimaryWeight_hh

#include <vector>

#include "canvas/Persistency/Common/Ptr.h"

#include "Offline/MCDataProducts/inc/StepPointMC.hh"

namespace mu2e {

  class G4PrimaryWeight {
  public:
    G4PrimaryWeight() = default;
    G4PrimaryWeight(art::Ptr<StepPointMC> const& step, double weight) : step_(step), weight_(weight) {}

    art::Ptr<StepPointMC> const& step() const { return step_; }
    double weight() const { return weight_; }

  private:
    art::Ptr<StepPointMC> step_;
    double weight_ = 1.;
  };

  typedef std::vector<mu2e::G4PrimaryWeight> G4PrimaryWeightCollection;

}

#endif /* MCDataProducts_inc_G4PrimaryWeight_hh */
