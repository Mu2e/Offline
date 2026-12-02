// PrimaryWeights: one Geant4 weight per step of a StepPointMC collection, in the same order. StepPointMCCopier
// writes it next to its StepPointMC output, with the same module label and instance; Mu2eG4 reads it with
// inputs.primaryWeights and gives each Geant4 primary made from a step that step's weight, which
// SimParticle::weight() then records.

#ifndef MCDataProducts_inc_PrimaryWeights_hh
#define MCDataProducts_inc_PrimaryWeights_hh

#include <vector>

namespace mu2e {

  class PrimaryWeights {
  public:
    std::vector<double> const& weights() const { return weights_; }
    void add(double w) { weights_.push_back(w); }

  private:
    std::vector<double> weights_;
  };

}

#endif /* MCDataProducts_inc_PrimaryWeights_hh */
