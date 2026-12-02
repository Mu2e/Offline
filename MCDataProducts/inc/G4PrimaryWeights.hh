// G4PrimaryWeights: one Geant4 weight per step of a StepPointMC collection, in the same order, and the ProductID of
// that collection. StepPointMCCopier writes it next to its StepPointMC output, with the same module label and
// instance; Mu2eG4 reads it with inputs.primaryWeights, checks that it belongs to the primary steps, and gives each
// Geant4 primary made from a step that step's weight, which SimParticle::weight() then records.

#ifndef MCDataProducts_inc_G4PrimaryWeights_hh
#define MCDataProducts_inc_G4PrimaryWeights_hh

#include <cstddef>
#include <vector>

#include "canvas/Persistency/Provenance/ProductID.h"

namespace mu2e {

  class G4PrimaryWeights {
  public:
    G4PrimaryWeights() = default;
    explicit G4PrimaryWeights(art::ProductID steps) : steps_(steps) {}

    art::ProductID steps() const { return steps_; }   // the StepPointMC collection these weights belong to
    std::vector<double> const& weights() const { return weights_; }
    void reserve(std::size_t n) { weights_.reserve(n); }
    void add(double w) { weights_.push_back(w); }

  private:
    art::ProductID steps_;
    std::vector<double> weights_;
  };

}

#endif /* MCDataProducts_inc_G4PrimaryWeights_hh */
