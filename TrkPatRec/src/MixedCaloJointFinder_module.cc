#include "Offline/TrkPatRec/inc/JointHelixProducer.hh"
#include "art/Framework/Core/ModuleMacros.h"

namespace mu2e {
  class MixedCaloJointFinder : public JointHelixProducer {
  public:
    explicit MixedCaloJointFinder(Parameters const& config) :
      JointHelixProducer(config, true) {}
  };
}

DEFINE_ART_MODULE(mu2e::MixedCaloJointFinder)
