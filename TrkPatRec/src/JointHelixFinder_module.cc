#include "Offline/TrkPatRec/inc/JointHelixProducer.hh"
#include "art/Framework/Core/ModuleMacros.h"

namespace mu2e {
  class JointHelixFinder : public JointHelixProducer {
  public:
    explicit JointHelixFinder(Parameters const& config) :
      JointHelixProducer(config, false) {}
  };
}

DEFINE_ART_MODULE(mu2e::JointHelixFinder)
