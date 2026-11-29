//
// CosmicLivetimeRescaler: multiply a stored CosmicLivetime by a fixed factor.
//
// Use: correct cosmic samples resampled before Mu2e/Offline#1940 (Offline
// v13_36_00). Their stage-2 CosmicLivetime holds floor(N/G) times the stage-1
// livetime instead of N/G times it (N stage-2 draws, G stage-1 post-filter
// GenEventCount). Within one sample N/G / floor(N/G) is nearly constant: for
// dts.mu2e.CosmicCRYAll.MDC2025ap and its CosmicSignal stream it is 1.2891
// (500,000 / 129,291 / 3), and no SubRun differs from that by more than 1.1%.
//
// Each SubRun gets a new CosmicLivetime with the livetime multiplied by
// `scale`; primaries, area, energies and flux constant are copied. Events pass
// through untouched. Run it under the label and instance of the original, read
// the original by its process name, and drop the original in the output, so
// each SubRun keeps exactly one CosmicLivetime (the standard printer sums every
// one it finds) and the job cannot run twice on its own output:
//
//   physics.producers.CosmicResampler : {
//     module_type   : CosmicLivetimeRescaler
//     input         : "CosmicResampler:mixed:CosmicS2"
//     scale         : 1.2891
//     livetimeRange : [ 80, 100 ]  # optional: stop on a stored value outside it (s)
//   }
//   outputs.Output.outputCommands : [ "keep *_*_*_*",
//     "drop mu2e::CosmicLivetime_CosmicResampler_mixed_CosmicS2" ]
//

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/SubRun.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalSequence.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "Offline/MCDataProducts/inc/CosmicLivetime.hh"

#include <array>
#include <memory>
#include <string>

namespace mu2e {

  class CosmicLivetimeRescaler : public art::EDProducer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> input{Name("input"),
                                       Comment("Stored CosmicLivetime with its process name, "
                                               "e.g. CosmicResampler:mixed:CosmicS2")};
      fhicl::Atom<double> scale{Name("scale"), Comment("Factor applied to the stored livetime")};
      fhicl::OptionalSequence<double, 2u> livetimeRange{
          Name("livetimeRange"), Comment("Stop if a stored livetime (s) is outside [min, max]")};
      fhicl::Atom<std::string> instance{Name("instance"), Comment("Output instance name"),
                                        "mixed"};
    };
    using Parameters = art::EDProducer::Table<Config>;

    explicit CosmicLivetimeRescaler(Parameters const& conf);

    void produce(art::Event&) override {}
    void endSubRun(art::SubRun& sr) override;
    void endJob() override;

  private:
    art::InputTag input_;
    double scale_;
    std::array<double, 2> range_{};
    bool checkRange_;
    std::string instance_;
    unsigned nSubRuns_ = 0;
    double storedSum_ = 0.;
    double newSum_ = 0.;
  };

  CosmicLivetimeRescaler::CosmicLivetimeRescaler(Parameters const& conf) :
      art::EDProducer{conf}, input_(conf().input()), scale_(conf().scale()),
      checkRange_(conf().livetimeRange(range_)), instance_(conf().instance()) {
    if (!(scale_ > 0.)) {
      throw cet::exception("BADCONFIG")
          << "CosmicLivetimeRescaler: scale must be positive, got " << scale_ << "\n";
    }
    consumes<CosmicLivetime, art::InSubRun>(input_);
    produces<CosmicLivetime, art::InSubRun>(instance_);
  }

  void CosmicLivetimeRescaler::endSubRun(art::SubRun& sr) {
    const auto& old = *sr.getValidHandle<CosmicLivetime>(input_);
    if (checkRange_ && !(old.liveTime() >= range_[0] && old.liveTime() <= range_[1])) {
      throw cet::exception("BADINPUT")
          << "CosmicLivetimeRescaler: run " << sr.run() << " subrun " << sr.subRun()
          << ": stored livetime " << old.liveTime() << " s is outside [" << range_[0] << ", "
          << range_[1] << "]\n";
    }
    const float livetime = old.liveTime() * scale_;
    sr.put(std::make_unique<CosmicLivetime>(old.primaries(), old.area(), old.lowE(), old.highE(),
                                            old.fluxConstant(), livetime),
           instance_, art::fullSubRun());
    ++nSubRuns_;
    storedSum_ += old.liveTime();
    newSum_ += livetime;
    mf::LogInfo("CosmicLivetimeRescaler") << "run " << sr.run() << " subrun " << sr.subRun()
                                          << ": " << old.liveTime() << " s -> " << livetime << " s";
  }

  void CosmicLivetimeRescaler::endJob() {
    mf::LogInfo("CosmicLivetimeRescaler") << nSubRuns_ << " SubRuns: stored " << storedSum_
                                          << " s -> " << newSum_ << " s (scale " << scale_ << ")";
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::CosmicLivetimeRescaler)
