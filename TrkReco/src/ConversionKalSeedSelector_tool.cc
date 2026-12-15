// Quality at the first downstream tracker-front crossing for conversion tracks.
#include "Offline/TrkReco/inc/KalSeedSelector.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "art/Utilities/ToolConfigTable.h"
#include "art/Utilities/ToolMacros.h"
#include "fhiclcpp/types/Atom.h"
#include <algorithm>
#include <cmath>

namespace mu2e {
  class ConversionKalSeedSelector : public KalSeedSelector {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<int> pdgId{Name("pdgId"), Comment("Fitted particle hypothesis")};
      fhicl::Atom<unsigned> minActiveHits{Name("minActiveHits")};
      fhicl::Atom<double> minActiveFraction{Name("minActiveFraction")};
      fhicl::Atom<double> minFitConsistency{Name("minFitConsistency")};
      fhicl::Atom<double> minMomentum{Name("minMomentum"),
                                      Comment("Tracker-front momentum, MeV/c")};
      fhicl::Atom<double> maxMomentumError{Name("maxMomentumError"), Comment("MeV/c")};
      fhicl::Atom<double> maxTimeError{Name("maxTimeError"),
                                       Comment("LoopHelix t0 error at tracker front, ns")};
    };
    using Parameters = art::ToolConfigTable<Config>;
    explicit ConversionKalSeedSelector(Parameters const& p) :
      cuts_{p().pdgId(), p().minActiveHits(), p().minActiveFraction(), p().minFitConsistency(),
            p().minMomentum(), p().maxMomentumError(), p().maxTimeError()} {}
    bool select(KalSeed const& track) const override;
    bool isBetter(KalSeed const& current, KalSeed const& test) const override {
      return activeHits(test) > activeHits(current);
    }

  private:
    static unsigned activeHits(KalSeed const& track) {
      // Count resolved and null-ambiguity straw measurements in the fitted track.
      return std::count_if(track.hits().begin(), track.hits().end(), [](auto const& hit) {
        return hit.strawHitState() > WireHitState::inactive;
      });
    }
    struct {
      int pdgId;
      unsigned minActiveHits;
      double minActiveFraction, minFitConsistency, minMomentum, maxMomentumError, maxTimeError;
    } cuts_;
  };

  bool ConversionKalSeedSelector::select(KalSeed const& track) const {
    auto const active = activeHits(track);
    if (!track.loopHelixFit() || track.particle() != cuts_.pdgId || active < cuts_.minActiveHits ||
        !(active > cuts_.minActiveFraction * track.hits().size() &&
          track.fitConsistency() > cuts_.minFitConsistency))
      return false;

    // Use the first forward crossing, as in the conversion quality selection.
    for (auto const& crossing : track.intersections()) {
      if (crossing.surfaceId().id() != SurfaceIdDetail::TT_Front || crossing.momentum3().Z() <= 0)
        continue;
      return crossing.mom() > cuts_.minMomentum && crossing.momerr() < cuts_.maxMomentumError &&
             std::sqrt(crossing.loopHelix().paramVar(KinKal::LoopHelix::t0_)) < cuts_.maxTimeError;
    }
    return false;
  }

} // namespace mu2e

DEFINE_ART_CLASS_TOOL(mu2e::ConversionKalSeedSelector)
