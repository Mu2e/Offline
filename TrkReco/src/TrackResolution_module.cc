//
// Resolve alternate track fit hypotheses
//
// Original author M. MacKenzie (2025)
//

// framework
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "fhiclcpp/types/Sequence.h"
#include "cetlib_except/exception.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDProducer.h"
#include "art_root_io/TFileService.h"

// data
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"

// ROOT
#include "TFile.h"
#include "TH1.h"

// C++
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <optional>
#include <utility>

namespace mu2e
{

  class TrackResolution : public art::EDProducer
  {
  public:
    struct ConversionConfig {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Sequence<art::InputTag> tracks{Name("TrackCollections"),
                                            Comment("TrackMatching inputs in tie-breaking order")};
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

    struct Config {
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;

      fhicl::Atom<art::InputTag> seedTag{Name("TrackClusterCollection"), Comment("Input clustering of tracks")};
      fhicl::OptionalTable<ConversionConfig> conversion{Name("ConversionSelection"),
        Comment("Select the passing fit with the most active straw hits for one particle hypothesis")};
      fhicl::Atom<bool> useCaloHit{Name("prioritizeCaloHit"), Comment("Prioritize tracks that include a calorimeter hit"), false};
      fhicl::Atom<bool> makeHists{Name("makeHistograms"), Comment("Make debug histograms"), false};
      fhicl::Atom<int> debug{Name("debugLevel"), Comment("Debug printout level"), 0};
    };

    using Parameters = art::EDProducer::Table<Config>;
    TrackResolution(const Parameters& conf);

  private:
    void produce(art::Event& event) override;
    int resolve(const KalSeedPtr& k_1, const KalSeedPtr& k_2);

    struct ConversionCuts {
      int pdgId;
      unsigned minActiveHits;
      double minActiveFraction, minFitConsistency, minMomentum, maxMomentumError, maxTimeError;
      bool passes(KalSeed const& track, unsigned active) const;
    };
    std::optional<ConversionCuts> _conversion;
    std::vector<art::ProductToken<KalSeedCollection>> _tracks;
    art::InputTag _seedTag;
    bool _useCaloHit;
    bool _makeHists;
    int _debug;

    enum {kFirst, kSecond, kNeither}; // possible resolution results

    struct Hist_t {
      TH1* fitcon;
    };
    Hist_t _hists;
  };

  //--------------------------------------------------------------------------------------------------------
  TrackResolution::TrackResolution(const Parameters& conf) :
    art::EDProducer{conf},
    _seedTag(conf().seedTag()),
    _useCaloHit(conf().useCaloHit()),
    _makeHists(conf().makeHists()),
    _debug(conf().debug())
  {
    if (auto conversion = conf().conversion()) {
      if (_useCaloHit)
        throw cet::exception("BADCONFIG") << "ConversionSelection and prioritizeCaloHit specify different ranking rules";
      const auto& cuts = *conversion;
      _conversion = ConversionCuts{cuts.pdgId(), cuts.minActiveHits(), cuts.minActiveFraction(),
                                   cuts.minFitConsistency(), cuts.minMomentum(), cuts.maxMomentumError(),
                                   cuts.maxTimeError()};
      for (auto const& tag : cuts.tracks()) _tracks.push_back(consumes<KalSeedCollection>(tag));
    }
    produces<KalSeedPtrCollection>();
    if(_makeHists) {
      art::ServiceHandle<art::TFileService> tfs;
      art::TFileDirectory tfdir = tfs->mkdir("resolving");
      _hists.fitcon = tfdir.make<TH1F>("fitcon", "Track p(#chi^2)", 200,  0.,  1.);
    }
  }

  //--------------------------------------------------------------------------------------------------------
  bool TrackResolution::ConversionCuts::passes(KalSeed const& track, unsigned active) const {
    if (!track.loopHelixFit() || track.particle() != pdgId || active < minActiveHits ||
        !(active > minActiveFraction * track.hits().size() &&
          track.fitConsistency() > minFitConsistency))
      return false;

    // Use the first forward crossing, as in the conversion quality selection.
    for (auto const& crossing : track.intersections()) {
      if (crossing.surfaceId().id() != SurfaceIdDetail::TT_Front || crossing.momentum3().Z() <= 0)
        continue;
      return crossing.mom() > minMomentum && crossing.momerr() < maxMomentumError &&
             std::sqrt(crossing.loopHelix().paramVar(KinKal::LoopHelix::t0_)) < maxTimeError;
    }
    return false;
  }

  // Decide which track is better
  int TrackResolution::resolve(const KalSeedPtr& k_1, const KalSeedPtr& k_2) {
    if(!k_1 && !k_2) return kNeither;
    if(!k_1) return kSecond;
    if(!k_2) return kFirst;

    const float fitcon_1(k_1->fitConsistency()), fitcon_2(k_2->fitConsistency());
    if(_debug > 1) printf("    Comparing two tracks: Calo cluster: k1 = %o, k2 = %o; Fit quality: k1 = %.3g, k2 = %.3g\n",
                          k_1->hasCaloCluster(), k_2->hasCaloCluster(), fitcon_1, fitcon_2);

    // If requested, prioritize tracks that include a calorimeter cluster
    if(_useCaloHit ) {
      if( k_1->hasCaloCluster() && !k_2->hasCaloCluster()) return kFirst;
      if(!k_1->hasCaloCluster() &&  k_2->hasCaloCluster()) return kSecond;
    }

    // Compare the fit quality
    if(fitcon_1 > fitcon_2) return kFirst;
    return kSecond;
  }

  //--------------------------------------------------------------------------------------------------------
  void TrackResolution::produce(art::Event& event ) {
    // create output
    std::unique_ptr<KalSeedPtrCollection> trkcol(new KalSeedPtrCollection());

    // get the KalSeedPtrs
    auto handle = event.getValidHandle<KalSeedClusterCollection>(_seedTag);
    const auto& clusters = *handle;
    if(_debug > 0) printf("[TrackResolution::%s::%s] Collection of %zu track clusters retrieved\n", __func__, moduleDescription().moduleLabel().c_str(), clusters.size());

    // TrackMatching may append a transitive match late. Resolve equal hit counts
    // in configured collection and fit order, independent of cluster traversal.
    std::map<art::ProductID, size_t> order;
    for (size_t i = 0; i < _tracks.size(); ++i)
      order.emplace(event.getValidHandle(_tracks[i]).id(), i);
    auto position = [&](KalSeedPtr const& ptr) { return std::make_pair(order.at(ptr.id()), ptr.key()); };

    // Go through the tracks and check for alternate track fit hypotheses using the same helix seed
    for (const auto& cluster : clusters) {
      if(cluster.empty()) continue;
      if(_debug > 1) printf("  Checking cluster of %zu tracks\n", cluster.size());

      KalSeedPtr best;
      unsigned bestActive = 0;
      for (size_t i = 0; i < cluster.size(); ++i) {
        auto const& candidate = cluster[i];
        if (_makeHists) _hists.fitcon->Fill(candidate->fitConsistency());
        if (_conversion) {
          // Count resolved and null-ambiguity hits, as in the Offline quality selection.
          const auto& hits = candidate->hits();
          unsigned active = std::count_if(hits.begin(), hits.end(), [](auto const& hit) {
            return hit.strawHitState() > WireHitState::inactive;
          });
          if (!_conversion->passes(*candidate, active)) continue;
          if (best.isNull() || active > bestActive ||
              (active == bestActive && position(candidate) < position(best))) {
            best = candidate;
            bestActive = active;
          }
        } else if (i == 0) {
          best = candidate;
        } else {
          const int result = resolve(best, candidate);
          if (_debug > 1) printf("  Resolving against track %zu has status %i\n", i, result);
          if (result == kSecond) best = candidate;
        }
      }
      if (_conversion && best.isNull()) continue;
      trkcol->push_back(best);

      // Debug info for resolved track
      if(_debug > 1) {
        // Approximate the fit trajectory by just taking the first tracker segment pZ sign
        int traj = 0;
        float mom = 0.f;
        for(auto inter : trkcol->back()->intersections()) {
          if(inter.surfaceId() == SurfaceIdDetail::TT_Mid ||
             inter.surfaceId() == SurfaceIdDetail::TT_Front ||
             inter.surfaceId() == SurfaceIdDetail::TT_Back) {
            traj = (inter.momentum3().z() < 0.) ? -1 : 1;
            mom = inter.mom();
            break;
          }
        }
        printf("  Final track resolution: PDG = %5i, Trajectory = %2i, p = %5.1f\n", trkcol->back()->particle(), traj, mom);
      }
    }

    if(_debug > 0) printf("[TrackResolution::%s::%s] Outputting a track collection of size %zu\n", __func__, moduleDescription().moduleLabel().c_str(), trkcol->size());

    // put the output products into the event
    event.put(std::move(trkcol));
  }
}// mu2e

DEFINE_ART_MODULE(mu2e::TrackResolution)
