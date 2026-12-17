// Share measured time-cluster proposals through one raw-hit index convention.
// No MC is consumed and no hit measurement, cluster t0/position, calo pointer,
// or stored straw-hit count is recomputed.  APR entries are retained in order.
#include "Offline/DataProducts/inc/StrawIdMask.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Persistency/Provenance/ProductID.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace mu2e {

  class MergeTimeClusterHits : public art::EDProducer {

  public:
    struct Config {
      fhicl::Atom<art::InputTag> rawHits{fhicl::Name{"rawHits"},
          fhicl::Comment{"Common straw-pulse collection used for output indices"}};
      fhicl::Sequence<art::InputTag> timeClusterSources{fhicl::Name{"timeClusterSources"},
          fhicl::Comment{"Ordered cluster collections; the first supplies the primary proposals"}};
      fhicl::Sequence<art::InputTag> sourceHitCollections{fhicl::Name{"sourceHitCollections"},
          fhicl::Comment{"ComboHit input indexed by each cluster source, in the same order"}};
      fhicl::Atom<bool> includeAdditional{fhicl::Name{"IncludeAdditional"},
          fhicl::Comment{"Append distinct proposals from the remaining sources"}};
    };

    using Parameters = art::EDProducer::Table<Config>;

    explicit MergeTimeClusterHits(Parameters const& config) :
        art::EDProducer{config}, rawTag_(config().rawHits()),
        tcTags_(config().timeClusterSources()), hitTags_(config().sourceHitCollections()),
        includeAdditional_(config().includeAdditional()) {
      if (tcTags_.empty() || tcTags_.size() != hitTags_.size()) {
        throw cet::exception("RECO")
            << "MergeTimeClusterHits requires a nonempty timeClusterSources list "
            << "and an equally sized sourceHitCollections list";
      }
      produces<TimeClusterCollection>();
      consumes<ComboHitCollection>(rawTag_);
      std::set<std::string> hitConsumes{rawTag_.encode()};
      for (std::size_t i = 0; i < sourceCount(); ++i) {
        consumes<TimeClusterCollection>(tcTags_[i]);
        if (hitConsumes.insert(hitTags_[i].encode()).second) {
          consumes<ComboHitCollection>(hitTags_[i]);
        }
      }
    }

    void produce(art::Event& event) override {
      auto const raw = event.getValidHandle<ComboHitCollection>(rawTag_);
      if (!raw->empty() && raw->level() != StrawIdMask::uniquestraw) {
        throw cet::exception("RECO") << "MergeTimeClusterHits rawHits=" << rawTag_.encode()
                                     << " is not a uniquestraw-level ComboHitCollection";
      }
      if (raw->size() > std::size_t(std::numeric_limits<StrawHitIndex>::max()) + 1) {
        throw cet::exception("RECO")
            << "MergeTimeClusterHits raw-hit collection exceeds StrawHitIndex range";
      }

      auto output = std::make_unique<TimeClusterCollection>();
      std::set<ProposalIdentity> seen;
      // Each time-cluster collection indexes its paired source-hit collection.
      for (std::size_t source = 0; source < sourceCount(); ++source) {
        auto const clusters = event.getValidHandle<TimeClusterCollection>(tcTags_[source]);
        auto const sourceHits = event.getValidHandle<ComboHitCollection>(hitTags_[source]);
        // TimeCluster stores bare indices. Its producer must have read the paired
        // ComboHit product. Two different panel-hit collections can share raw straws.
        auto const& parents = clusters.provenance()->parents();
        auto const& hitType = sourceHits.provenance()->productDescription().producedClassName();
        unsigned hitParents = 0;
        for (auto const id : parents) {
          auto desc = event.getProductDescription(id);
          if (desc && desc->producedClassName() == hitType) ++hitParents;
        }
        if (hitParents != 1 || std::find(parents.begin(), parents.end(), sourceHits.id()) == parents.end())
          throw cet::exception("RECO") << tcTags_[source] << " must index a single ComboHit parent, "
                                       << hitTags_[source];
        for (std::size_t ti = 0; ti < clusters->size(); ++ti) {
          auto const& original = clusters->at(ti);
          // A member index belongs to this finder's combo-hit collection. Expand
          // it to the common straw-hit collection before comparing two clusters.
          std::set<StrawHitIndex> uniqueRaw;
          for (auto const member : original.hits()) {
            if (std::size_t(member) >= sourceHits->size()) {
              throw cet::exception("RECO")
                  << "MergeTimeClusterHits invalid member " << member << " in "
                  << tcTags_[source].encode() << '[' << ti << "] for " << hitTags_[source].encode();
            }
            ComboHitCollection::SHIV expanded;
            auto const* parent =
                sourceHits->fillStrawHitIndices(member, expanded, StrawIdMask::uniquestraw);
            if (parent != raw.product()) {
              throw cet::exception("RECO")
                  << "MergeTimeClusterHits raw-parent identity mismatch for "
                  << tcTags_[source].encode() << '[' << ti << "] member " << member << "; expected "
                  << rawTag_.encode();
            }
            for (auto const index : expanded) {
              if (std::size_t(index) >= raw->size()) {
                throw cet::exception("RECO")
                    << "MergeTimeClusterHits expanded raw index out of range: " << index;
              }
              uniqueRaw.insert(index);
            }
          }

          std::vector<StrawHitIndex> rawIndices(uniqueRaw.begin(), uniqueRaw.end());
          // Identical straws with a different calo anchor are distinct proposals:
          // the anchor supplies a different position constraint to the helix fit.
          ProposalIdentity identity{rawIndices, original.caloCluster()};
          // Never remove/reorder an APR entry, including duplicate APR entries.
          // Exact deduplication applies only to proposals from additional sources.
          bool const firstOccurrence = seen.insert(identity).second;
          if (source != 0 && !firstOccurrence)
            continue;
          TimeCluster copy = original;
          copy._strawHitIdxs = std::move(rawIndices);
          // In particular, preserve copy._nsh.  The unchanged entry filter must
          // see the original stored nStrawHits, not a new counting convention.
          output->push_back(std::move(copy));
        }
      }
      event.put(std::move(output));
    }

  private:
    struct ProposalIdentity {
      std::vector<StrawHitIndex> rawIndices;
      bool hasCalo;
      art::ProductID caloProduct;
      std::uint64_t caloKey;

      ProposalIdentity(std::vector<StrawHitIndex> indices, art::Ptr<CaloCluster> const& calo) :
          rawIndices(std::move(indices)), hasCalo(calo.isNonnull()),
          caloProduct(hasCalo ? calo.id() : art::ProductID{}),
          caloKey(hasCalo ? std::uint64_t(calo.key()) : 0) {}

      bool operator<(ProposalIdentity const& other) const {
        return std::tie(rawIndices, hasCalo, caloProduct, caloKey) <
               std::tie(other.rawIndices, other.hasCalo, other.caloProduct, other.caloKey);
      }
    };

    std::size_t sourceCount() const { return includeAdditional_ ? tcTags_.size() : 1; }

    art::InputTag rawTag_;
    std::vector<art::InputTag> tcTags_, hitTags_;
    bool includeAdditional_;
  };

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::MergeTimeClusterHits)
