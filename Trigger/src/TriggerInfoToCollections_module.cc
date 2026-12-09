//
//  Create Ptr collections from a trigger info collection or single trigger info object
//  author: Michael MacKenzie, 2025
//

// Framework
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "canvas/Utilities/InputTag.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Selector.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"

#include "cetlib_except/exception.h"

// Offline
#include "Offline/RecoDataProducts/inc/TriggerInfo.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/RecoDataProducts/inc/CaloTrigSeed.hh"
#include "Offline/RecoDataProducts/inc/CosmicTrackSeed.hh"

// C++
#include <vector>
#include <string>

namespace mu2e {
  class TriggerInfoToCollections : public art::EDProducer {
  public:
   struct Config {
      using  Name    = fhicl::Name;
      using  Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> tag { Name("triggerInfoName") , Comment("Trigger info (collection) tag")};
      fhicl::OptionalAtom<art::InputTag> copyHelicesFrom { Name("copyHelicesFrom"),
        Comment("Copy passing helices from this seed collection for KinKal. Requires a single filter triggerInfoName.") };
      fhicl::Atom<int>         debug { Name("debugLevel")      , Comment("Debug Level"), 0};
    };

    using        Parameters = art::EDProducer::Table<Config>;
    explicit     TriggerInfoToCollections(const Parameters& conf);
    void         produce(art::Event& evt) override;

    void         collectHelices(const TriggerInfo& info, HelixSeedPtrCollection& hlxCol);
    void         fillContainers(const TriggerInfo& info,
                                KalSeedPtrCollection&         trkCol,
                                HelixSeedPtrCollection&       hlxCol,
                                TimeClusterPtrCollection&     tclCol,
                                CaloClusterPtrCollection&     cclCol,
                                CaloTrigSeedPtrCollection&    ctsCol,
                                CosmicTrackSeedPtrCollection& csmCol);

    // Check if a given Ptr is already included in a vector of Ptrs
    template <typename T> bool included(const art::Ptr<T>& ptr, const std::vector<art::Ptr<T>>& vec) {
      for(const auto& vptr : vec) {
        if(vptr == ptr) return true;
      }
      return false;
    }

  private:
    art::InputTag _tag;
    int           _debug;
    art::InputTag _helixSource;
    bool          _copyHelices;
  };

  TriggerInfoToCollections::TriggerInfoToCollections(const Parameters& config) :
    art::EDProducer{config}
    , _tag(config().tag())
    , _debug(config().debug())
    , _copyHelices(config().copyHelicesFrom(_helixSource))
  {
    if (_copyHelices) {
      consumes<TriggerInfo>(_tag);
      consumes<HelixSeedCollection>(_helixSource);
      produces<HelixSeedCollection>();
      return;
    }
    produces<KalSeedPtrCollection        >();
    produces<HelixSeedPtrCollection      >();
    produces<TimeClusterPtrCollection    >();
    produces<CaloClusterPtrCollection    >();
    produces<CaloTrigSeedPtrCollection   >();
    produces<CosmicTrackSeedPtrCollection>();
  }

  // KinKal copies and pointer output use the same first-occurrence order.
  void TriggerInfoToCollections::collectHelices(const TriggerInfo& info, HelixSeedPtrCollection& hlxCol) {
    for(auto ptr : info.helixes()) {
      if(!included(ptr, hlxCol)) hlxCol.push_back(ptr);
    }
  }

  // Fill the output Ptr collections from a TriggerInfo object
  void TriggerInfoToCollections::fillContainers(const TriggerInfo& info,
                                                KalSeedPtrCollection&         trkCol,
                                                HelixSeedPtrCollection&       hlxCol,
                                                TimeClusterPtrCollection&     tclCol,
                                                CaloClusterPtrCollection&     cclCol,
                                                CaloTrigSeedPtrCollection&    ctsCol,
                                                CosmicTrackSeedPtrCollection& csmCol) {
    // Add each trigger info object content to the output collections if not already included
    for(auto ptr : info.tracks()) {
      if(!included(ptr, trkCol)) trkCol.push_back(ptr);
    }
    collectHelices(info, hlxCol);
    for(auto ptr : info.hitClusters()) {
      if(!included(ptr, tclCol)) tclCol.push_back(ptr);
    }
    for(auto ptr : info.caloClusters()) {
      if(!included(ptr, cclCol)) cclCol.push_back(ptr);
    }
    for(auto ptr : info.caloTrigSeeds()) {
      if(!included(ptr, ctsCol)) ctsCol.push_back(ptr);
    }
    for(auto ptr : info.cosmics()) {
      if(!included(ptr, csmCol)) csmCol.push_back(ptr);
    }
  }

  void TriggerInfoToCollections::produce(art::Event& event) {
    if (_copyHelices) {
      auto info = event.getValidHandle<TriggerInfo>(_tag);
      auto source = event.getValidHandle<HelixSeedCollection>(_helixSource);
      auto seeds = std::make_unique<HelixSeedCollection>();
      HelixSeedPtrCollection selected;
      collectHelices(*info, selected);
      for (auto const& ptr : selected) {
        if (ptr.isNull() || !ptr.isAvailable() || ptr.id() != source.id() || ptr.key() >= source->size())
          throw cet::exception("BADINPUTS") << "Invalid helix in " << _tag << ", expected seed from " << _helixSource;
        seeds->push_back(*ptr);
      }
      event.put(std::move(seeds));
      return;
    }
    std::unique_ptr<KalSeedPtrCollection        > trkCol(new KalSeedPtrCollection        );
    std::unique_ptr<HelixSeedPtrCollection      > hlxCol(new HelixSeedPtrCollection      );
    std::unique_ptr<TimeClusterPtrCollection    > tclCol(new TimeClusterPtrCollection    );
    std::unique_ptr<CaloClusterPtrCollection    > cclCol(new CaloClusterPtrCollection    );
    std::unique_ptr<CaloTrigSeedPtrCollection   > ctsCol(new CaloTrigSeedPtrCollection   );
    std::unique_ptr<CosmicTrackSeedPtrCollection> csmCol(new CosmicTrackSeedPtrCollection);
    art::Handle<TriggerInfoCollection> info_coll_handle; // output from MergeTriggerInfo
    art::Handle<TriggerInfo> info_handle; // output from a single trigger filter instance

    if(event.getByLabel(_tag, info_coll_handle)) { // assuming we're looking for a collection of TriggerInfo objects
      auto infos = info_coll_handle.product();

      // fill the output Ptr collections with the trigger info collections
      for(const auto& info : *infos) {
        fillContainers(info, *trkCol, *hlxCol, *tclCol,
                       *cclCol, *ctsCol, *csmCol);
      }

      // report information if requested
      if(_debug > 1 || (_debug > 0 && !trkCol->empty())) {
        printf("[TriggerInfoToCollections::%s::%s] From %2zu objects found %2zu tracks, %2zu helices, and %2zu time clusters\n",
               __func__, moduleDescription().moduleLabel().c_str(), infos->size(), trkCol->size(), hlxCol->size(), tclCol->size());
      }
    } else if(event.getByLabel(_tag, info_handle)) { // check for a single TriggerInfo object by this label
      fillContainers(*info_handle.product(), *trkCol, *hlxCol, *tclCol,
                     *cclCol, *ctsCol, *csmCol);

      // report information if requested
      if(_debug > 1 || (_debug > 0 && !trkCol->empty())) {
        printf("[TriggerInfoToCollections::%s::%s] From single object found %2zu tracks, %2zu helices, and %2zu time clusters\n",
               __func__, moduleDescription().moduleLabel().c_str(), trkCol->size(), hlxCol->size(), tclCol->size());
      }
    } else {
      // Emitting six empty collections here would be indistinguishable downstream from
      // "no trigger fired", so a tag that matches nothing has to fail loudly.
      throw cet::exception("BADINPUTS") << "No TriggerInfo or TriggerInfoCollection found with tag "
                                        << _tag << "\n";
    }

    // add the collections to the event
    event.put(std::move(trkCol));
    event.put(std::move(hlxCol));
    event.put(std::move(tclCol));
    event.put(std::move(cclCol));
    event.put(std::move(ctsCol));
    event.put(std::move(csmCol));
  }
}
DEFINE_ART_MODULE(mu2e::TriggerInfoToCollections)
