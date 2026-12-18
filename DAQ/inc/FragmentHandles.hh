#ifndef DAQ_FragmentHandles_hh
#define DAQ_FragmentHandles_hh
//
// Handles to the artdaq fragment collections of an event, one per distinct product.
//
// The DAQ runs many event builders that share one art process name, and each of them is recorded
// in the event's process history. art then makes one lookup entry per history entry, so getMany
// returns the same product once per event builder (e.g. 31 handles to daq:DTCEVT), and decoders
// that loop over all handles decode every fragment that many times. This keeps the first handle
// to each ProductID and drops invalid handles. Only handles are moved: no fragment data is copied.
//

#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Selector.h"
#include <artdaq-core/Data/Fragment.hh>

#include <algorithm>
#include <iterator>
#include <utility>
#include <vector>

namespace mu2e {

  inline std::vector<art::Handle<artdaq::Fragments>>
  uniqueFragmentHandles(art::Event const& event,
                        art::SelectorBase const& selector = art::MatchAllSelector{}) {
    auto handles = event.getMany<artdaq::Fragments>(selector);
    auto last = handles.begin(); // [begin, last) holds the handles kept so far
    for(auto it = handles.begin(); it != handles.end(); ++it) {
      if(!it->isValid()) continue;
      const auto id = it->id();
      if(std::any_of(handles.begin(), last, [id](auto const& h) { return h.id() == id; })) continue;
      if(it != last) *last = std::move(*it);
      ++last;
    }
    handles.erase(last, handles.end());
    return handles;
  }

} // namespace mu2e

#endif
