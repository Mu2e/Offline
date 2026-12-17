//
//  Define the nominal tracker boundary and reference surfaces, used to extrapolate and sample KinKal track fits, and to build
//  the passive materials in the fit
//  original author: David Brown (LBNL) 2023
//
#ifndef KinKalGeom_Tracker_hh
#define KinKalGeom_Tracker_hh
#include "KinKal/Geometry/Cylinder.hh"
#include "KinKal/Geometry/Disk.hh"
#include "KinKal/Geometry/Annulus.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include <memory>
#include <optional>
#include <string>
namespace mu2e {
  namespace KKGeom {
    class Tracker {
      public:
        using CylPtr = std::shared_ptr<KinKal::Cylinder>;
        using DiskPtr = std::shared_ptr<KinKal::Disk>;
        // passive support as one cylindrical shell of effective material; elossRms_ is the relative rms of its energy loss from the
        // material's non-uniformity along z (rings or gaps), added to the straggling
        struct SupportShell {
          SurfaceId sid_;
          CylPtr surface_;
          std::string material_;
          double thickness_;
          double elossRms_;
        };

        // default constructor with nominal geometry
        Tracker(CylPtr outer, CylPtr inner,
            DiskPtr front, DiskPtr mid, DiskPtr back, std::optional<SupportShell> const& support = std::nullopt) :
          outer_(outer), inner_(inner),
          front_(front), mid_(mid), back_(back), support_(support) {}
        // accessors
        // return by reference
        auto const& outer() const { return *outer_; }
        auto const& inner() const { return *inner_; }
        auto const& front() const { return *front_; }
        auto const& middle() const { return *mid_; }
        auto const& back() const { return *back_; }
        auto const& outerPtr() const { return outer_; }
        auto const& innerPtr() const { return inner_; }
        auto const& frontPtr() const { return front_; }
        auto const& middlePtr() const { return mid_; }
        auto const& backPtr() const { return back_; }
        auto const& support() const { return support_; }

      private:
        CylPtr outer_, inner_; // active volume boundary
        DiskPtr front_, mid_, back_; // standard reference planes
        std::optional<SupportShell> support_; // passive support outside the straws
    };
  }
}

#endif
