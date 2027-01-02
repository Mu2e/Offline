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
#include "KinKal/General/Vectors.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <vector>
namespace mu2e {
  namespace KKGeom {
    // Passive support outside the straws: the stiffening rings, each crossed where the trajectory passes through its (r,z) cross section,
    // and the rest of the support (panel plates, beams, manifolds, electronics, services) as one cylindrical shell of effective material
    // between the ring inner radius and the tracker outer surface. The rings and the shell are crossed on two cylinders of different radius.
    struct TrackerSupport {
      struct Ring { double rin_, rout_, zlo_, zhi_, phi0_, dphi_; }; // tracker-local (r,z) cross section and azimuth span (rad)
      SurfaceId sid_; // index 0 is the shell, index i+1 the first ring i a crossing meets
      std::shared_ptr<KinKal::Cylinder> surface_; // the shell, at its mid radius
      std::shared_ptr<KinKal::Cylinder> ringSurface_; // where the rings are crossed, inside the radial span of every ring
      std::string material_; // the shell material
      double thickness_ = 0.0; // radial thickness of the shell (mm)
      double elossRms_ = 0.0; // relative rms of the shell energy loss from its non-uniformity along z (panel plates), added to the straggling
      std::string ringMaterial_;
      std::vector<Ring> rings_;
      double rmin_ = 0.0, rmax_ = 0.0; // radial span of all the rings
      // the ring containing pos (tracker-local), -1 if none
      int ringAt(KinKal::VEC3 const& pos) const {
        double const rho = pos.Rho();
        if(rho <= rmin_ || rho >= rmax_) return -1;
        for(size_t iring = 0; iring < rings_.size(); ++iring){
          auto const& ring = rings_[iring];
          if(rho <= ring.rin_ || rho >= ring.rout_ || pos.Z() <= ring.zlo_ || pos.Z() >= ring.zhi_) continue;
          if(ring.dphi_ < 2.0*M_PI && std::remainder(pos.Phi() - ring.phi0_ - M_PI, 2.0*M_PI) + M_PI > ring.dphi_) continue; // azimuth from phi0 in [0,2pi)
          return static_cast<int>(iring);
        }
        return -1;
      }
    };

    class Tracker {
      public:
        using CylPtr = std::shared_ptr<KinKal::Cylinder>;
        using DiskPtr = std::shared_ptr<KinKal::Disk>;

        // default constructor with nominal geometry
        Tracker(CylPtr outer, CylPtr inner,
            DiskPtr front, DiskPtr mid, DiskPtr back, std::optional<TrackerSupport> const& support = std::nullopt) :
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
        std::optional<TrackerSupport> support_; // passive support outside the straws
    };
  }
}

#endif
