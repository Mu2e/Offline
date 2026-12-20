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
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>
namespace mu2e {
  namespace KKGeom {
    // Passive support outside the straws: the stiffening rings, each crossed along the straight line through its (r,z) cross section,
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
      // path length in all rings of the straight line point + s*dir (dir a unit vector) around point; sentry is where it first enters
      // a ring and first that ring, -1 if it meets none
      double ringPath(KinKal::VEC3 const& point, KinKal::VEC3 const& dir, double& sentry, int& first) const {
        double path(0.0);
        first = -1;
        for(size_t iring = 0; iring < rings_.size(); ++iring){
          double s(0.0);
          double chord = ringChord(iring,point,dir,s);
          if(chord <= 0.0) continue;
          path += chord;
          if(first < 0 || s < sentry){ sentry = s; first = static_cast<int>(iring); }
        }
        return path;
      }
      // path length in ring iring of the straight line point + s*dir (dir a unit vector), over the part of the ring cross section around
      // point (inside its radial span); sentry is where it starts. 0 if the line misses the ring there
      double ringChord(size_t iring, KinKal::VEC3 const& point, KinKal::VEC3 const& dir, double& sentry) const {
        static constexpr double inf = std::numeric_limits<double>::max();
        auto const& ring = rings_.at(iring);
        double const a = dir.X()*dir.X() + dir.Y()*dir.Y(), b = point.X()*dir.X() + point.Y()*dir.Y();
        double const c = point.Perp2();
        if(c <= ring.rin_*ring.rin_ || c >= ring.rout_*ring.rout_) return 0.0;
        double slo(-inf), shi(inf);
        if(a > 0.0){
          // the radial span around s = 0: inside the outer radius, and not yet back inside the inner one
          double const dout = std::sqrt(b*b - a*(c - ring.rout_*ring.rout_));
          slo = (-b - dout)/a; shi = (-b + dout)/a;
          double const din2 = b*b - a*(c - ring.rin_*ring.rin_);
          if(din2 >= 0.0){
            double const s1 = (-b - std::sqrt(din2))/a, s2 = (-b + std::sqrt(din2))/a;
            if(s1 > 0.0) shi = std::min(shi,s1);
            else slo = std::max(slo,s2);
          }
        }
        if(dir.Z() != 0.0){
          double const z1 = (ring.zlo_ - point.Z())/dir.Z(), z2 = (ring.zhi_ - point.Z())/dir.Z();
          slo = std::max(slo,std::min(z1,z2)); shi = std::min(shi,std::max(z1,z2));
        } else if(point.Z() < ring.zlo_ || point.Z() > ring.zhi_) return 0.0;
        if(shi <= slo) return 0.0;
        if(ring.dphi_ < 2.0*M_PI){
          auto const mid = point + 0.5*(slo+shi)*dir;
          if(std::remainder(mid.Phi() - ring.phi0_ - M_PI, 2.0*M_PI) + M_PI > ring.dphi_) return 0.0; // azimuth from phi0 in [0,2pi)
        }
        sentry = slo;
        return shi - slo;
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
