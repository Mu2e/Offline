//
//  A volume of passive material: a KinKal::AxisAlignedBox (a concrete slab) and the six rectangles bounding it.  The extrapolation finds where
//  a track enters and leaves it through its faces and adds the material of the path inside it as one thick volume crossing.
//
#ifndef KinKalGeom_PassiveMaterialVolume_hh
#define KinKalGeom_PassiveMaterialVolume_hh
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "KinKal/General/Vectors.hh"
#include "KinKal/Geometry/AxisAlignedBox.hh"
#include "KinKal/Geometry/Rectangle.hh"
#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <string>
namespace mu2e {
  namespace KKGeom {
    struct PassiveMaterialVolume {
      using Box = KinKal::AxisAlignedBox;
      SurfaceId sid_;
      Box box_; // detector coordinates
      std::string material_;
      std::array<std::shared_ptr<KinKal::Rectangle>,6> faces_; // outward normals along -x, +x, -y, +y, -z, +z; the sweep targets
      PassiveMaterialVolume(SurfaceId const& sid, Box const& box, std::string const& material) : sid_(sid), box_(box), material_(material) {
        std::array<KinKal::VEC3,3> const axes{KinKal::VEC3(1.0,0.0,0.0),KinKal::VEC3(0.0,1.0,0.0),KinKal::VEC3(0.0,0.0,1.0)};
        auto const center = box_.center();
        // the Rectangle v direction is normal x u, along the third axis
        for(int axis = 0; axis < 3; ++axis){
          int const uaxis = (axis+1)%3, vaxis = (axis+2)%3;
          for(int side = 0; side < 2; ++side){
            double const sign = side == 0 ? -1.0 : 1.0;
            faces_[2*axis+side] = std::make_shared<KinKal::Rectangle>(sign*axes[axis],axes[uaxis],center + sign*box_.halfLength(axis)*axes[axis],
                box_.halfLength(uaxis),box_.halfLength(vaxis));
          }
        }
      }
      // length of the straight line point + s*dir (dir a unit vector), s >= 0, inside the box
      double chord(KinKal::VEC3 const& point, KinKal::VEC3 const& dir) const {
        double s0 = 0.0, s1 = std::numeric_limits<double>::max();
        for(int axis = 0; axis < 3; ++axis){
          double const p = Box::coordinate(point,axis), d = Box::coordinate(dir,axis);
          if(d == 0.0){
            if(p < box_.low(axis) || p > box_.high(axis)) return 0.0;
            continue;
          }
          double const a = (box_.low(axis)-p)/d, b = (box_.high(axis)-p)/d;
          s0 = std::max(s0,std::min(a,b));
          s1 = std::min(s1,std::max(a,b));
        }
        return s1 > s0 ? s1-s0 : 0.0;
      }
    };
  }
}
#endif
