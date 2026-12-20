//
//  An axis-aligned box of passive material (a concrete slab).  The extrapolation finds where a track enters and leaves it through its
//  faces and adds the material of the path inside it as one thick volume crossing.
//
#ifndef KinKalGeom_PassiveMaterialSlab_hh
#define KinKalGeom_PassiveMaterialSlab_hh
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "KinKal/General/Vectors.hh"
#include "KinKal/Geometry/Rectangle.hh"
#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <string>
namespace mu2e {
  namespace KKGeom {
    struct PassiveMaterialSlab {
      SurfaceId sid_;
      KinKal::VEC3 low_, high_; // low and high corners (detector coordinates)
      std::string material_;
      std::array<std::shared_ptr<KinKal::Rectangle>,6> faces_; // faces with outward normals along -x, +x, -y, +y, -z, +z
      // length of the straight line point + s*dir (dir a unit vector), s >= 0, inside the box
      double chord(KinKal::VEC3 const& point, KinKal::VEC3 const& dir) const {
        double s0 = 0.0, s1 = std::numeric_limits<double>::max();
        std::array<double,3> const p{point.X(),point.Y(),point.Z()}, d{dir.X(),dir.Y(),dir.Z()};
        std::array<double,3> const lo{low_.X(),low_.Y(),low_.Z()}, hi{high_.X(),high_.Y(),high_.Z()};
        for(int k = 0; k < 3; ++k){
          if(d[k] == 0.0){
            if(p[k] < lo[k] || p[k] > hi[k]) return 0.0;
            continue;
          }
          double a = (lo[k]-p[k])/d[k], b = (hi[k]-p[k])/d[k];
          s0 = std::max(s0,std::min(a,b));
          s1 = std::min(s1,std::max(a,b));
        }
        return s1 > s0 ? s1-s0 : 0.0;
      }
    };
  }
}
#endif
