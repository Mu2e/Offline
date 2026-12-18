//
//  Top-level object for referencing geometry (surfaces) used in KinKal, either
//  hierarchically or by Surface Id
//  original author: David Brown (LBNL) 2023
//
#ifndef KinKalGeom_KinKalGeom_hh
#define KinKalGeom_KinKalGeom_hh
#include "Offline/KinKalGeom/inc/Tracker.hh"
#include "Offline/KinKalGeom/inc/StoppingTarget.hh"
#include "Offline/KinKalGeom/inc/DetectorSolenoid.hh"
#include "Offline/KinKalGeom/inc/CRV.hh"
#include "Offline/KinKalGeom/inc/Calo.hh"
#include "Offline/KinKalGeom/inc/CaloFrontPanelPipes.hh"
#include "Offline/KinKalGeom/inc/CaloInnerSupport.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include "KinKal/Geometry/Surface.hh"
#include "KinKal/Geometry/Plane.hh"
#include "KinKal/Geometry/Rectangle.hh"
#include "Offline/Mu2eInterfaces/inc/Detector.hh"
#include <array>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <map>
#include <vector>
#include <string>
namespace mu2e {
  class KinKalGeom : public Detector {
    public:
      using SurfacePtr = std::shared_ptr<KinKal::Surface>;
      using RecPtr = std::shared_ptr<KinKal::Rectangle>;
      using PlanePtr = std::shared_ptr<KinKal::Plane>;
      using SurfacePair =std::pair<const SurfaceId, SurfacePtr >;
      using SurfacePairCollection = std::vector<SurfacePair>;
      using SurfacePairIter = std::multimap<SurfaceId,SurfacePtr>::const_iterator;
      using KKGMap = std::multimap<SurfaceId,SurfacePtr>;
      struct PassiveMaterialPlane {
        SurfaceId sid_;
        PlanePtr surface_;  // any planar surface: Rectangle (strongback) or Annulus (DS end walls)
        std::string material_;
        double thickness_;
        PassiveMaterialPlane(SurfaceId const& sid, PlanePtr const& surface, std::string const& material, double thickness) :
          sid_(sid), surface_(surface), material_(material), thickness_(thickness) {}
      };
      using PassiveMaterialPlaneCollection = std::vector<PassiveMaterialPlane>;
      // An axis-aligned box of passive material (a concrete slab).  The extrapolation finds where a track enters and leaves it through its
      // faces and adds the material of the path inside it as one thick volume crossing
      struct PassiveMaterialSlab {
        SurfaceId sid_;
        KinKal::VEC3 low_, high_; // low and high corners (detector coordinates)
        int normalAxis_ = 0; // the axis of the slab thickness (0 = x, 1 = y, 2 = z)
        std::string material_;
        std::array<RecPtr,6> faces_; // faces with outward normals along -x, +x, -y, +y, -z, +z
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
      using PassiveMaterialSlabCollection = std::vector<PassiveMaterialSlab>;
      // default constructor, now using GeometryService to create content
      KinKalGeom(){}
      // accessor to the raw map
      auto const& map() const { return map_; }
      // find all surfaces that match an Id. Return vector can have >1 entry if the wildcard index (-1) is provided
      void surfaces(SurfaceId const& sid, std::vector<SurfacePair>& surfs) const;
      // find all surfaces that match a vector of Ids
      void surfaces(std::vector<SurfaceId> const& ids, std::vector<SurfacePair>& surfs) const;
      // hierarchical accessors
      auto const& DS() const {return ds_; }
      auto const& ST() const {return st_; }
      auto const& tracker() const {return tracker_; }
      auto const& calo() const {return calo_; }
      auto const& CRV() const {return crv_; }
      auto const& passiveMaterialPlanes() const { return passiveMaterialPlanes_; }
      auto const& passiveMaterialSlabs() const { return passiveMaterialSlabs_; }
      // calorimeter front panel layers, kept apart from passiveMaterialPlanes as they are crossed by
      // downstream tracks on their way to the calo disks, not by the CRV extrapolation
      auto const& caloMaterialPlanes() const { return caloMaterialPlanes_; }
      // cooling pipes inside the calorimeter front panels, one entry per disk
      auto const& caloFrontPanelPipes() const { return caloFrontPanelPipes_; }
      // aluminium and carbon fiber rings at the inner edge of the crystal case, one entry per disk
      auto const& caloInnerSupports() const { return caloInnerSupports_; }
    private:
      // local copy of detector objects; these hold the actual (typed) surface objects
      std::unique_ptr<KKGeom::Tracker> tracker_;
      std::unique_ptr<KKGeom::DetectorSolenoid> ds_;
      std::unique_ptr<KKGeom::StoppingTarget> st_;
      std::unique_ptr<KKGeom::Calo> calo_;
      std::unique_ptr<KKGeom::CRV> crv_;
      PassiveMaterialPlaneCollection passiveMaterialPlanes_;
      PassiveMaterialSlabCollection passiveMaterialSlabs_;
      PassiveMaterialPlaneCollection caloMaterialPlanes_;
      std::vector<KKGeom::CaloFrontPanelPipes> caloFrontPanelPipes_;
      std::vector<KKGeom::CaloInnerSupport> caloInnerSupports_;
      // the map used to find surfaces by Id
      KKGMap map_;
      // allow GeometryService to access internals, to avoid link loop
      friend class KinKalGeomMaker;
  };
}

#endif
