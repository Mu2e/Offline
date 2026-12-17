#ifndef Mu2eKinKal_KKVolumeXing_hh
#define Mu2eKinKal_KKVolumeXing_hh
//
//  Describe the effects of a kinematic trajectory crossing a thick volume of passive material (a concrete slab).  The crossing is the
//  far end of the path through the volume in the extrapolation direction; KinKal integrates the material along the path
//  (KinKal::ElementXing::volumeEffects) and applies it there as full particle-state noise when the trajectory is extrapolated
//
#include "KinKal/Detector/ElementXing.hh"
#include "KinKal/Geometry/Intersection.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/General/TimeDir.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include <memory>
#include <ostream>
#include <vector>

namespace mu2e {
  template <class KTRAJ> class KKVolumeXing : public KinKal::ElementXing<KTRAJ> {
    public:
      using PTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
      using KTRAJPTR = std::shared_ptr<KTRAJ>;
      // construct from the volume Id and material, the intersection at the far end of the path, the path length, and the extrapolation direction
      KKVolumeXing(SurfaceId const& sid, MatEnv::DetMaterial const& mat, KinKal::Intersection const& inter, KTRAJPTR reftraj, double path, KinKal::TimeDir tdir);
      virtual ~KKVolumeXing() {}
      KKVolumeXing(KKVolumeXing const& rhs) = default;
      std::shared_ptr< KinKal::ElementXing<KTRAJ> > clone(CloneContext& context) const override {
        auto rv = std::make_shared< KKVolumeXing<KTRAJ> >(*this);
        rv->setReferenceTrajectoryPtr(std::make_shared<KTRAJ>(*reftrajptr_));
        return rv;
      }
      // ElementXing interface; extrapolated crossings are never refit, so the reference is only moved to the piece holding the crossing
      void updateReference(PTRAJ const& ptraj, KinKal::MetaIterConfig const&) override { reftrajptr_ = ptraj.nearestTraj(inter_.time_); }
      void updateState(KinKal::MetaIterConfig const& config,bool first) override { fparams_ = this->parameterChange(); }
      KinKal::Parameters params() const override { return fparams_; }
      double time() const override { return inter_.time_; }
      double transitTime() const override { return path_/reftrajptr_->speed(inter_.time_); }
      KTRAJ const& referenceTrajectory() const override { return *reftrajptr_; }
      std::vector<KinKal::MaterialXing> const& matXings() const override { return mxings_; }
      void print(std::ostream& ost=std::cout,int detail=0) const override;
      bool active() const override { return !mxings_.empty(); }
      bool volume() const override { return true; }
      // specific accessors
      auto const& intersection() const { return inter_; }
      auto const& surfaceId() const { return sid_; }
      double path() const { return path_; }
      KinKal::TimeDir timeDirection() const { return tdir_; }
      // the integrated effects, cached: they depend only on the direction and the reference momentum (the mass and path are fixed)
      KinKal::VolumeEffects volumeEffects(KinKal::TimeDir tdir) const override;
      // the integrated effects in the extrapolation direction of this crossing
      KinKal::VolumeEffects volumeEffects() const { return volumeEffects(tdir_); }
      void setReferenceTrajectoryPtr(KTRAJPTR ptr){ reftrajptr_ = ptr; }
    private:
      SurfaceId sid_;
      KinKal::Intersection inter_; // where the path leaves the volume in the extrapolation direction
      KTRAJPTR reftrajptr_;
      double path_; // path length through the volume (mm)
      KinKal::TimeDir tdir_;
      std::vector<KinKal::MaterialXing> mxings_;
      KinKal::Parameters fparams_;
      struct VolumeCache { bool valid_ = false; KinKal::TimeDir tdir_ = KinKal::TimeDir::forwards; double mom_ = 0.0; KinKal::VolumeEffects veff_; };
      mutable VolumeCache cache_;
  };

  template <class KTRAJ> KKVolumeXing<KTRAJ>::KKVolumeXing(SurfaceId const& sid, MatEnv::DetMaterial const& mat, KinKal::Intersection const& inter,
      KTRAJPTR reftraj, double path, KinKal::TimeDir tdir) : sid_(sid), inter_(inter), reftrajptr_(reftraj), path_(path), tdir_(tdir) {
    if(path_ > 0.0) mxings_.emplace_back(mat,path_);
  }

  template <class KTRAJ> KinKal::VolumeEffects KKVolumeXing<KTRAJ>::volumeEffects(KinKal::TimeDir tdir) const {
    double const mom = reftrajptr_->momentum();
    if(!cache_.valid_ || cache_.tdir_ != tdir || cache_.mom_ != mom){
      cache_.veff_ = this->integrateVolume(tdir);
      cache_.tdir_ = tdir;
      cache_.mom_ = mom;
      cache_.valid_ = true;
    }
    return cache_.veff_;
  }

  template <class KTRAJ> void KKVolumeXing<KTRAJ>::print(std::ostream& ost,int detail) const {
    ost << "Volume Xing " << sid_ << " time " << this->time() << " path " << path_ << std::endl;
  }
}
#endif
