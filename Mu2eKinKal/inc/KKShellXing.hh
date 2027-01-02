#ifndef Mu2eKinKal_KKShellXing_hh
#define Mu2eKinKal_KKShellXing_hh
//
//  Describe the effects of a kinematic trajectory crossing a thin shell of material defined by a surface
//  Used in the kinematic Kalman fit
//
#include "KinKal/Detector/ElementXing.hh"
#include "KinKal/Geometry/Surface.hh"
#include "KinKal/Geometry/ParticleTrajectoryIntersect.hh"
#include "KinKal/Trajectory/PiecewiseClosestApproach.hh"
#include "KinKal/Trajectory/SensorLine.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/Detector/LamellarMaterialScale.hh"
#include "KinKal/General/TimeDir.hh"
#include "Offline/DataProducts/inc/SurfaceId.hh"
#include <algorithm>
#include <cmath>

namespace mu2e {
  template <class KTRAJ,class SURF> class KKShellXing : public KinKal::ElementXing<KTRAJ> {
    public:
      using PTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
      using KTRAJPTR = std::shared_ptr<KTRAJ>;
      using EXING = KinKal::ElementXing<KTRAJ>;
      using PCA = KinKal::PiecewiseClosestApproach<KTRAJ,KinKal::SensorLine>;
      using CA = KinKal::ClosestApproach<KTRAJ,KinKal::SensorLine>;
      using SURFPTR = std::shared_ptr<SURF>;
      // construct from a surface, material, intersection, and transverse thickness.
      // Material ionization eloss mode (mpv/moyalmean/bethemean) is configured per-material in
      // TrackerConditions/data/MaterialsList.data (KinKal 3.7.0+); no Offline path-scale correction.
      // elossrms: relative rms of the ionization loss from a non-uniform material, added to its straggling variance
      KKShellXing(SURFPTR surface, SurfaceId const& sid, MatEnv::DetMaterial const& mat, KinKal::Intersection inter, KTRAJPTR reftraj, double thickness, double tol,
          double elossrms=0.0);
      virtual ~KKShellXing() {}
      // clone op for reinstantiation
      KKShellXing(KKShellXing const& rhs) = default;
      std::shared_ptr< KinKal::ElementXing<KTRAJ> > clone(CloneContext& context) const override{
        auto rv = std::make_shared< KKShellXing<KTRAJ,SURF> >(*this);
        //auto ptr = context.get(reftrajptr_);
        auto ptr = std::make_shared<KTRAJ>(*reftrajptr_);
        rv->setReferenceTrajectoryPtr(ptr);
        return rv;
      };
      // ElementXing interface
      void updateReference(PTRAJ const& ptraj, KinKal::MetaIterConfig const&) override; // the intersection time sets the piece, so the piece-move limit does not apply
      void updateState(KinKal::MetaIterConfig const& config,bool first) override;
      KinKal::Parameters params() const override;
      double time() const override { return inter_.time_; }
      double transitTime() const override;
      KTRAJ const& referenceTrajectory() const override { return *reftrajptr_; }
      std::vector<KinKal::MaterialXing>const&  matXings() const override { return mxings_; }
      void print(std::ostream& ost=std::cout,int detail=0) const override;
      bool active() const override { return mxings_.size() > 0; }
      // specific accessors
      auto const& intersection() const { return inter_; }
      auto const& material() const { return mat_; }
      auto const& surfaceId() const { return sid_; }
      // other accessors
      void setReferenceTrajectoryPtr(KTRAJPTR ptr){ reftrajptr_ = ptr; }
    private:
      void setMaterial(); // the material xing at the current intersection, with the straggling variance scaled for elossrms_
      SURFPTR surf_; // surface
      SurfaceId sid_; // surface Id
      MatEnv::DetMaterial const& mat_;
      KinKal::Intersection inter_; // most recent intersection
      KTRAJPTR reftrajptr_; // reference trajectory
      std::vector<KinKal::MaterialXing> mxings_; // material xing
      double thick_; // shell thickness
      double tol_; // tolerance for intersection
      double varscale_; // variance scale, for annealing
      double elossrms_; // relative rms of the ionization loss from material non-uniformity
      KinKal::Parameters fparams_; // 1st-order parameter change for forwards time
  };

  template <class KTRAJ,class SURF> KKShellXing<KTRAJ,SURF>::KKShellXing(SURFPTR surface, SurfaceId const& sid, MatEnv::DetMaterial const& mat, KinKal::Intersection inter,
      std::shared_ptr<KTRAJ> reftrajptr, double thickness, double tol, double elossrms) :
    surf_(surface), sid_(sid), mat_(mat), inter_(inter), reftrajptr_(reftrajptr), thick_(thickness),tol_(tol),
    varscale_(1.0), elossrms_(elossrms)
  {
    setMaterial();
  }

  template <class KTRAJ,class SURF> void KKShellXing<KTRAJ,SURF>::setMaterial() {
    mxings_.clear();
    if(!inter_.good()) return;
    // compute the path length
    double dotprod = std::max(1e-6,std::fabs(inter_.norm_.Dot(inter_.pdir_)));
    double pathlen = thick_/dotprod;
    mxings_.emplace_back(mat_, pathlen);
    if(elossrms_ > 0.0){
      auto im = mat_.ionizationMoments(reftrajptr_->momentum(),pathlen,reftrajptr_->mass());
      KinKal::LamellarMaterialScale mscale;
      if(im.var_ > 0.0) mscale.ionization_elossvar_ = 1.0 + elossrms_*elossrms_*im.eloss_*im.eloss_/im.var_;
      this->setMaterialScale(mscale);
    }
  }

  template <class KTRAJ,class SURF> void KKShellXing<KTRAJ,SURF>::updateReference(KinKal::ParticleTrajectory<KTRAJ> const& ptraj, KinKal::MetaIterConfig const&) {
    auto const& neartrajptr = ptraj.nearestTraj(inter_.time_);
    if(neartrajptr != reftrajptr_){
      // traj has changed; try intersecting with this piece
      reftrajptr_ = neartrajptr;
      // The search is in bounds only (the KinKal default), so material inside the fit (ie calorimeter material added by KKFit) is never
      // replaced by an out-of-bounds crossing found elsewhere on the surface, which would switch off its material.
      // Extrapolated crossings (including near misses, see ExtrapolateSweep) are added after the fit and are never refreshed
      auto newinter = KinKal::intersect(*reftrajptr_,*surf_, reftrajptr_->range(),tol_);
      // a crossing inside the fit can move into a neighboring piece (ie when the fit is split into BField domains):
      // search the full trajectory near the previous crossing
      if(!(newinter.onsurface_ && newinter.inrange_)){
        static const double dt(1.0); // ns
        newinter = KinKal::intersect(ptraj,*surf_,KinKal::TimeRange(inter_.time_-dt,inter_.time_+dt),tol_);
        if(newinter.onsurface_ && newinter.inrange_)reftrajptr_ = ptraj.nearestTraj(newinter.time_);
      }
      // keep the previous crossing rather than one with an invalid time if the surface can't be found
      if(newinter.onsurface_ && newinter.inrange_)inter_ = newinter;
      // there can be multiple intersections. Not clear if there's a good answer here TODO
    }
  }

  template <class KTRAJ,class SURF> void KKShellXing<KTRAJ,SURF>::updateState(KinKal::MetaIterConfig const& miconfig,bool first) {
    // reset. This assumes we're off the surface
    fparams_ = KinKal::Parameters();
    // check if we are on the surface; if so, create the xing
    setMaterial();
    if(inter_.good()) fparams_ = this->parameterChange(varscale_);
  }

  template <class KTRAJ,class SURF> KinKal::Parameters KKShellXing<KTRAJ,SURF>::params() const {
    return fparams_;
  }

  template <class KTRAJ,class SURF> double KKShellXing<KTRAJ,SURF>::transitTime() const {
    double dotprod = std::max(1e-6,fabs(inter_.norm_.Dot(inter_.pdir_)));
    double pathlen = thick_/dotprod;
    return pathlen/reftrajptr_->speed();
  }

  template <class KTRAJ,class SURF> void KKShellXing<KTRAJ,SURF>::print(std::ostream& ost,int detail) const {
    ost <<"Shell Xing time " << this->time();
    ost << std::endl;
  }

  // True if the particle stops in this crossing's material going forwards in time: the mean energy loss reaches the kinetic energy.
  template <class KTRAJ> bool rangesOut(KinKal::ElementXing<KTRAJ> const& xing, KinKal::TimeDir tdir) {
    if(tdir != KinKal::TimeDir::forwards) return false;
    double dmom, paramomvar, perpmomvar;
    xing.materialEffects(dmom,paramomvar,perpmomvar);
    auto const& ref = xing.referenceTrajectory();
    double energy = ref.energy();
    return -dmom*ref.momentum()/energy >= energy - ref.mass(); // materialEffects gives dmom = dE E/p
  }

}
#endif
