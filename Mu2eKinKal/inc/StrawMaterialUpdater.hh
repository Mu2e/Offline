#ifndef Mu2eKinKal_StrawMaterialUpdater_hh
#define Mu2eKinKal_StrawMaterialUpdater_hh
//
//  Track-level correction of the straw material effects: a KinKal LamellarMaterialUpdater (see KinKal Fit/LamellarMaterialUpdater.hh)
//  using the gas, wall and wire crossings of the active straws of the track, with the common Lynch-Dahl scattering
//  fraction (KinKalGeom ScatteringFraction) for the total. The scale is passed as a StrawMaterialScale payload,
//  which only the KKStrawXings read, in their first update of the meta-iteration. It is computed from the state at the
//  end of the previous meta-iteration. Straw crossings not yet updated (at the start of a fit, or added by an extension)
//  use the material crossings they will have after their first update.
//  The updater is added to the meta-iterations whose updater list (MetaIterationSettings) names 'StrawMaterialUpdater',
//  configured by the corresponding StrawMaterialUpdaterSettings entry (see StrawMaterialConfig.hh and makeTrackConfig below).
//  The scale persists in the KKStrawXings through later meta-iterations until the updater runs again.
//
#include "KinKal/Fit/LamellarMaterialUpdater.hh"
#include "KinKal/Fit/Config.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawXing.hh"
#include "Offline/Mu2eKinKal/inc/StrawMaterialScale.hh"
#include "Offline/Mu2eKinKal/inc/StrawMaterialConfig.hh"
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include <memory>
namespace mu2e {
  template <class KTRAJ> class StrawMaterialUpdater : public KinKal::LamellarMaterialUpdater<KTRAJ,StrawMaterialScale> {
    public:
      using MU = KinKal::LamellarMaterialUpdater<KTRAJ,StrawMaterialScale>;
      using EXING = typename MU::EXING;
      using KKSTRAWXING = KKStrawXing<KTRAJ>;
      explicit StrawMaterialUpdater(StrawMaterialConfig const& smconfig) : MU(smconfig.config_) {}
    protected:
      KinKal::MaterialXingCol const* materialXings(EXING const& exing, KinKal::MetaIterConfig const& miconfig, KinKal::MaterialXingCol& buffer) const override;
  };

  template <class KTRAJ> KinKal::MaterialXingCol const* StrawMaterialUpdater<KTRAJ>::materialXings(EXING const& exing,
      KinKal::MetaIterConfig const& miconfig, KinKal::MaterialXingCol& buffer) const {
    auto const* sxing = dynamic_cast<KKSTRAWXING const*>(&exing);
    if(sxing == nullptr || !sxing->active()) return nullptr;
    if(!sxing->matXings().empty()) return &sxing->matXings();
    // not yet updated: use the crossings it will have after its first update, with this meta-iteration's straw crossing configuration
    auto const* sxconfig = miconfig.findUpdater<StrawXingUpdater>();
    auto const& sxc = sxconfig != nullptr ? *sxconfig : sxing->config();
    if(sxc.nsig_ < 0.0) return nullptr;
    sxing->strawMaterial().findXings(sxing->closestApproach().tpData(),sxc.nsig_,buffer);
    return &buffer;
  }

  namespace Mu2eKinKal {
    // make the KinKal configuration, adding a StrawMaterialUpdater to each meta-iteration configured with a StrawMaterialConfig
    template <class KTRAJ> KinKal::Config makeTrackConfig(KinKalConfig const& fconfig) {
      auto config = makeConfig(fconfig);
      for(auto& miconfig : config.schedule_){
        auto const* smconfig = miconfig.findUpdater<StrawMaterialConfig>();
        if(smconfig != nullptr){
          typename KinKal::TrackUpdater<KTRAJ>::PTR updater = std::make_shared<StrawMaterialUpdater<KTRAJ>>(*smconfig);
          miconfig.addUpdater(std::any(updater));
        }
      }
      return config;
    }
  }
}
#endif
