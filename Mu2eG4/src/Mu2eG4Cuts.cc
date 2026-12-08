// Andrei Gaponenko, 2015

#include <string>
#include <memory>
#include <array>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>

#include "cetlib_except/exception.h"
#include "fhiclcpp/ParameterSet.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Core/ProducesCollector.h"
#include "art/Framework/Core/ConsumesCollector.h"
#include "canvas/Utilities/InputTag.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "CLHEP/Vector/ThreeVector.h"

#include "Geant4/G4Track.hh"
#include "Geant4/G4Step.hh"
#include "Geant4/G4VProcess.hh"
#include "Geant4/G4LogicalVolume.hh"
#include "Geant4/G4Region.hh"
#include "Geant4/G4RegionStore.hh"

#include "Offline/Mu2eG4/inc/IMu2eG4Cut.hh"
#include "Offline/Mu2eG4/inc/Mu2eG4ResourceLimits.hh"
#include "Offline/MCDataProducts/inc/ProcessCode.hh"
#include "Offline/Mu2eG4/inc/SimParticleHelper.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"
#include "Offline/Mu2eG4/inc/getPhysicalVolumeOrThrow.hh"
#include "Offline/DataProducts/inc/PDGCode.hh"

#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"

namespace mu2e {
  namespace Mu2eG4Cuts {
    using namespace std;
    typedef std::vector<fhicl::ParameterSet> PSVector;

    //================================================================
    // A common implementation for some of the required IMu2eG4Cut methods
    class IOHelper: virtual public IMu2eG4Cut {
    public:
      virtual void declareProducts(art::ProducesCollector& pc, art::ConsumesCollector& cc) override;
      virtual void finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) override;
      virtual void beginEvent(const art::Event& evt, const SimParticleHelper& spHelper) override;
      virtual void put(art::Event& event) override;
      virtual void deleteCutsData() override;

    protected:
      explicit IOHelper(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& mu2elimits)
        : steppingOutputName_(pset.get<string>("write", ""))
        , preSimulatedHitTag_(pset.get<art::InputTag>("preSimulatedHits", art::InputTag()))
        , spHelper_()
        , mu2elimits_(&mu2elimits)
        , overflowWarningPrinted_(false)
      {}

      std::string steppingOutputName_;
      std::unique_ptr<StepPointMCCollection> steppingOutput_;
      art::InputTag preSimulatedHitTag_;
      CLHEP::Hep3Vector mu2eOrigin_;
      const SimParticleHelper *spHelper_;
      const Mu2eG4ResourceLimits *mu2elimits_;
      bool overflowWarningPrinted_; // in the current event

      void addHit(const G4Step *aStep);
    };

    void IOHelper::declareProducts(art::ProducesCollector& pc, art::ConsumesCollector& cc) {

      if(!steppingOutputName_.empty()) {
        if(preSimulatedHitTag_ != art::InputTag()) {
          cc.consumes<StepPointMCCollection>(preSimulatedHitTag_);
        }

       pc.produces<StepPointMCCollection>(steppingOutputName_);
      }
    }

    void IOHelper::beginEvent(const art::Event& evt, const SimParticleHelper& spHelper) {
      spHelper_ = &spHelper;
      overflowWarningPrinted_ = false;
      if(!steppingOutputName_.empty()) {
        steppingOutput_ = make_unique<StepPointMCCollection>();
        if(preSimulatedHitTag_ != art::InputTag()) {
          const auto& inhits = evt.getValidHandle<StepPointMCCollection>(preSimulatedHitTag_);
          steppingOutput_->reserve(inhits->size());
          for(const auto& hit: *inhits) {
            steppingOutput_->emplace_back(hit);
          }
        }

      }
    }

    void IOHelper::put(art::Event& evt) {
      if(steppingOutput_) {
        evt.put(std::move(steppingOutput_), steppingOutputName_);
      }
    }

    void IOHelper::deleteCutsData(){
      if(steppingOutput_) {
        steppingOutput_ = nullptr;
      }
    }

    void IOHelper::finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) {
      mu2eOrigin_ = mu2eOriginInWorld;
    }

    void IOHelper::addHit(const G4Step *aStep) {
      if(steppingOutput_->size() < mu2elimits_->maxStepPointCollectionSize()) {

        G4VProcess const* process = aStep->GetPostStepPoint()->GetProcessDefinedStep();
        if(!process) {
          throw cet::exception("GEANT4")<<"ProcessDefinedStep: process not specified for particle "
                                        << aStep->GetTrack()->GetParticleDefinition()->GetParticleName()
                                        << " in file "<<__FILE__<<" line "<<__LINE__
                                        <<" function "<<__func__<<"()\n";
        }

        ProcessCode endCode = ProcessCode::findByName(process->GetProcessName());

        // The point's coordinates are saved in the mu2e coordinate system.
        steppingOutput_->
          push_back(StepPointMC(spHelper_->particlePtr(aStep->GetTrack()),
                                aStep->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(),
                                aStep->GetTotalEnergyDeposit(),
                                aStep->GetNonIonizingEnergyDeposit(),
                                0., // visible energy deposit; used in scintillators
                                aStep->GetPreStepPoint()->GetGlobalTime(),
                                aStep->GetPreStepPoint()->GetProperTime(),
                                aStep->GetPreStepPoint()->GetPosition() - mu2eOrigin_,
                                aStep->GetPostStepPoint()->GetPosition() - mu2eOrigin_,
                                aStep->GetPreStepPoint()->GetMomentum(),
                                aStep->GetPostStepPoint()->GetMomentum(),
                                aStep->GetStepLength(),
                                endCode
                                ));
      }
      else {
        if(!overflowWarningPrinted_) {
          overflowWarningPrinted_ = true;
          mf::LogWarning("G4") << "Maximum number of entries reached in steppingOutput collection "
                               << steppingOutputName_ << ": " << steppingOutput_->size() << endl;
        }
      }
    }


    //================================================================
    class Union: virtual public IMu2eG4Cut,
                 public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      // Sequences need a different implementation
      virtual void declareProducts(art::ProducesCollector& pc, art::ConsumesCollector& cc) override;
      virtual void beginEvent(const art::Event& evt, const SimParticleHelper& spHelper) override;
      virtual void put(art::Event&  evt) override;
      virtual void deleteCutsData() override;
      virtual void finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) override;

      explicit Union(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    private:
      std::vector<std::unique_ptr<IMu2eG4Cut> > cuts_;
    };

    Union::Union(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
    {
      PSVector pars = pset.get<PSVector>("pars");
      for(const auto& p: pars) {
        cuts_.emplace_back(createMu2eG4Cuts(p, lim));
      }
    }

    bool Union::steppingActionCut(const G4Step *step) {
      bool result = false;
      for(const auto& cut : cuts_) {
        if(cut->steppingActionCut(step)) {
          result = true;
          if(steppingOutput_) {
            addHit(step);
          }
          break;
        }
      }
      return result;
    }

    bool Union::stackingActionCut(const G4Track *trk) {
      bool result = false;
      for(const auto& cut : cuts_) {
        if(cut->stackingActionCut(trk)) {
          result = true;
          break;
        }
      }
      return result;
    }

    void Union::declareProducts(art::ProducesCollector& pc, art::ConsumesCollector& cc) {
      IOHelper::declareProducts(pc, cc);
      for(auto& cut: cuts_) {
        cut->declareProducts(pc, cc);
      }
    }

    void Union::finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) {
      IOHelper::finishConstruction(mu2eOriginInWorld);
      for(auto& cut: cuts_) {
        cut->finishConstruction(mu2eOriginInWorld);
      }
    }

    void Union::beginEvent(const art::Event& evt, const SimParticleHelper& spHelper) {
      IOHelper::beginEvent(evt, spHelper);
      for(auto& cut: cuts_) {
        cut->beginEvent(evt, spHelper);
      }
    }

    void Union::put(art::Event& evt) {
      IOHelper::put(evt);
      for(auto& cut: cuts_) {
        cut->put(evt);
      }
    }

    void Union::deleteCutsData(){
      IOHelper::deleteCutsData();
      for(auto& cut: cuts_) {
        cut->deleteCutsData();
      }
    }


    //================================================================
    class Intersection: virtual public IMu2eG4Cut,
                        public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      // Sequences need a different implementation
      virtual void declareProducts(art::ProducesCollector& pc, art::ConsumesCollector& cc) override;
      virtual void beginEvent(const art::Event& evt, const SimParticleHelper& spHelper) override;
      virtual void put(art::Event& evt) override;
      virtual void deleteCutsData() override;
      virtual void finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) override;

      explicit Intersection(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    private:
      std::vector<std::unique_ptr<IMu2eG4Cut> > cuts_;
    };

    Intersection::Intersection(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
    {
      PSVector pars = pset.get<PSVector>("pars");
      for(const auto& p: pars) {
        cuts_.emplace_back(createMu2eG4Cuts(p, lim));
      }
    }

    bool Intersection::steppingActionCut(const G4Step *step) {
      bool result = true;
      for(const auto& cut : cuts_) {
        if(!cut->steppingActionCut(step)) {
          result = false;
          break;
        }
      }
      if(result && steppingOutput_) {
        addHit(step);
      }

      return result;
    }

    bool Intersection::stackingActionCut(const G4Track *trk) {
      bool result = true;
      for(const auto& cut : cuts_) {
        if(!cut->stackingActionCut(trk)) {
          result = false;
          break;
        }
      }
      return result;
    }

    void Intersection::declareProducts(art::ProducesCollector& pc, art::ConsumesCollector& cc) {
      IOHelper::declareProducts(pc, cc);
      for(auto& cut: cuts_) {
        cut->declareProducts(pc, cc);
      }
    }

    void Intersection::finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) {
      IOHelper::finishConstruction(mu2eOriginInWorld);
      for(auto& cut: cuts_) {
        cut->finishConstruction(mu2eOriginInWorld);
      }
    }

    void Intersection::beginEvent(const art::Event& evt, const SimParticleHelper& spHelper) {
      IOHelper::beginEvent(evt, spHelper);
      for(auto& cut: cuts_) {
        cut->beginEvent(evt, spHelper);
      }
    }

    void Intersection::put(art::Event& evt) {
      IOHelper::put(evt);
      for(auto& cut: cuts_) {
        cut->put(evt);
      }
    }

    void Intersection::deleteCutsData(){
      IOHelper::deleteCutsData();
      for(auto& cut: cuts_) {
        cut->deleteCutsData();
      }
    }


    //================================================================
    class PlaneHelper {
    public:
      explicit PlaneHelper(const fhicl::ParameterSet& pset);
      bool cut_impl(const CLHEP::Hep3Vector& pos);
    private:
      std::array<double,3> normal_;
      double offset_;
    };

    PlaneHelper::PlaneHelper(const fhicl::ParameterSet& pset)
      : offset_()
    {
      // FIXME: use pset.get<array>() when it is available
      vector<double> n{pset.get<vector<double> >("normal")};
      if(n.size() != 3) {
        throw std::runtime_error("SteppingCut::Plane(): normal should be a vector of 3 doubles. Error in pset = "+pset.to_string());
      }
      //std::copy(n.begin(), n.end(), &normal_[0]);
      std::copy(n.begin(), n.end(), normal_.begin());

      vector<double> x0{pset.get<vector<double> >("point")};
      if(x0.size() != 3) {
        throw cet::exception("CONFIG")<<"SteppingCut::Plane(): normal should be a vector of 3 doubles. "
                                      <<"Error in pset = "<<pset.to_string()<<"\n";

      }
      // the cut:
      //             (x-x0)*normal >= 0
      // rewrite as
      //
      //              x*normal >= x0*normal =: offset

      offset_ = std::inner_product(normal_.begin(), normal_.end(), x0.begin(), 0.);
    }

    bool PlaneHelper::cut_impl(const CLHEP::Hep3Vector& pos) {
      const bool result =
        (pos.x()*normal_[0] + pos.y()*normal_[1] + pos.z()*normal_[2] >= offset_);

      return result;
    }

    //================================================================
    class Plane: virtual public IMu2eG4Cut,
                 public IOHelper,
                 private PlaneHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit Plane(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    };

    Plane::Plane(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
      , PlaneHelper(pset)
    {}

    bool Plane::steppingActionCut(const G4Step *step) {
      const CLHEP::Hep3Vector& pos = step->GetPostStepPoint()->GetPosition();
      const bool result = cut_impl(pos);
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool Plane::stackingActionCut(const G4Track *trk) {
      const CLHEP::Hep3Vector& pos = trk->GetPosition();
      return cut_impl(pos);
    }

    //================================================================
    // This triggers on steps crossing the plane, not just on the
    // post-step point being behind the plane.  Therefore it is a
    // factor of two slower than Plane, but is sometimes useful
    // for its "virtual detector"-like functionality.

    class ObserverPlane: virtual public IMu2eG4Cut,
                         public IOHelper,
                         private PlaneHelper {
      bool doNotCut_;
    public:
      ObserverPlane(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
        : IOHelper(pset, lim)
        , PlaneHelper(pset)
        , doNotCut_(pset.get<bool>("doNotCut"))
      {}

      virtual bool stackingActionCut(const G4Track *trk) { return false; }
      virtual bool steppingActionCut(const G4Step  *step);
    };

    bool ObserverPlane::steppingActionCut(const G4Step *step) {
      const bool result =
        cut_impl(step->GetPostStepPoint()->GetPosition())
        && !cut_impl(step->GetPreStepPoint()->GetPosition());

      if(result && steppingOutput_) {
        addHit(step);
      }

      return doNotCut_ ? false : result;
    }

    //================================================================
    class VolumeCut: virtual public IMu2eG4Cut,
                     public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      // byRegion: the names are G4Regions, which hold their volumes' daughters too
      explicit VolumeCut(const fhicl::ParameterSet& pset, bool negate, const Mu2eG4ResourceLimits& lim,
                         bool byRegion = false);
      virtual void finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) override;
    private:
      std::vector<std::string> volnames_;
      bool negate_;
      bool byRegion_;

      // cached pointers to the physical volumes (or G4Regions) on the list
      typedef std::set<const void*> KillerVolumesCache;
      KillerVolumesCache killerVolumes_;

      bool cut_impl(const G4Track* trk);
    };

    VolumeCut::VolumeCut(const fhicl::ParameterSet& pset, bool negate, const Mu2eG4ResourceLimits& lim, bool byRegion)
      : IOHelper(pset, lim)
      , volnames_(pset.get<std::vector<std::string> >("pars"))
      , negate_(negate)
      , byRegion_(byRegion)
    {}

    void VolumeCut::finishConstruction(const CLHEP::Hep3Vector& mu2eOriginInWorld) {
      IOHelper::finishConstruction(mu2eOriginInWorld);
      for(const auto& vol: volnames_) {
        if(byRegion_) {
          const G4Region* r = G4RegionStore::GetInstance()->GetRegion(vol, false);
          if(r == nullptr) { throw cet::exception("CONFIG") << "Mu2eG4Cuts: no G4Region named " << vol << "\n"; }
          killerVolumes_.insert(r);
        } else {
          killerVolumes_.insert(getPhysicalVolumeOrThrow(vol));
        }
      }
    }

    bool VolumeCut::cut_impl(const G4Track* trk) {
      bool result = false;
      const auto vol = trk->GetVolume();
      // Volume is not defined when we are called from the stacking action.
      // This protection is important for the negated case.
      if(vol) {
        const void* key = byRegion_ ? static_cast<const void*>(vol->GetLogicalVolume()->GetRegion()) : vol;
        KillerVolumesCache::const_iterator p = killerVolumes_.find(key);
        result = ( p != killerVolumes_.end() );
        if(negate_) result = !result;
      }
      return result;
    }

    bool VolumeCut::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool VolumeCut::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //================================================================
    class ParticleIdCut: virtual public IMu2eG4Cut,
                         public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit ParticleIdCut(const fhicl::ParameterSet& pset, bool negate, const Mu2eG4ResourceLimits& lim);
    private:
      std::vector<int> pdgIds_;
      bool negate_;
      bool cut_impl(const G4Track* trk);
    };

    ParticleIdCut::ParticleIdCut(const fhicl::ParameterSet& pset, bool negate, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
      , pdgIds_(pset.get<std::vector<int> >("pars"))
      , negate_(negate)
    {
      std::sort(pdgIds_.begin(), pdgIds_.end());
    }

    bool ParticleIdCut::cut_impl(const G4Track* trk) {
      const int id(trk->GetDefinition()->GetPDGEncoding());
      bool found = std::binary_search(pdgIds_.begin(), pdgIds_.end(), id);
      return negate_ ?  !found : found;
    }

    bool ParticleIdCut::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool ParticleIdCut::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //================================================================
    template<class AcceptedCharge>
    class ParticleChargeCut: virtual public IMu2eG4Cut,
                             public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      ParticleChargeCut(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
        : IOHelper(pset, lim)
      {}

    private:
      GlobalConstantsHandle<ParticleDataList> pdt_;
      typedef std::map<int,bool> PIDCache;
      PIDCache cache_;
      bool cut_impl(const G4Track* trk);
      AcceptedCharge cut_;
    };

    template<class AcceptedCharge>
    bool ParticleChargeCut<AcceptedCharge>::cut_impl(const G4Track* trk) {
      const int pdgId(trk->GetDefinition()->GetPDGEncoding());
      const auto citer = cache_.find(pdgId);
      if(citer == cache_.end()) {
        auto info = pdt_->particle(pdgId);
        const double charge = info.charge();
        const bool result = cache_[pdgId] = cut_(charge);
        return result;
      }
      else {
        return citer->second;
      }
    }

    template<class AcceptedCharge>
    bool ParticleChargeCut<AcceptedCharge>::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    template<class AcceptedCharge>
    bool ParticleChargeCut<AcceptedCharge>::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //----------------------------------------------------------------
    struct AcceptCharged {
      bool operator()(double c) { return std::abs(c) > 0.1; }
    };

    struct AcceptNeutral {
      bool operator()(double c) { return !AcceptCharged()(c); }
    };

    //================================================================
    class KineticEnergy: virtual public IMu2eG4Cut,
                         public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit KineticEnergy(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    private:
      double cut_;
      bool cut_impl(const G4Track* trk);
    };

    KineticEnergy::KineticEnergy(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
      , cut_(pset.get<double>("cut"))
    {}

    bool KineticEnergy::cut_impl(const G4Track* trk) {
      return trk->GetKineticEnergy() < cut_;
    }

    bool KineticEnergy::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool KineticEnergy::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //================================================================
    class GlobalTime: virtual public IMu2eG4Cut,
                      public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit GlobalTime(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    private:
      double cut_;
      bool cut_impl(const G4Track* trk);
    };

    GlobalTime::GlobalTime(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
      , cut_(pset.get<double>("cut"))
    {}

    bool GlobalTime::cut_impl(const G4Track* trk) {
      return trk->GetGlobalTime() > cut_;
    }

    bool GlobalTime::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool GlobalTime::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //================================================================
    class PrimaryOnly: virtual public IMu2eG4Cut,
                       public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit PrimaryOnly(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    private:
      bool cut_impl(const G4Track* trk);
    };

    PrimaryOnly::PrimaryOnly(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
    {}

    bool PrimaryOnly::cut_impl(const G4Track* trk) {
      return (trk->GetParentID() != 0);
    }

    bool PrimaryOnly::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool PrimaryOnly::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //================================================================
    // True for a track made by one of the named Geant4 processes (creatorProcess), or by none of them
    // (notCreatorProcess). A primary has no creator process and matches no name. The names are Geant4's
    // (G4VProcess::GetProcessName, e.g. eIoni, eBrem, conv, compt, phot, annihil, muIoni).
    class CreatorProcessCut: virtual public IMu2eG4Cut,
                             public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit CreatorProcessCut(const fhicl::ParameterSet& pset, bool negate, const Mu2eG4ResourceLimits& lim);
    private:
      std::vector<std::string> names_;
      bool negate_;
      bool cut_impl(const G4Track* trk);
    };

    CreatorProcessCut::CreatorProcessCut(const fhicl::ParameterSet& pset, bool negate, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
      , names_(pset.get<std::vector<std::string> >("pars"))
      , negate_(negate)
    {
      if(names_.empty()) {
        throw cet::exception("CONFIG") << "Mu2eG4Cuts: creatorProcess needs at least one process name\n";
      }
    }

    bool CreatorProcessCut::cut_impl(const G4Track* trk) {
      const G4VProcess* proc = trk->GetCreatorProcess();
      const bool found = proc != nullptr &&
        std::find(names_.begin(), names_.end(), proc->GetProcessName()) != names_.end();
      return negate_ ? !found : found;
    }

    bool CreatorProcessCut::steppingActionCut(const G4Step *step) {
      const bool result = cut_impl(step->GetTrack());
      if(result && steppingOutput_) {
        addHit(step);
      }
      return result;
    }

    bool CreatorProcessCut::stackingActionCut(const G4Track *trk) {
      return cut_impl(trk);
    }

    //================================================================
    class Constant: virtual public IMu2eG4Cut,
                    public IOHelper
    {
    public:
      virtual bool steppingActionCut(const G4Step  *step);
      virtual bool stackingActionCut(const G4Track *trk);

      explicit Constant(bool val, const Mu2eG4ResourceLimits& lim);
      explicit Constant(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
    private:
      bool value_;
    };

    Constant::Constant(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim)
      : IOHelper(pset, lim)
      , value_{pset.get<bool>("value")}
    {}

    Constant::Constant(bool val, const Mu2eG4ResourceLimits& lim) : IOHelper(fhicl::ParameterSet(), lim), value_(val) {}

    bool Constant::steppingActionCut(const G4Step *step) {
      if(steppingOutput_) {
        addHit(step);
      }
      return value_;
    }

    bool Constant::stackingActionCut(const G4Track *) {
      return value_;
    }

    //================================================================
    // Selects new tracks by how they were created: particle type, creator process, creator model
    // (Geant4 >= 11) and, optionally, kinetic energy at creation within +-tolerance of one of a
    // list of line energies. Stacking cut only: at stacking the kinetic energy is still the
    // creation energy, so a Geant4 line is a delta function, and killing the track there also
    // removes everything it would have produced (Compton continuum etc.). Written to remove the
    // Geant4 muonic Al 2p-1s X-ray (G4EmCaptureCascade, ~334.7 keV instead of the real 346.8 keV)
    // and capture-made 27Mg from the STM beam samples.
    //
    //   pdgId     : particle type; exactly one of pdgId and pdgIds is required
    //   pdgIds    : several particle types (e.g. an ion in its ground and excited states)
    //   process   : creator process name, "" or absent = any (e.g. "muMinusCaptureAtRest")
    //   model     : creator model, "" or absent = any; compared with the part of the Geant4 creator
    //               model name after the last '_', as Mu2eG4TrackingAction does (e.g. "EMCascade")
    //   energies  : line energies (MeV); together with tolerance, or both absent for any energy
    //   tolerance : half width of the window around each energy (MeV)
    //   label     : name printed with the kill count at the end of the job (default "")
    // Any other key (e.g. a misspelled one) is a configuration error.
    class CreationLine : virtual public IMu2eG4Cut, public IOHelper {
    public:
      virtual bool steppingActionCut(const G4Step* step);
      virtual bool stackingActionCut(const G4Track* trk);

      explicit CreationLine(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim);
      virtual ~CreationLine();

    private:
      static std::vector<int> readPdgIds(const fhicl::ParameterSet& pset);
      static const fhicl::ParameterSet& checkKeys(const fhicl::ParameterSet& pset);

      std::string label_;
      std::vector<int> pdgIds_;
      std::string process_;
      std::string model_;
      std::vector<double> energies_; // empty: any energy
      double tolerance_;

      // stacking calls seen; 0 for the copy Mu2eG4 builds and drops at construction
      unsigned long nCalls_ = 0;
      unsigned long nKilled_ = 0;

      std::string creatorModel(const G4Track* trk) const;
      bool inWindow(double ekin) const;
    };

    // The psets of Mu2eG4 cuts are not validated by fhicl, so reject unknown keys here: a
    // misspelled selection key would otherwise silently mean "any"
    const fhicl::ParameterSet& CreationLine::checkKeys(const fhicl::ParameterSet& pset) {
      static const std::vector<std::string> allowed{
          "type",  "label",    "pdgId",     "pdgIds", "process",
          "model", "energies", "tolerance", "write",  "preSimulatedHits"};
      for (const auto& key : pset.get_names()) {
        if (std::find(allowed.begin(), allowed.end(), key) == allowed.end()) {
          throw cet::exception("CONFIG")
              << "CreationLine: unknown key '" << key << "' in " << pset.to_string() << "\n";
        }
      }
      return pset;
    }

    std::vector<int> CreationLine::readPdgIds(const fhicl::ParameterSet& pset) {
      const bool one = pset.has_key("pdgId"), many = pset.has_key("pdgIds");
      if (one == many) {
        throw cet::exception("CONFIG")
            << "CreationLine: need exactly one of pdgId, pdgIds in " << pset.to_string() << "\n";
      }
      std::vector<int> ids =
          one ? std::vector<int>(1, pset.get<int>("pdgId")) : pset.get<std::vector<int> >("pdgIds");
      if (ids.empty()) {
        throw cet::exception("CONFIG")
            << "CreationLine: empty pdgIds in " << pset.to_string() << "\n";
      }
      return ids;
    }

    CreationLine::CreationLine(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim) :
        IOHelper(checkKeys(pset), lim), label_(pset.get<std::string>("label", "")),
        pdgIds_(readPdgIds(pset)), process_(pset.get<std::string>("process", "")),
        model_(pset.get<std::string>("model", "")),
        energies_(pset.get<std::vector<double> >("energies", std::vector<double>())),
        tolerance_(pset.get<double>("tolerance", 0.)) {
      if (pset.has_key("energies") != pset.has_key("tolerance")) {
        throw cet::exception("CONFIG")
            << "CreationLine: energies and tolerance go together in " << pset.to_string() << "\n";
      }
      if (pset.has_key("energies") && (energies_.empty() || tolerance_ <= 0.)) {
        throw cet::exception("CONFIG") << "CreationLine: need non-empty energies, tolerance > 0 in "
                                       << pset.to_string() << "\n";
      }
#if G4VERSION <= 4100
      if (!model_.empty()) {
        throw cet::exception("CONFIG") << "CreationLine: model selection needs Geant4 >= 11\n";
      }
#endif
    }

    std::string CreationLine::creatorModel(const G4Track* trk) const {
#if G4VERSION > 4100
      const std::string name = trk->GetCreatorModelName();
      const size_t delPosition = name.find_last_of("_");
      return (delPosition == std::string::npos) ? name : name.substr(delPosition + 1);
#else
      return "";
#endif
    }

    bool CreationLine::inWindow(double ekin) const {
      if (energies_.empty())
        return true; // no energy selection
      for (const double e : energies_) {
        if (std::abs(ekin - e) <= tolerance_)
          return true;
      }
      return false;
    }

    // Steps are not creations: never cut here
    bool CreationLine::steppingActionCut(const G4Step*) { return false; }

    bool CreationLine::stackingActionCut(const G4Track* trk) {
      ++nCalls_;
      const int pdgId = trk->GetDefinition()->GetPDGEncoding();
      if (std::find(pdgIds_.begin(), pdgIds_.end(), pdgId) == pdgIds_.end())
        return false;
      if (!inWindow(trk->GetKineticEnergy()))
        return false;

      G4VProcess const* creator = trk->GetCreatorProcess();
      const std::string process =
          creator ? std::string(creator->GetProcessName()) : std::string("primary");
      if (!process_.empty() && process != process_)
        return false;
      if (!model_.empty() && creatorModel(trk) != model_)
        return false;

      ++nKilled_;
      return true;
    }

    CreationLine::~CreationLine() {
      if (nCalls_ == 0)
        return; // never used for tracking: nothing to report
      mf::LogPrint("Mu2eG4Cuts") << "Mu2eG4Cuts::CreationLine "
                                 << (label_.empty() ? "" : "[" + label_ + "] ") << "killed "
                                 << nKilled_ << " tracks\n";
    }

    //================================================================
  } // end namespace Mu2eG4Cuts

  //================================================================
  std::unique_ptr<IMu2eG4Cut> createMu2eG4Cuts(const fhicl::ParameterSet& pset, const Mu2eG4ResourceLimits& lim) {
    using namespace Mu2eG4Cuts;

    if(pset.is_empty()) return make_unique<Constant>(false, lim); // no cuts

    const string cuttype =  pset.get<string>("type");

    if(cuttype == "union") return make_unique<Union>(pset, lim);
    if(cuttype == "intersection") return make_unique<Intersection>(pset, lim);
    if(cuttype == "plane") return make_unique<Plane>(pset, lim);
    if(cuttype == "observerPlane") return make_unique<ObserverPlane>(pset, lim);

    if(cuttype == "inVolume") return make_unique<VolumeCut>(pset, false, lim);
    if(cuttype == "notInVolume") return make_unique<VolumeCut>(pset, true, lim);
    if(cuttype == "inRegion") return make_unique<VolumeCut>(pset, false, lim, true);
    if(cuttype == "notInRegion") return make_unique<VolumeCut>(pset, true, lim, true);

    if(cuttype == "pdgId") return make_unique<ParticleIdCut>(pset, false, lim);
    if(cuttype == "notPdgId") return make_unique<ParticleIdCut>(pset, true, lim);

    if(cuttype == "isNeutral") return make_unique<ParticleChargeCut<AcceptNeutral> >(pset, lim);
    if(cuttype == "isCharged") return make_unique<ParticleChargeCut<AcceptCharged> >(pset, lim);

    if(cuttype == "kineticEnergy") return make_unique<KineticEnergy>(pset, lim);
    if(cuttype == "globalTime") return make_unique<GlobalTime>(pset, lim);
    if(cuttype == "primary") return make_unique<PrimaryOnly>(pset, lim);

    if(cuttype == "creatorProcess") return make_unique<CreatorProcessCut>(pset, false, lim);
    if(cuttype == "notCreatorProcess") return make_unique<CreatorProcessCut>(pset, true, lim);

    if(cuttype == "constant") return make_unique<Constant>(pset, lim);

    if(cuttype == "creationLine") return make_unique<CreationLine>(pset, lim);

    throw cet::exception("CONFIG")<< "mu2e::createMu2eG4Cuts(): can not parse pset = "<<pset.to_string()<<"\n";
  }

} // end namespace mu2e
