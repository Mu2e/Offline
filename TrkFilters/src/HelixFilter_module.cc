//
//  Filter for selecting good helices (pat. rec. output): this is part of the track trigger
//  Original author: Dave Brown (LBNL) 3/1/2017
//
// framework
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "fhiclcpp/types/OptionalSequence.h"
#include "fhiclcpp/types/Sequence.h"
#include "art/Framework/Core/EDFilter.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "Offline/RecoDataProducts/inc/TriggerInfo.hh"
#include "fhiclcpp/ParameterSet.h"
#include "Offline/BFieldGeom/inc/BFieldManager.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/TrackerConditions/inc/TrackerStatus.hh"
// data
#include "Offline/RecoDataProducts/inc/HelixSeed.hh"
#include "Offline/DataProducts/inc/Helicity.hh"
// mu2e
#include "Offline/Mu2eUtilities/inc/HelixTool.hh"
// helper function
#include "Offline/GeneralUtilities/inc/PhiPrescalingParams.hh"
#include "Offline/GeneralUtilities/inc/ParameterSetHelpers.hh"
#include "CLHEP/Units/PhysicalConstants.h"

using namespace CLHEP;
// c++
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
#include "Offline/RecoDataProducts/inc/CaloCluster.hh"
#include "Offline/TrkPatRec/inc/HelixSeedConsistency.hh"
#include "Offline/TrkPatRec/inc/StrawHelixQuality.hh"
#include <optional>
#include <cmath>
#include <string>
#include <vector>
#include <iostream>
#include <limits>
#include <memory>

namespace mu2e
{
  class HelixFilter : public art::EDFilter
  {
  public:
    struct StrawCutsConfig {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<unsigned> minCoreHits{Name("minCoreHits"),
          Comment("Minimum number of straws within the core chi2 cut")};
      fhicl::Atom<double> maxCoreChi2{Name("maxCoreChi2"),
          Comment("Maximum individual straw chi2 for a core hit")};
      fhicl::Atom<double> coreChi2Tolerance{Name("coreChi2Tolerance"),
          Comment("Absolute tolerance at the core chi2 boundary")};
      fhicl::Atom<double> maxReducedChi2{Name("maxReducedChi2"),
          Comment("Maximum reduced chi2 over the straws on the seed")};
      fhicl::Atom<unsigned> minHitsWithoutCalo{Name("minHitsWithoutCalo"),
          Comment("Seeds with fewer hits require a matching calorimeter cluster")};
      fhicl::Atom<double> caloSigma{Name("caloSigma"),
          Comment("Transverse calorimeter position uncertainty (mm)")};
      fhicl::Atom<double> maxCaloChi2{Name("maxCaloChi2"),
          Comment("Maximum spatial chi2 for the calorimeter match")};
      fhicl::Atom<double> maxTimingDeltaQ{Name("maxTimingDeltaQ"),
          Comment("Maximum flight-time fit cost above the free-slope fit (negative disables)")};
    };

    struct StrawCuts {
      explicit StrawCuts(const StrawCutsConfig& config) :
          minCoreHits(config.minCoreHits()),
          maxCoreChi2(config.maxCoreChi2()),
          coreChi2Tolerance(config.coreChi2Tolerance()),
          maxReducedChi2(config.maxReducedChi2()),
          minHitsWithoutCalo(config.minHitsWithoutCalo()),
          caloSigma(config.caloSigma()),
          maxCaloChi2(config.maxCaloChi2()),
          maxTimingDeltaQ(config.maxTimingDeltaQ()) {
        if (!std::isfinite(coreChi2Tolerance) || coreChi2Tolerance < 0)
          throw cet::exception("BADCONFIG") << "Invalid strawCuts.coreChi2Tolerance";
      }

      bool passesStrawFit(HelixSeed const& seed) const {
        auto const& hel = seed.helix();
        if (!std::isfinite(hel.lambda()) || hel.lambda() == 0 || hel.radius() <= 0)
          return false;
        auto const quality = strawHelixQuality(seed, maxCoreChi2 + coreChi2Tolerance);
        return quality && quality->coreHits >= minCoreHits &&
               quality->reducedChi2 <= maxReducedChi2;
      }

      // Short seeds need a calorimeter cluster near the extrapolated helix.
      bool passesCaloMatch(HelixSeed const& seed) const {
        if (minHitsWithoutCalo == 0)
          return true;
        unsigned n = 0;
        for (auto const& h : seed.hits()) {
          if (!h.flag().hasAnyProperty(StrawHitFlag::outlier))
            ++n;
        }
        if (n >= minHitsWithoutCalo)
          return true;
        if (seed.timeCluster().isNull() || !seed.timeCluster().isAvailable())
          return false;
        auto const cc = seed.caloCluster();
        if (cc.isNull() || !cc.isAvailable())
          return false;
        GeomHandle<Calorimeter> calo;
        auto const p = calo->mu2eToTracker(calo->diskToMu2e(cc->diskID(), cc->cog3Vector()));
        const double offset = .5 * (calo->G4Info().get<double>("diskCaseZLength") +
                                    calo->G4Info().get<double>("BPPipeZOffset") +
                                    calo->G4Info().get<double>("BPHoleZLength") +
                                    calo->G4Info().get<double>("FEEZLength"));
        auto const& h = seed.helix();
        const double q =
            calorimeterSpatialQ(h.centerx(), h.centery(), h.radius(), h.lambda(), h.fz0(),
                                          p.x(), p.y(), p.z() - offset, caloSigma);
        return std::isfinite(q) && q <= maxCaloChi2;
      }

      // Compare the measured hit times with the flight time predicted by the helix.
      bool passesHitTiming(HelixSeed const& seed) const {
        if (maxTimingDeltaQ < 0.)
          return true;
        std::vector<TimedZMeasurement> rows;
        rows.reserve(seed.hits().size());
        for (auto const& h : seed.hits()) {
          if (h.flag().hasAnyProperty(StrawHitFlag::outlier))
            continue;
          auto const u = h.uDir(), v = h.vDir(), w = h.wDir();
          const double zz =
              h.uVar() * u.z() * u.z() + h.vVar() * v.z() * v.z() + h.wVar() * w.z() * w.z();
          rows.push_back({h.pos().z(), h.correctedTime(), h.timeVar(), zz});
        }
        auto const result =
            physicalTimingDeltaQ(rows, seed.helix().radius(), seed.helix().lambda());
        return result.valid && result.deltaQ <= maxTimingDeltaQ;
      }

      unsigned minCoreHits;
      double maxCoreChi2;
      double coreChi2Tolerance;
      double maxReducedChi2;
      unsigned minHitsWithoutCalo;
      double caloSigma;
      double maxCaloChi2;
      double maxTimingDeltaQ;
    };

    struct HelixCutsConfig{
      using Name    = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::OptionalTable<StrawCutsConfig> strawCuts { Name("strawCuts"),
        Comment("Use individual straw residuals in place of maxChi2XY and maxChi2PhiZ") };
      fhicl::Atom<bool>                       configured           {     Name("configured"),              Comment("configured") };
      fhicl::OptionalAtom<bool>               requireCaloCluster   {     Name("requireCaloCluster"),      Comment("requireCaloCluster") };
      fhicl::OptionalAtom<bool>               doHelicityCheck      {     Name("doHelicityCheck"),         Comment("doHelicityCheck") };
      fhicl::OptionalAtom<int>                minNStrawHits        {     Name("minNStrawHits"),           Comment("minNStrawHits  ") };
      fhicl::OptionalAtom<double>             minHitRatio          {     Name("minHitRatio"),             Comment("minHitRatio    ") };
      fhicl::OptionalAtom<double>             minMomentum          {     Name("minMomentum"),             Comment("minMomentum    ") };
      fhicl::OptionalAtom<double>             maxMomentum          {     Name("maxMomentum"),             Comment("maxMomentum    ") };
      fhicl::OptionalAtom<double>             minPt                {     Name("minPt"),                   Comment("minPt          ") };
      fhicl::OptionalAtom<double>             maxChi2XY            {     Name("maxChi2XY"),               Comment("maxChi2XY      ") };
      fhicl::OptionalAtom<double>             maxChi2PhiZ          {     Name("maxChi2PhiZ"),             Comment("maxChi2PhiZ    ") };
      fhicl::OptionalAtom<double>             maxD0                {     Name("maxD0"),                   Comment("maxD0          ") };
      fhicl::OptionalAtom<double>             minD0                {     Name("minD0"),                   Comment("minD0          ") };
      fhicl::OptionalAtom<double>             maxAbsLambda         {     Name("maxAbsLambda"),            Comment("maxAbsLambda   ") };
      fhicl::OptionalAtom<double>             minAbsLambda         {     Name("minAbsLambda"),            Comment("minAbsLambda   ") };
      fhicl::OptionalAtom<double>             maxNLoops            {     Name("maxNLoops"),               Comment("maxNLoops      ") };
      fhicl::OptionalAtom<double>             minNLoops            {     Name("minNLoops"),               Comment("minNLoops      ") };
      fhicl::OptionalAtom<double>             minEDepAvg           {     Name("minEDepAvg"),              Comment("Minimum mean straw hit energy deposit (MeV)")};
      fhicl::OptionalAtom<double>             maxEDepAvg           {     Name("maxEDepAvg"),              Comment("Maximum mean straw hit energy deposit (MeV)")};
      fhicl::OptionalAtom<double>             minMass              {     Name("minMass"),                 Comment("Minimum mass (MeV) from the momentum and the helix t vs z slope")};
      fhicl::OptionalAtom<double>             maxMass              {     Name("maxMass"),                 Comment("Maximum mass (MeV) from the momentum and the helix t vs z slope")};
      fhicl::OptionalAtom<double>             slopeSigMin          {     Name("slopeSigMin"),             Comment("Minimum helix seed slope significance selection")};
      fhicl::OptionalAtom<double>             slopeSigMax          {     Name("slopeSigMax"),             Comment("Maximum helix seed slope significance selection")};
      fhicl::Sequence<std::string>            helixFitFlag         {     Name("helixFitFlag"),            Comment("helixFitFlag   "), std::vector<std::string>{"HelixOK"} };
      fhicl::OptionalAtom<bool>               prescaleUsingD0Phi   {     Name("prescaleUsingD0Phi"),      Comment("prescaleUsingD0Phi") };
      fhicl::Table<PhiPrescalingParams::Config>             prescalerPar{     Name("prescalerPar"),      Comment("prescalerPar") };
    };

    struct HelixCutsTool {
      HelixCutsTool(int helicity, const HelixCutsConfig& config):
        _configured  (config.configured()),
        _goodh       (config.helixFitFlag()){
        if (auto cuts = config.strawCuts()) {
          if (config.maxChi2XY() || config.maxChi2PhiZ())
            throw cet::exception("BADCONFIG") << "Use either strawCuts or maxChi2XY/maxChi2PhiZ";
          _strawCuts.emplace(*cuts);
        }
        if (_configured){
          config.requireCaloCluster(_hascc);
          config.doHelicityCheck(_doHelicityCheck);
          _hel               = helicity;
          config.minNStrawHits(_minnstrawhits);
          config.minHitRatio(_minHitRatio);
          config.minMomentum(_minmom     );
          config.maxMomentum(_maxmom     );
          config.minPt(_minpT);
          config.maxChi2XY(_maxchi2XY);
          config.maxChi2PhiZ(_maxchi2PhiZ);
          config.maxD0(_maxd0);
          config.minD0(_mind0);
          config.maxAbsLambda(_maxlambda);
          config.minAbsLambda(_minlambda);
          config.maxNLoops(_maxnloops);
          config.minNLoops(_minnloops);
          config.minEDepAvg(_minedep);
          config.maxEDepAvg(_maxedep);
          _useMinMass = config.minMass(_minmass);
          _useMaxMass = config.maxMass(_maxmass);
          _useSlopeSigMin = config.slopeSigMin(_slopeSigMin);
          _useSlopeSigMax = config.slopeSigMax(_slopeSigMax);
        }

        bool val;
        if (config.prescaleUsingD0Phi(val)) {
          _prescaleUsingD0Phi = val;
          if (_prescaleUsingD0Phi){
            _prescalerPar    = PhiPrescalingParams(config.prescalerPar());
          }
        }else {
          _prescaleUsingD0Phi = false;
        }
      };

      HelixCutsTool():_configured(false){};

      void setTrackerGeomHandle(const Tracker* TrackerGeom) { _myTracker = TrackerGeom; }
      // straws without signal are not counted as expected hits in the hit ratio; nullptr: all straws live
      void setTrackerStatus(const TrackerStatus* Status) { _trackerStatus = Status; }

      int   evalIPAPresc(const float &phi0){
        int val= (_prescalerPar._amplitude - (_prescalerPar._amplitude-1)*sin(_prescalerPar._frequency*phi0 + _prescalerPar._phase));
        return val;
      }

      bool checkHelix(const HelixSeed&Helix, int NEvt, int Debug){
        if (!_configured) return true;

        //check the helicity
        if (_doHelicityCheck && !(Helix.helix().helicity() == Helicity(_hel)))  return false;
        constexpr float mm2MeV = RobustHelix::nominalMeVPerMm;
        HelixTool::StrawNoSignal noSignal;
        if (_trackerStatus) {
          noSignal = [status = _trackerStatus](StrawId const& sid) { return status->noSignal(sid) || status->suppress(sid); };
        }
        HelixTool helTool(&Helix, _myTracker, noSignal);
        // compute the helix momentum.  Note this is in units of mm!!!
        float hmom       = Helix.helix().momentum()*mm2MeV;
        int   nstrawhits = helTool.nstrawhits();
        float hpT        = Helix.helix().radius()*mm2MeV;
        float chi2XY     = Helix.helix().chi2dXY();
        float chi2PhiZ   = Helix.helix().chi2dZPhi();
        float d0         = Helix.helix().rcent() - Helix.helix().radius();
        float lambda     = std::fabs(Helix.helix().lambda());
        float nLoops     = helTool.nLoops();
        const float slope          = Helix.recoDir().slope();
        const float slopeErr       = std::fabs(Helix.recoDir().slopeErr());
        const float slopeSignedSig = (slopeErr > 0.f) ? slope/slopeErr : 0.f; //signifance from 0 signed by the slope direction
        const float edep           = Helix.hits().eDepAvg(); // straw hit weighted, as AgnosticHelixFinder maxEDepAvg
        // mass from the momentum and the velocity along z from the t vs z slope (ns/mm), using only hit times:
        // m^2 = (pz/beta_z)^2 - p^2, beta_z = 1/(|dt/dz| c). Negative if unphysical (no slope or beta > 1)
        const float pz             = lambda*mm2MeV;
        const float m2             = std::pow(pz*std::fabs(slope)*CLHEP::c_light, 2) - hmom*hmom;
        const float mass           = (m2 > 0.f) ? std::sqrt(m2) : -1.f;

        if(Debug > 2){
          std::cout << "[HelixFilter] : status = " << Helix.status() << " nhits = " << nstrawhits << " mom = " << hmom << std::endl
                    << "[HelixFilter] : chi2XY = " << chi2XY << " chi2ZPHI = " << chi2PhiZ << " d0 = " << d0 << " lambda = "<< lambda
                    << " p = " << hmom << " pT = " << hpT
                    << " nLoops = " << nLoops << " hRatio = "<< helTool.hitRatio() << " slopeSignedSig = " << slopeSignedSig
                    << " eDepAvg = " << edep << " mass = " << mass << std::endl;
        }
        if( Helix.status().hasAllProperties(_goodh)      &&
            (!_hascc || Helix.caloCluster().isNonnull()) &&
            nstrawhits >= _minnstrawhits &&
            hpT        >= _minpT         &&
            (_strawCuts ? (_strawCuts->passesStrawFit(Helix) && _strawCuts->passesHitTiming(Helix) &&
                           _strawCuts->passesCaloMatch(Helix))
                        : (chi2XY <= _maxchi2XY && chi2PhiZ <= _maxchi2PhiZ)) &&
            d0         <= _maxd0         &&
            d0         >= _mind0         &&
            lambda     <= _maxlambda     &&
            lambda     >= _minlambda     &&
            nLoops     <= _maxnloops     &&
            nLoops     >= _minnloops     &&
            hmom       >= _minmom        &&
            hmom       <= _maxmom        &&
            edep       >= _minedep       &&
            edep       <= _maxedep       &&
            (!_useMinMass || (mass > 0.f && mass >= _minmass)) &&
            (!_useMaxMass || mass <= _maxmass) &&
            (!_useSlopeSigMin || slopeSignedSig > _slopeSigMin) &&
            (!_useSlopeSigMax || slopeSignedSig < _slopeSigMax) &&
            (_minHitRatio <= 0. || helTool.hitRatio() >= _minHitRatio) ) { // hit ratio last: it is the most expensive
          //now check if we want to prescake or not
          if (_prescaleUsingD0Phi) {
            float phiAtD0   = Helix.helix().fcent();
            int   prescaler = evalIPAPresc(phiAtD0);
            if (NEvt % prescaler != 0) return false;
          }
          return true;
        }
        return false;
      }
      // Every threshold below is filled through fhicl::OptionalAtom::operator()(T&),
      // which leaves its target untouched when the key is absent.  The initializers
      // are therefore the values used when a key is not configured, and each one is
      // chosen so that the corresponding comparison in checkHelix() is a no-op.
      bool          _configured;
      bool          _hascc           = false; // Calo Cluster
      bool          _doHelicityCheck = false;
      int           _hel             = 0;
      int           _minnstrawhits   = 0;
      double        _minHitRatio     = 0.;
      double        _minmom          = 0.;
      double        _maxmom          = std::numeric_limits<double>::max();
      double        _minpT           = 0.;
      double        _maxchi2XY       = std::numeric_limits<double>::max();
      double        _maxchi2PhiZ     = std::numeric_limits<double>::max();
      double        _maxd0           = std::numeric_limits<double>::max();
      double        _mind0           = std::numeric_limits<double>::lowest();
      double        _maxlambda       = std::numeric_limits<double>::max();
      double        _minlambda       = 0.;  // the cut is applied to |lambda|
      double        _maxnloops       = std::numeric_limits<double>::max();
      double        _minnloops       = 0.;
      double        _minedep         = std::numeric_limits<double>::lowest();
      double        _maxedep         = std::numeric_limits<double>::max();
      bool          _useMinMass      = false; // unphysical masses fail only if a minimum mass cut is set
      bool          _useMaxMass      = false;
      double        _minmass         = 0.;
      double        _maxmass         = std::numeric_limits<double>::max();
      bool          _useSlopeSigMin  = false;
      double        _slopeSigMin     = 0.;
      bool          _useSlopeSigMax  = false;
      double        _slopeSigMax     = 0.;
      std::optional<StrawCuts> _strawCuts;
      TrkFitFlag    _goodh; // helix fit flag
      bool          _prescaleUsingD0Phi = false;
      PhiPrescalingParams     _prescalerPar;
      const Tracker*_myTracker     = nullptr;
      const TrackerStatus* _trackerStatus = nullptr;
    };

    struct Config{
      using Name    = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag>      helixSeedCollection  { Name("helixSeedCollection"),     Comment("helixSeedCollection") };
      fhicl::Table<HelixCutsConfig>   posHelicitySelection { Name("posHelicitySelection"),    Comment("cuts for the helices with positive helicity (like the conversion electron)")};
      fhicl::Table<HelixCutsConfig>   negHelicitySelection { Name("negHelicitySelection"),    Comment("cuts for the helices with negative helicity (like the conversion positron)")};
      fhicl::Atom<int>                debugLevel           { Name("debugLevel"),              Comment("debugLevel")     , 0 };
      fhicl::Atom<bool>               noFilter             { Name("noFilter"),                Comment("don't apply the filter decision"), false};
      fhicl::Atom<unsigned>           minNHelices          { Name("minNHelices"),             Comment("minimum number of helices passing the cuts"), 1};
      fhicl::Atom<float>              maxDt0               { Name("maxDt0"),                  Comment("maximum difference in time between helices"), -1};
      fhicl::Atom<bool>               useTrackerStatus     { Name("useTrackerStatus"),        Comment("don't count straws without signal (TrackerStatus) as expected hits in the hit ratio")};
    };


    using Parameters = art::EDFilter::Table<Config>;

    explicit HelixFilter(const Parameters& conf);
    virtual bool filter(art::Event& event) override;
    virtual void beginJob();
    virtual bool beginRun(art::Run&   run   );
    virtual bool endRun( art::Run& run ) override;

  private:
    art::InputTag _hsTag;
    HelixCutsTool _posHelCuts;
    HelixCutsTool _negHelCuts;
    double        _bz0;
    const Tracker* _tracker;
    std::string   _trigPath;
    int           _debug;
    // counters
    unsigned      _nevt, _npass;
    bool          _noFilter;
    unsigned      _minNHelices;
    float         _maxDt0;
    bool          _useTrackerStatus;
    ProditionsHandle<TrackerStatus> _trackerStatus_h;

    bool  checkHelixFromHelicity(const HelixSeed&helix);
  };

  HelixFilter::HelixFilter(const Parameters& config):
    art::EDFilter{config},
    _hsTag             (config().helixSeedCollection()),
    _posHelCuts        ( 1, config().posHelicitySelection()),
    _negHelCuts        (-1, config().negHelicitySelection()),
    _debug             (config().debugLevel()),
    _nevt(0),
    _npass(0),
    _noFilter          (config().noFilter()),
    _minNHelices       (config().minNHelices()),
    _maxDt0            (config().maxDt0()),
    _useTrackerStatus  (config().useTrackerStatus())
    {
      produces<TriggerInfo>();
      if(_minNHelices < 2 && _maxDt0 >= 0.) throw cet::exception("BADCONFIG") << "Requested a timing difference cut of " << _maxDt0 << " ns between helices but only " << _minNHelices << " helices required";
    }

  void HelixFilter::beginJob() {
    if ( (!_posHelCuts._configured) && (!_negHelCuts._configured)) {
      std::cout << moduleDescription().moduleLabel() << " NO HELIX CUT HAS BEEN SET. IF THAT'S NOT THE DESIRED BEHAVIOUR REVIEW YOUR CONFIGURATION!" << std::endl;
    }
    if ( (!_posHelCuts._configured)){
      std::cout << moduleDescription().moduleLabel() << " NO HELIX CUT HAS BEEN SET FOR THE HELICES WITH POSITIVE HELICITY. IF THAT'S NOT THE DESIRED BEHAVIOUR REVIEW YOUR CONFIGURATION!" << std::endl;
    }
    if ( (!_negHelCuts._configured)){
      std::cout << moduleDescription().moduleLabel() << " NO HELIX CUT HAS BEEN SET FOR THE HELICES WITH NEGATIVE HELICITY. IF THAT'S NOT THE DESIRED BEHAVIOUR REVIEW YOUR CONFIGURATION!" << std::endl;
    }
  }

  bool HelixFilter::beginRun(art::Run & run){
    // get bfield
    GeomHandle<BFieldManager> bfmgr;
    GeomHandle<DetectorSystem> det;
    Hep3Vector vpoint_mu2e = det->toMu2e(Hep3Vector(0.0,0.0,0.0));
    _bz0 = bfmgr->getBField(vpoint_mu2e).z();

    mu2e::GeomHandle<mu2e::Tracker> th;
    _tracker = th.get();
    _posHelCuts.setTrackerGeomHandle(_tracker);
    _negHelCuts.setTrackerGeomHandle(_tracker);

    return true;
  }

  bool  HelixFilter::checkHelixFromHelicity(const HelixSeed&Helix){

    if (Helix.helix().helicity() == Helicity(_posHelCuts._hel)){
      return  _posHelCuts.checkHelix(Helix, _nevt, _debug);
    } else if (Helix.helix().helicity() == Helicity(_negHelCuts._hel)){
      return  _negHelCuts.checkHelix(Helix, _nevt, _debug);
    } else {
      return false;
    }
  }

  bool HelixFilter::filter(art::Event& evt){
    // create output
    std::unique_ptr<TriggerInfo> triginfo(new TriggerInfo);
    ++_nevt;
    if (_useTrackerStatus) {
      const TrackerStatus& trackerStatus = _trackerStatus_h.get(evt.id());
      _posHelCuts.setTrackerStatus(&trackerStatus);
      _negHelCuts.setTrackerStatus(&trackerStatus);
    }
    // find the collection
    auto hsH = evt.getValidHandle<HelixSeedCollection>(_hsTag);
    const HelixSeedCollection* hscol = hsH.product();

    if(_debug > 1){
      std::cout << moduleDescription().moduleLabel() << " Input from: " << _hsTag << " NHelices = "<< hscol->size() << std::endl;
    }
    // loop over the collection: if any pass the selection, pass this event
    unsigned nGoodHelices(0);
    for(auto ihs = hscol->begin();ihs != hscol->end(); ++ihs) {
      auto const& hs = *ihs;

      if( checkHelixFromHelicity(hs) ) {
        ++_npass;
        ++nGoodHelices;
        // Fill the trigger info object
        // associate to the helix which triggers.  Note there may be other helices which also pass the filter
        // but filtering is by event!
        size_t index = std::distance(hscol->begin(),ihs);
        triginfo->_helixes.push_back(art::Ptr<HelixSeed>(hsH,index));

        if(_debug > 1){
          std::cout << moduleDescription().moduleLabel() << " passed event " << evt.id() << std::endl;
        }
      }
    }

    bool dt_range = false;
    if (_maxDt0 < 0){
      dt_range = true;
    }
    else{
      for(auto ihs = hscol->begin();ihs != hscol->end(); ++ihs) {
        auto const&  hel0 = ihs;
        float  hel0_t0 =  hel0->t0()._t0;

        for(auto jhs = std::next(ihs); jhs != hscol->end(); ++jhs) {
          auto const&  hel1 =  jhs;
          float hel1_t0 = hel1->t0()._t0;
          float dt      = hel1_t0 - hel0_t0;
          if (dt < _maxDt0 && dt > -_maxDt0) {
            dt_range = true;
            break;
          }
        }
        if (dt_range) {
          break; // Break out of the outer loop
        }
      }
    }


    evt.put(std::move(triginfo));


    if(!_noFilter) {return (nGoodHelices >= _minNHelices) && dt_range;}
    else {return true;} //filtering is turned off

  }


  bool HelixFilter::endRun( art::Run& run ) {
    if(_debug > 0 && _nevt > 0){      std::cout << moduleDescription().moduleLabel() << " passed " <<  _npass << " events out of " << _nevt << " for a ratio of " << float(_npass)/float(_nevt) << std::endl;
    }
    return true;
  }

}
using mu2e::HelixFilter;
DEFINE_ART_MODULE(HelixFilter)
