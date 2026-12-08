//
// A module to create CRV waveforms from CRV SiPMCharges
//
//
// Original Author: Ralf Ehrlich

#include "Offline/CRVResponse/inc/MakeCrvWaveforms.hh"
#include "Offline/CosmicRayShieldGeom/inc/CosmicRayShield.hh"
#include "Offline/CRVConditions/inc/CRVCalib.hh"
#include "Offline/CRVConditions/inc/CRVDigitizationPeriod.hh"
#include "Offline/CRVConditions/inc/CRVOrdinal.hh"
#include "Offline/DAQConditions/inc/EventTiming.hh"
#include "Offline/DataProducts/inc/CRSScintillatorBarIndex.hh"
#include "Offline/DataProducts/inc/CRVId.hh"
#include "Offline/DataProducts/inc/EventWindowMarker.hh"

#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include "Offline/MCDataProducts/inc/CrvSiPMCharges.hh"
#include "Offline/MCDataProducts/inc/CrvDigiMC.hh"
#include "Offline/MCDataProducts/inc/ProtonBunchTimeMC.hh"
#include "Offline/SeedService/inc/SeedService.hh"

#include "canvas/Persistency/Common/Ptr.h"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "fhiclcpp/ParameterSet.h"
#include "CLHEP/Units/GlobalSystemOfUnits.h"
#include "CLHEP/Random/Randomize.h"

#include <string>

#include <TMath.h>

namespace mu2e
{
  class CrvWaveformsGenerator : public art::EDProducer
  {

    public:
    using Name=fhicl::Name;
    using Comment=fhicl::Comment;
    struct Config
    {
      fhicl::Atom<std::string> crvSiPMChargesModuleLabel{Name("crvSiPMChargesModuleLabel")};
      fhicl::Atom<std::string> singlePEWaveformFileName{Name("singlePEWaveformFileName")};
      fhicl::Atom<double> digitizationStart{Name("digitizationStart"), Comment("start of digitization after DAQ event window start")}; //200ns (400ns...425ns after POT)
      fhicl::Atom<double> digitizationEnd{Name("digitizationEnd"), Comment("end of digitization after DAQ event window start")}; //1500ns (1700ns...1725ns after POT)
      fhicl::Atom<art::InputTag> eventWindowMarkerTag{Name("eventWindowMarkerTag"), Comment("EventWindowMarker producer"),"EWMProducer" };
      fhicl::Atom<art::InputTag> protonBunchTimeMCTag{Name("protonBunchTimeMCTag"), Comment("ProtonBunchTimeMC producer"),"EWMProducer" };
      fhicl::Atom<double> minVoltage{Name("minVoltage")};                       //0.031V (corresponds to 5.5PE)
      fhicl::Atom<double> noise{Name("noise")};                                 //4.0e-4V
      fhicl::Atom<bool>   useTimeOffsetDB{Name("useTimeOffsetDB")};             //false, will be applied at reco
      fhicl::Atom<double> timeOffsetScale{Name("timeOffsetScale")};             //1.0ns (scale factor applied to the database values)
      fhicl::Atom<double> singlePEWaveformEndTime{Name("singlePEWaveformEndTime")};        //4000ns due to the long undershoot
      fhicl::Atom<double> singlePEWaveformPrecision{Name("singlePEWaveformPrecision")};    //0.5 ns
      fhicl::Atom<double> singlePEWaveformStretchFactor{Name("singlePEWaveformStretchFactor")}; //0.983
      fhicl::Atom<double> singlePEWaveformScaleFactor{Name("singlePEWaveformScaleFactor")};     //1.139
      fhicl::Atom<double> singlePEReferenceCharge{Name("singlePEReferenceCharge")}; //2.652e-13 C (the charge which was used to generate the above 1PE waveform)

      fhicl::Atom<int> numberSamplesZS{Name("numberSamplesZS")}; //12
      fhicl::Atom<int> numberSamplesNZS{Name("numberSamplesNZS")}; //134
      fhicl::Atom<bool> simulateNZS{Name("simulateNZS")}; //false
      fhicl::Atom<int> prescalingFactorNZS{Name("prescalingFactorNZS")}; //10
    };
    using Parameters = art::EDProducer::Table<Config>;
    explicit CrvWaveformsGenerator(const Parameters& conf);
    void produce(art::Event& e) override;
    void beginRun(art::Run &run) override;

    private:
    std::string _crvSiPMChargesModuleLabel;
    std::string _singlePEWaveformFileName;
    art::InputTag _eventWindowMarkerTag;
    art::InputTag _protonBunchTimeMCTag;

    boost::shared_ptr<mu2eCrv::MakeCrvWaveforms> _makeCrvWaveforms;

    double                              _digitizationStart;
    double                              _digitizationEnd;
    double                              _minVoltage;
    double                              _noise;
    bool                                _useTimeOffsetDB;
    double                              _timeOffsetScale;
    double                              _singlePEWaveformEndTime;

    int                                 _numberSamplesZS;
    int                                 _numberSamplesNZS;
    bool                                _simulateNZS;
    int                                 _prescalingFactorNZS;

    CLHEP::HepRandomEngine&             _engine;
    CLHEP::RandFlat                     _randFlat;
    CLHEP::RandGaussQ                   _randGaussQ;

    ProditionsHandle<CRVCalib>         _calib;
    ProditionsHandle<CRVOrdinal>       _crvChannelMap;
    std::vector<double> _digitizationPointShiftFEBs;

    static constexpr int nDigiPeriods = 4; //number of digitization periods to check for charges

    typedef std::vector<std::pair<double,double> > ChargeCluster;  //first: time, second: charge
                                                                   //this structure is required by the MakeCrvWaveforms class,
                                                                   //which cannot be modified, since it is used in other projects.

    void FindChargeClusters(const std::vector<CrvSiPMCharges::SingleCharge> &singleCharges,
                            std::vector<ChargeCluster> &chargeClusters, double timeOffset);
    size_t MaxChargesWithinTimeWindow(const ChargeCluster &chargeCluster, double timeWindow);
    bool SingleWaveformStart(std::vector<double> &fullWaveform, size_t i);
  };

  CrvWaveformsGenerator::CrvWaveformsGenerator(const Parameters& conf) :
    art::EDProducer{conf},
    _crvSiPMChargesModuleLabel(conf().crvSiPMChargesModuleLabel()),
    _singlePEWaveformFileName(conf().singlePEWaveformFileName()),
    _eventWindowMarkerTag(conf().eventWindowMarkerTag()),
    _protonBunchTimeMCTag(conf().protonBunchTimeMCTag()),
    _digitizationStart(conf().digitizationStart()),
    _digitizationEnd(conf().digitizationEnd()),
    _minVoltage(conf().minVoltage()),
    _noise(conf().noise()),
    _useTimeOffsetDB(conf().useTimeOffsetDB()),
    _timeOffsetScale(conf().timeOffsetScale()),
    _singlePEWaveformEndTime(conf().singlePEWaveformEndTime()),
    _numberSamplesZS(conf().numberSamplesZS()),
    _numberSamplesNZS(conf().numberSamplesNZS()),
    _simulateNZS(conf().simulateNZS()),
    _prescalingFactorNZS(conf().prescalingFactorNZS()),
    _engine{createEngine(art::ServiceHandle<SeedService>()->getSeed())},
    _randFlat{_engine},
    _randGaussQ{_engine}
  {
    double singlePEWaveformPrecision(conf().singlePEWaveformPrecision());
    double singlePEWaveformStretchFactor(conf().singlePEWaveformStretchFactor());
    double singlePEWaveformScaleFactor(conf().singlePEWaveformScaleFactor());
    double singlePEReferenceCharge(conf().singlePEReferenceCharge());
    ConfigFileLookupPolicy configFile;
    _singlePEWaveformFileName = configFile(_singlePEWaveformFileName);
    _makeCrvWaveforms = boost::shared_ptr<mu2eCrv::MakeCrvWaveforms>(new mu2eCrv::MakeCrvWaveforms());
    _makeCrvWaveforms->LoadSinglePEWaveform(_singlePEWaveformFileName, singlePEWaveformPrecision, singlePEWaveformStretchFactor,
                                            singlePEWaveformScaleFactor,_singlePEWaveformEndTime, singlePEReferenceCharge);
    produces<CrvDigiMCCollection>();
    if(_simulateNZS) produces<CrvDigiMCCollection>("NZS");
  }

  void CrvWaveformsGenerator::beginRun(art::Run &run)
  {
  }

  void CrvWaveformsGenerator::produce(art::Event& event)
  {
    art::Handle<EventWindowMarker> eventWindowMarker;
    event.getByLabel(_eventWindowMarkerTag,eventWindowMarker);
    EventWindowMarker::SpillType spillType = eventWindowMarker->spillType();
    double eventWindowLength = eventWindowMarker->eventLength(); //onspill: 1675ns/1700ns, offspill: 100000ns

    //offspill
    double eventWindowStart=0;
    double digitizationStart=0;
    double digitizationEnd=eventWindowLength;

    //onspill
    if(spillType==EventWindowMarker::SpillType::onspill)
    {
      art::Handle<ProtonBunchTimeMC> protonBunchTimeMC;
      event.getByLabel(_protonBunchTimeMCTag, protonBunchTimeMC);
      eventWindowStart = -protonBunchTimeMC->pbtime_; //200ns...225ns

      //for ZS data
      digitizationStart=eventWindowStart+_digitizationStart; //400ns...425ns
      digitizationEnd=eventWindowStart+_digitizationEnd; //1700ns...1725ns
    }

    auto const& calib = _calib.get(event.id());
    auto const& crvChannelMap = _crvChannelMap.get(event.id());

    std::unique_ptr<CrvDigiMCCollection> crvDigiMCCollection(new CrvDigiMCCollection);
    std::unique_ptr<CrvDigiMCCollection> crvDigiMCCollectionNZS(new CrvDigiMCCollection);

    art::Handle<CrvSiPMChargesCollection> crvSiPMChargesCollection;
    event.getByLabel(_crvSiPMChargesModuleLabel,"",crvSiPMChargesCollection);

    _digitizationPointShiftFEBs.clear();
    unsigned int nFEBs = CRVId::nFEBPerROC*CRVId::nROC;  //a few more FEBs than we need
    for(unsigned int i=0; i<nFEBs; ++i)
    {
      //the closest digitization point with respect to a certain time
      //can happen anywhere within the digitization period of 12.5ns.
      //this time is different for each FEB.
      _digitizationPointShiftFEBs.emplace_back(_randFlat.fire()*CRVDigitizationPeriod);
    }

    for(CrvSiPMChargesCollection::const_iterator iter=crvSiPMChargesCollection->begin();
        iter!=crvSiPMChargesCollection->end(); iter++)
    {
      int SiPM = iter->GetSiPMNumber();
      CRSScintillatorBarIndex barIndex = iter->GetScintillatorBarIndex();

      //get FEB from database
      uint16_t offlineChannel = barIndex.asUint()*4 + SiPM;
      CRVROC   onlineChannel  = crvChannelMap.online(offlineChannel);
      uint16_t FEB            = onlineChannel.FEB();
      uint16_t FEBchannel     = onlineChannel.FEBchannel();  //will be used for the NZS data below

      double timeOffset=0.0;
      if(_useTimeOffsetDB)
      {
        //the FEBs will be synchronized to account for cable length differences etc.,
        //but there may still be small time differences between the FEBs.
        //get the numbers from the database (either measured values of random values)
        timeOffset = calib.timeOffset(barIndex.asUint()*CRVId::nChanPerBar + SiPM);
        timeOffset*=_timeOffsetScale;   //random time offsets can be scaled to a wider or smaller spread
      }

      //need to find where this FEB's TDC=0 (first point after the event window start, i.e. first clock tick after POT) is located with respect to the global time
      //can be anywhere within the digitization period
      double digitizationPointShiftFEB=_digitizationPointShiftFEBs[FEB];
      double TDC0time=eventWindowStart+digitizationPointShiftFEB;  //that's the time when TDC=0 for this FEB

      //charges and times
      const std::vector<CrvSiPMCharges::SingleCharge> &singleCharges = iter->GetCharges();

      //zero suppressed data
      std::vector<ChargeCluster> chargeClusters;
      FindChargeClusters(singleCharges, chargeClusters, timeOffset);

      for(const ChargeCluster &thisChargeCluster : chargeClusters)
      {
        //if the number of charges in this cluster cannot achieve the minimum voltage, skip this cluster
        if(thisChargeCluster.size()*_makeCrvWaveforms->GetSinglePEMaxVoltage()<_minVoltage) continue;

        //closer look at the cluster:
        //check if there is at least some charges close together (e.g. within the range of the positive part of a single PE waveform)
        //to create a maximum voltage that reaches the _minVoltage (usually 31mV for 5.5PEs).
        //if there isn't such a group, no waveform would ever reach this _minVoltage.
        //their undershoots would only make it worse for the other charges within the same cluster
        //and won't affect other clusters, since they are at least one single PE waveform apart.
        if(MaxChargesWithinTimeWindow(thisChargeCluster,_makeCrvWaveforms->GetUndershootStartTime())*
           _makeCrvWaveforms->GetSinglePEMaxVoltage()<_minVoltage) continue;

        //find the TDC time when the first charge occurs (adjusted for this FEB)
        double firstChargeTime=thisChargeCluster.front().first;
        firstChargeTime-=3.0*CRVDigitizationPeriod;  //start somewhere before the first charge
                                                     //FEB starts waveforms 2 samples before the trigger (i.e. reaching the threshold)
        double TDCstartTime=ceil((firstChargeTime-TDC0time)/CRVDigitizationPeriod) * CRVDigitizationPeriod + TDC0time;

        //first create the full waveform
        std::vector<double> fullWaveform;

        //only need to form waveforms that can create digis that can reach _minVoltage.
        //after the time of the last charge of the cluster, there will only be
        //one additional time period (=the length of the positive part of the single PE waveform) that will stay above 0.
        //afterwards, the long undershoot starts, that cannot create digis anymore.
        //so we end the waveform after an additional full digi length (=_numberSamplesZS=12 samples) plus 4 additional samples.
        //-the last digi can start 2 points after the last point above _minVoltage as defined in SingleWaveformStart(),
        //-4 additional samples are added instead of 2 samples to account for rounding effects.
        double lastChargeTime=thisChargeCluster.back().first;  //charges are time-ordered
        double endTime=lastChargeTime+_makeCrvWaveforms->GetUndershootStartTime()+(_numberSamplesZS+4)*CRVDigitizationPeriod;
        _makeCrvWaveforms->MakeWaveform(thisChargeCluster, fullWaveform, TDCstartTime, CRVDigitizationPeriod, endTime);
        _makeCrvWaveforms->AddElectronicNoise(fullWaveform, _noise, _randGaussQ);

        //break the waveform apart into short pieces (_numberSampleZS) and apply the zero suppression
        //don't digitize outside of digitizationStart and digitizationEnd
        for(size_t i=0; i<fullWaveform.size(); ++i)
        {
          if(SingleWaveformStart(fullWaveform, i)) //acts as a zero suppression
          {
            //start new single waveform
            double digiStartTime=TDCstartTime+i*CRVDigitizationPeriod;
            if(digiStartTime<digitizationStart) continue; //digis cannot start before the digitization interval
            if(digiStartTime>digitizationEnd) continue; //digis cannot start after the digitization interval
//            if(digiStartTime+(_numberSamplesZS-1)*CRVDigitizationPeriod>digitizationEnd) continue; //digis cannot end after the digitization interval

            //collect voltages
            std::vector<double> voltages;
            voltages.resize(_numberSamplesZS);
            for(int singleWaveformIndex=0; singleWaveformIndex<_numberSamplesZS; ++i, ++singleWaveformIndex)
            {
//              if(i<fullWaveform.size() && TDCstartTime+i*CRVDigitizationPeriod<=digitizationEnd) voltages[singleWaveformIndex]=fullWaveform[i];  //cuts off pulse in the middle of the hit
              if(i<fullWaveform.size()) voltages[singleWaveformIndex]=fullWaveform[i];
              else voltages[singleWaveformIndex]=0.0;  //so that all unused single waveform samples are set to zero
            }

            //collect CrvSteps and SimParticles responsible for this single waveform
            std::set<art::Ptr<CrvStep> > steps;  //use a set to remove duplicate steppoints
            std::map<art::Ptr<SimParticle>, int> simparticles;
            for(size_t j=0; j<singleCharges.size(); ++j)
            {
              if(singleCharges[j]._time+timeOffset>=digiStartTime-_makeCrvWaveforms->GetUndershootStartTime() &&  //approximate width of a pulse
                 singleCharges[j]._time+timeOffset<=digiStartTime+_numberSamplesZS*CRVDigitizationPeriod)
              {
                steps.insert(singleCharges[j]._step);
                if(singleCharges[j]._step.isNonnull()) simparticles[singleCharges[j]._step->simParticle()]++;
              }
            }

            //loop through the steps to fill the single waveform
            std::vector<art::Ptr<CrvStep> > stepVector;
            std::set<art::Ptr<CrvStep> >::iterator stepIter;
            for(stepIter=steps.begin(); stepIter!=steps.end(); stepIter++) stepVector.push_back(*stepIter);

            //find the most likely SimParticle
            //if no SimParticle was recorded for this single waveform, then it was caused either by noise hits (if the threshold is low enough),
            //or is the tail end of the peak. in that case, _simparticle will be null (set by the default constructor of art::Ptr)
            art::Ptr<SimParticle> simParticle;
            std::map<art::Ptr<SimParticle>,int >::iterator simparticleIter;
            int simparticleCount=0;
            for(simparticleIter=simparticles.begin(); simparticleIter!=simparticles.end(); ++simparticleIter)
            {
              if(simparticleIter->second>simparticleCount)
              {
                simparticleCount=simparticleIter->second;
                simParticle=simparticleIter->first;
              }
            }

            --i;
            crvDigiMCCollection->emplace_back(voltages, stepVector, simParticle, digiStartTime, TDC0time, false, barIndex, SiPM);
          }
        } //waveform
      } //charge cluster for zero suppressed data

      if(_simulateNZS &&
         event.event()%CRVId::nChanPerFPGA==FEBchannel%CRVId::nChanPerFPGA &&  //only one of the 16 channels of an FPGA of an FEB will record the NZS data
         event.event()%_prescalingFactorNZS==0) //a pre-scaling of the NZS data will be applied
      {
        //non-zero suppressed data
        //use only charges for the first 134 samples (_numberSamplesNZS)
        ChargeCluster chargeClusterNZS;
        for(size_t iCharge=0; iCharge<singleCharges.size(); ++iCharge)
        {
          if(singleCharges[iCharge]._time+timeOffset>=TDC0time-_singlePEWaveformEndTime &&
             singleCharges[iCharge]._time+timeOffset<=TDC0time+CRVDigitizationPeriod*_numberSamplesNZS)
          {
            chargeClusterNZS.emplace_back(singleCharges[iCharge]._time+timeOffset,singleCharges[iCharge]._charge);
          }
        }

        //create NZS waveform
        std::vector<double> fullWaveformNZS;
        _makeCrvWaveforms->MakeWaveform(chargeClusterNZS, fullWaveformNZS, TDC0time, CRVDigitizationPeriod);
        //record first 134 samples (_numberSamplesNZS)
        //assumed to be always within eventWindowStart and eventWindowEnd
        fullWaveformNZS.resize(_numberSamplesNZS);
        _makeCrvWaveforms->AddElectronicNoise(fullWaveformNZS, _noise, _randGaussQ);

        //use empty step vector and empty simParticle for NZS
        std::vector<art::Ptr<CrvStep> > stepVectorNZS;
        art::Ptr<SimParticle> simParticleNZS;  //will be set to Null automatically

        crvDigiMCCollectionNZS->emplace_back(fullWaveformNZS, stepVectorNZS, simParticleNZS, TDC0time, TDC0time, true, barIndex, SiPM);
      } //NZS
    } //SiPMCharges of one channel

    event.put(std::move(crvDigiMCCollection));
    if(_simulateNZS) event.put(std::move(crvDigiMCCollectionNZS),"NZS");
  } // end produce

  void CrvWaveformsGenerator::FindChargeClusters(const std::vector<CrvSiPMCharges::SingleCharge> &timesAndCharges,
                                                 std::vector<ChargeCluster> &chargeClusters, double timeOffset)
  {
    chargeClusters.reserve(timesAndCharges.size());
    for(size_t i=0; i<timesAndCharges.size(); ++i)
    {
      //No check whether times are within digitizationStart-_digitizationMargin and digitizationEnd
      double timeTmp=timesAndCharges[i]._time+timeOffset;  //apply timeOffset to account for inaccuraries in the FEB time calibration

      if(chargeClusters.empty())
      {
        chargeClusters.resize(1);
        chargeClusters.back().reserve(timesAndCharges.size());
      }
      else
      {
        if(timeTmp-chargeClusters.back().back().first>_singlePEWaveformEndTime+nDigiPeriods*CRVDigitizationPeriod)
        //if the difference b/w the time of the next charge and the time of the last charge
        //is greater than a full single PE waveform plus four additional digitization periods
        //-->start a new charge cluster
        {
          chargeClusters.resize(chargeClusters.size()+1);
          chargeClusters.back().reserve(timesAndCharges.size());
        }
      }
      chargeClusters.back().emplace_back(timeTmp,timesAndCharges[i]._charge);
    }
  }

  //largest number of charges within any time interval of the given length.
  //it assumes all charges are 1PE, but some charges can be fractions of 1PE, if a SiPM pixel wasn't fully recharged.
  //this can potentially result in a slight overestimation, which is ok for this purpose here.
  //charges are time-ordered in the cluster.
  size_t CrvWaveformsGenerator::MaxChargesWithinTimeWindow(const ChargeCluster &chargeCluster, double timeWindow)
  {
    size_t maxCharges=0;
    for(size_t first=0, last=0; last<chargeCluster.size(); ++last) //advance the end of the time interval
    {
      while(chargeCluster[last].first-chargeCluster[first].first>timeWindow) ++first;  //advance start of the time interval,
                                                                                       //if the time window grows beyond the given timeWindow
      maxCharges=std::max(maxCharges,last-first+1);  //number of charges between last and first charge (=the charges of the current time interval)
                                                     //is simply last-first+1
    }
    return maxCharges;
  }

  bool CrvWaveformsGenerator::SingleWaveformStart(std::vector<double> &fullWaveform, size_t i)
  {
    //test up to 2 points before and after i, if the waveform is/was above _minVoltage
    //to decide whether to start or continue to record digis
    for(size_t j=std::max<size_t>(i,2)-2; j<std::min<size_t>(i+3,fullWaveform.size()); ++j)
    {
      if(fullWaveform[j]>_minVoltage) return true;
    }

    return false;
  }

} // end namespace mu2e

using mu2e::CrvWaveformsGenerator;
DEFINE_ART_MODULE(CrvWaveformsGenerator)
