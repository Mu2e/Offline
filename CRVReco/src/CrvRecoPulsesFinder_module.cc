//
// A module to find the times and PEs of Crv pulses
//
//
// Original Author: Ralf Ehrlich

#include "Offline/CRVReco/inc/MakeCrvRecoPulses.hh"

#include "Offline/CosmicRayShieldGeom/inc/CosmicRayShield.hh"
#include "Offline/DAQConditions/inc/EventTiming.hh"
#include "Offline/DataProducts/inc/CRSScintillatorBarIndex.hh"
#include "Offline/DataProducts/inc/EventWindowMarker.hh"

#include "Offline/CRVConditions/inc/CRVDigitizationPeriod.hh"
#include "Offline/CRVConditions/inc/CRVCalib.hh"
#include "Offline/CRVConditions/inc/CRVStatus.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/CrvDigi.hh"
#include "Offline/RecoDataProducts/inc/CrvRecoPulse.hh"
#include "Offline/RecoDataProducts/inc/CrvRecoPulseFlags.hh"
#include "Offline/RecoDataProducts/inc/ProtonBunchTime.hh"

#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"

#include "canvas/Persistency/Common/Ptr.h"
#include "canvas/Persistency/Provenance/ProcessHistory.h"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "CLHEP/Units/GlobalSystemOfUnits.h"

#include <string>
#include <numeric>
#include <regex>

#include <TMath.h>

namespace mu2e
{
  class CrvRecoPulsesFinder : public art::EDProducer
  {

    public:
    struct Config
    {
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      fhicl::Atom<std::string> crvDigiModuleLabel{Name("crvDigiModuleLabel"), Comment("module label for CrvDigis")};
      fhicl::Atom<bool> NZSdata{Name("NZSdata"), Comment("use digis with the NZS instance label")};  //false

      //for calibration
      fhicl::Atom<float>  minPedestalDifference{Name("minPedestalDifference"), Comment("minimum difference between first ADC sample and DB pedestal"), -10000};
      fhicl::Atom<float>  maxPedestalDifference{Name("maxPedestalDifference"), Comment("maximum difference between first ADC sample and DB pedestal"),  10000};
      fhicl::Atom<float>  minAdjustedPedestalDifference{Name("minAdjustedPedestalDifference"), Comment("minimum difference between adjusted pedestal and DB pedestal"), -10000};
      fhicl::Atom<float>  maxAdjustedPedestalDifference{Name("maxAdjustedPedestalDifference"), Comment("maximum difference between adjusted pedestal and DB pedestal"),  10000};
      fhicl::Atom<size_t> maxPulseLength{Name("maxPulseLength"), Comment("maximum pulse length for waveform to be considered"),  10000};
      fhicl::Atom<bool>   pedestalAdjustment{Name("pedestalAdjustment"), Comment("precision pedestal adjustment for dark counts"),  false};
      fhicl::Atom<size_t> pedestalAdjustmentFirstPeakPos{Name("pedestalAdjustmentFirstPeakPos"), Comment("first allowed peak pos for precision pedestal adjustment for dark counts"), 2};
      fhicl::Atom<size_t> pedestalAdjustmentLastPeakPos{Name("pedestalAdjustmentLastPeakPos"), Comment("last allowed peak pos for precision pedestal adjustment for dark counts"), 3};
      fhicl::Sequence<size_t> pedestalAdjustmentSamplesAfterPeak{Name("pedestalAdjustmentSamplesAfterPeak"), Comment("sample positions after the peak for which the undershoot adjustment is done for precision pedestal adjustment for dark counts"), std::vector<size_t>{8}};
      fhicl::Sequence<float>  pedestalAdjustmentUndershoot{Name("pedestalAdjustmentUndershoot"), Comment("undershoot values for the sample positions after the peak for precision pedestal adjustment for dark counts"), std::vector<float>{0.012}};  //found from calibration run 124767 - reproduced in singlePEwaveform_v4
                                                                        //if samplesAfterPeak {7,8} is used, it will be {0.008,0.012}
      fhicl::Atom<float>  pedestalAdjustmentMaxFluctuation{Name("pedestalAdjustmentMaxFluctuation"), Comment("maximum pedestal fluctuation for precision pedestal adjustment for dark counts"), 5};
      fhicl::Atom<float>  pedestalAdjustmentMaxTailRatio{Name("pedestalAdjustmentMaxTailRatio"), Comment("maximum ratio of the tail (samples 4,5,6 after the peak) vs peak for precision pedestal adjustment for dark counts"), 0.35};  //pulses that had these high tails or even secondary peaks contributed to the noise in the calibration plots

      fhicl::Atom<float> pedestalOffset{Name("pedestalOffset"), Comment("offset added to pedestal"), 0};
      fhicl::Atom<float> pedestalUndershootThreshold{Name("pedestalUndershootThreshold"), Comment("if 1st ADC sample is below DB pedestal by this threshold value, use 1st ADC sample as pedestal. E.g. -10000 forces it to always use the 1st ADC sample.")};  //6.0
      fhicl::Atom<float> minADCdifference{Name("minADCdifference"), Comment("minimum ADC difference above pedestal to be considered for reconstruction")};  //40
      fhicl::Atom<float> defaultBeta{Name("defaultBeta"), Comment("initialization value for fit and default value for invalid fits (regular pulses: 15.0ns, dark counts for calibration: 10.0ns)")};
      fhicl::Atom<float> minBeta{Name("minBeta"), Comment("smallest accepted beta for valid fit [ns]")};  //5.0ns
      fhicl::Atom<float> maxBeta{Name("maxBeta"), Comment("largest accepted beta for valid fit [ns]")}; //50.0ns
      fhicl::Atom<float> maxTimeDifference{Name("maxTimeDifference"), Comment("largest accepted difference between time of largest ADC value and fitted peak [ns]")}; //20.0ns
      fhicl::Atom<float> minPulseHeightRatio{Name("minPulseHeightRatio"), Comment("smallest accepted ratio between largest ADC value and fitted peak")}; //0.7
      fhicl::Atom<float> maxPulseHeightRatio{Name("maxPulseHeightRatio"), Comment("largest accepted ratio between largest ADC value and fitted peak")}; //1.5
      fhicl::Atom<float> LEtimeFactor{Name("LEtimeFactor"), Comment("time of leading edge is peakTime-LEtimeFactor*beta (0.985,1.385,1.587 for a leading edge of 0.5,0.2,0.1 pulse height")};
      fhicl::Atom<int>   samplesBefore{Name("samplesBefore"), Comment("number of samples before the peak to be included in fit")};
      fhicl::Atom<int>   samplesAfter{Name("samplesAfter"), Comment("number of samples after the peak to be included in fit")};
      fhicl::Atom<art::InputTag> eventWindowMarkerTag{Name("eventWindowMarkerTag"), Comment("EventWindowMarker producer"),"EWMProducer"};
      fhicl::Atom<art::InputTag> protonBunchTimeTag{Name("protonBunchTimeTag"), Comment("ProtonBunchTime producer"),"EWMProducer"};
      fhicl::Atom<bool> useTimeOffsetDB{Name("useTimeOffsetDB"), Comment("apply time offsets from the DB")}; //true
      fhicl::Atom<float> timeOffsetScale{Name("timeOffsetScale"), Comment("scale factor for time offsets from database (use 1.0, if measured values)")}; //1.0
      fhicl::Atom<bool> ignoreChannels{Name("ignoreChannels"), Comment("ignore channels that have status 2 (bit 1) in CRVstatus DB")}; //true
      fhicl::Atom<bool> removeRingingArtifacts{Name("removeRingingArtifacts"), Comment("remove ringing artifacts caused by AFE's LPF"), true};
      fhicl::Atom<float> ringingArtifactParam0{Name("ringingArtifactParam0"), Comment("parameter 0 (height scale) of ringing artifacts"), 0.0684};
      fhicl::Atom<float> ringingArtifactParam1{Name("ringingArtifactParam1"), Comment("parameter 1 (time shift) of ringing artifacts"), 51.1}; //ns
      fhicl::Atom<float> ringingArtifactParam2{Name("ringingArtifactParam2"), Comment("parameter 2 (beta scale) of ringing artifacts"), 0.75};
      fhicl::Atom<float> reflectedPulseMaxPulseHeightRatio{Name("reflectedPulseMaxPulseHeightRatio"), Comment("max pulse height ratio b/w secondary and primary pulse to count as reflected pulse"), 0.3};
      fhicl::Atom<float> reflectedPulseMinTimeDifference{Name("reflectedPulseMinTimeDifference"), Comment("min time difference b/w secondary and primary pulse to count as reflected pulse"), 30.0}; //ns
      fhicl::Atom<float> reflectedPulseMaxTimeDifference{Name("reflectedPulseMaxTimeDifference"), Comment("max time difference b/w secondary and primary pulse to count as reflected pulse"), 80.0}; //ns
    };

    typedef art::EDProducer::Table<Config> Parameters;

    explicit CrvRecoPulsesFinder(const Parameters& config);
    void produce(art::Event& e) override;
    void checkMCwaveform(const art::Event &event, const art::Handle<CrvDigiCollection> &crvDigiCollection); //see comment at the function definition

    private:
    boost::shared_ptr<mu2eCrv::MakeCrvRecoPulses> _makeCrvRecoPulses;

    std::string _crvDigiModuleLabel;
    bool        _NZSdata;
    float       _minPedestalDifference, _maxPedestalDifference;
    float       _minAdjustedPedestalDifference, _maxAdjustedPedestalDifference;
    size_t      _maxPulseLength;
    bool        _pedestalAdjustment;
    size_t      _pedestalAdjustmentFirstPeakPos, _pedestalAdjustmentLastPeakPos;
    std::vector<size_t> _pedestalAdjustmentSamplesAfterPeak;
    std::vector<float>  _pedestalAdjustmentUndershoot;
    float       _pedestalAdjustmentMaxFluctuation;
    float       _pedestalAdjustmentMaxTailRatio;
    float       _pedestalOffset;
    float       _pedestalUndershootThreshold;
    art::InputTag _eventWindowMarkerTag;
    art::InputTag _protonBunchTimeTag;

    bool  _useTimeOffsetDB;
    float _timeOffsetScale;

    bool  _ignoreChannels;

    bool                  _removeRingingArtifacts;
    art::ProcessHistoryID _lastProcessHistoryID;

    float _reflectedPulseMaxPulseHeightRatio;
    float _reflectedPulseMinTimeDifference;
    float _reflectedPulseMaxTimeDifference;

    ProditionsHandle<CRVCalib>  _calib;
    ProditionsHandle<CRVStatus> _sipmStatus;
    ProditionsHandle<EventTiming> _eventTiming;
  };


  CrvRecoPulsesFinder::CrvRecoPulsesFinder(const Parameters& conf) :
    art::EDProducer(conf),
    _crvDigiModuleLabel(conf().crvDigiModuleLabel()),
    _NZSdata(conf().NZSdata()),
    _minPedestalDifference(conf().minPedestalDifference()),
    _maxPedestalDifference(conf().maxPedestalDifference()),
    _minAdjustedPedestalDifference(conf().minAdjustedPedestalDifference()),
    _maxAdjustedPedestalDifference(conf().maxAdjustedPedestalDifference()),
    _maxPulseLength(conf().maxPulseLength()),
    _pedestalAdjustment(conf().pedestalAdjustment()),
    _pedestalAdjustmentFirstPeakPos(conf().pedestalAdjustmentFirstPeakPos()),
    _pedestalAdjustmentLastPeakPos(conf().pedestalAdjustmentLastPeakPos()),
    _pedestalAdjustmentSamplesAfterPeak(conf().pedestalAdjustmentSamplesAfterPeak()),
    _pedestalAdjustmentUndershoot(conf().pedestalAdjustmentUndershoot()),
    _pedestalAdjustmentMaxFluctuation(conf().pedestalAdjustmentMaxFluctuation()),
    _pedestalAdjustmentMaxTailRatio(conf().pedestalAdjustmentMaxTailRatio()),
    _pedestalOffset(conf().pedestalOffset()),
    _pedestalUndershootThreshold(conf().pedestalUndershootThreshold()),
    _eventWindowMarkerTag(conf().eventWindowMarkerTag()),
    _protonBunchTimeTag(conf().protonBunchTimeTag()),
    _useTimeOffsetDB(conf().useTimeOffsetDB()),
    _timeOffsetScale(conf().timeOffsetScale()),
    _ignoreChannels(conf().ignoreChannels()),
    _removeRingingArtifacts(conf().removeRingingArtifacts()),
    _reflectedPulseMaxPulseHeightRatio(conf().reflectedPulseMaxPulseHeightRatio()),
    _reflectedPulseMinTimeDifference(conf().reflectedPulseMinTimeDifference()),
    _reflectedPulseMaxTimeDifference(conf().reflectedPulseMaxTimeDifference())
  {
    if(_pedestalAdjustment && _pedestalAdjustmentSamplesAfterPeak.size()!=_pedestalAdjustmentUndershoot.size())
      throw cet::exception("CRVRECO")<<"pedestalAdjustmentSamplesAfterPeak and pedestalAdjustmentUndershoot have different numbers of entries."<<std::endl;

    produces<CrvRecoPulseCollection>(_NZSdata?"NZS":"");
    _makeCrvRecoPulses=boost::shared_ptr<mu2eCrv::MakeCrvRecoPulses>(new mu2eCrv::MakeCrvRecoPulses(conf().minADCdifference(),
                                                                                                    conf().defaultBeta(),
                                                                                                    conf().minBeta(),
                                                                                                    conf().maxBeta(),
                                                                                                    conf().maxTimeDifference(),
                                                                                                    conf().minPulseHeightRatio(),
                                                                                                    conf().maxPulseHeightRatio(),
                                                                                                    conf().LEtimeFactor(),
                                                                                                    conf().samplesBefore(),
                                                                                                    conf().samplesAfter(),
                                                                                                    conf().removeRingingArtifacts(),
                                                                                                    conf().ringingArtifactParam0(),
                                                                                                    conf().ringingArtifactParam1(),
                                                                                                    conf().ringingArtifactParam2()));
  }

  void CrvRecoPulsesFinder::produce(art::Event& event)
  {
    std::unique_ptr<CrvRecoPulseCollection> crvRecoPulseCollection(new CrvRecoPulseCollection);

    double TDC0time = 0;

    art::Handle<EventWindowMarker> eventWindowMarker;
    if(event.getByLabel(_eventWindowMarkerTag,eventWindowMarker))
    {
      EventWindowMarker::SpillType spillType = eventWindowMarker->spillType();
      if(spillType==EventWindowMarker::SpillType::onspill)
      {
        art::Handle<ProtonBunchTime> protonBunchTime;
        event.getByLabel(_protonBunchTimeTag, protonBunchTime);
        if(protonBunchTime.isValid())
        {
          TDC0time = -protonBunchTime->pbtime_; //200ns...225ns (only for onspill)
        }
      }
    }

    art::Handle<CrvDigiCollection> crvDigiCollection;
    event.getByLabel(_crvDigiModuleLabel,(_NZSdata?"NZS":""),crvDigiCollection);
    if(!crvDigiCollection.isValid()) throw *crvDigiCollection.whyFailed();

    //check if the simulated waveform was produced without ringing
    if(_removeRingingArtifacts && !event.isRealData() && event.processHistoryID()!=_lastProcessHistoryID) checkMCwaveform(event, crvDigiCollection);

    auto const& calib = _calib.get(event.id());
    auto const& sipmStatus = _sipmStatus.get(event.id());
    auto const& eventTiming = _eventTiming.get(event.id());
    TDC0time += eventTiming.crvTrackerTimeOffset();

    size_t waveformIndex = 0;
    while(waveformIndex<crvDigiCollection->size())
    {
      const CrvDigi &digi = crvDigiCollection->at(waveformIndex);
      const CRSScintillatorBarIndex &barIndex = digi.GetScintillatorBarIndex();
      uint8_t SiPM = digi.GetSiPMNumber();
      uint8_t ROC = digi.GetROC();
      uint8_t FEB = digi.GetFEB();
      uint8_t FEBchannel = digi.GetFEBchannel();
      uint16_t startTDC = digi.GetStartTDC();
      std::vector<int16_t> ADCs=digi.GetADCs();
      std::vector<size_t> waveformIndices;
      waveformIndices.push_back(waveformIndex);

      //checking following digis whether they are a continuation of the current digis
      //if that is the case, append the next digis
      //requires that digis belonging to the same channel are grouped together and ordered by timestamp
      while(++waveformIndex<crvDigiCollection->size())
      {
        const CrvDigi &nextDigi = crvDigiCollection->at(waveformIndex);
        if(barIndex!=nextDigi.GetScintillatorBarIndex()) break;
        if(SiPM!=nextDigi.GetSiPMNumber()) break;
        if(startTDC+ADCs.size()!=nextDigi.GetStartTDC()) break;  //checks that the next waveform begins right after the previous one
        ADCs.insert(ADCs.end(),nextDigi.GetADCs().begin(),nextDigi.GetADCs().end()); //append the waveform
        waveformIndices.push_back(waveformIndex);
      }

      size_t channel = barIndex.asUint()*CRVId::nChanPerBar + SiPM;

      if(_ignoreChannels)
      {
        std::bitset<16> status(sipmStatus.status(channel));
        if(status.test(CRVStatus::Flags::ignoreChannel)) continue; //ignore this channel (bit 1)
      }

      //get default pedestal from DB
      double pedestal = calib.pedestal(channel);
      bool pedestalFromDB = true;

      //for dark counts (for calibration): ignore pulses where the first ADC sample is outside of a range away from the DB pedestal
      if(((float)ADCs.at(0))-pedestal<_minPedestalDifference || ((float)ADCs.at(0))-pedestal>_maxPedestalDifference) continue;

      //for dark counts (for calibration): ignore long pulses (i.e. waveforms with more than one hit), since their pedestals cannot be determined precisely.
      if(ADCs.size()>_maxPulseLength) continue;

      //for dark counts (for calibration): get a more precise pedestal using the average of waveform sample 0
      //and the 8th sample after the peak (configurable - other samples can be used as well)
      //only consider waveforms where the peak sits at sample 2 or 3 (configurable - other samples can be used as well)
      //the samples after the peak need to be corrected for their undershoot, which depends on the pulse height.
      //the undershoot value (as a fraction of the peak height) is found from an average single PE waveform.
      if(_pedestalAdjustment)
      {
        auto ADCpeak=std::max_element(ADCs.begin(),ADCs.end());
        size_t  ADCpeakPos=std::distance(ADCs.begin(),ADCpeak);
        if(ADCpeakPos<_pedestalAdjustmentFirstPeakPos || ADCpeakPos>_pedestalAdjustmentLastPeakPos) continue;

        //collect samples from which the adjusted pedestal average gets calculated
        std::vector<float> samples;
        samples.push_back((float)ADCs.at(0));  //start with the first sample

        float ADCpeakHeight=*ADCpeak-ADCs.at(0);
        for(size_t p=0; p<_pedestalAdjustmentSamplesAfterPeak.size(); ++p) //loop through all samples that will be adjusted by their undershoot and used for the average
        {
          size_t index=ADCpeakPos+_pedestalAdjustmentSamplesAfterPeak[p];
          if(index>=ADCs.size()) continue;
          samples.push_back(ADCs.at(index)+_pedestalAdjustmentUndershoot[p]*ADCpeakHeight);  //remove the undershoot based on the known single PE waveform shape
        }
        if(samples.size()!=_pedestalAdjustmentSamplesAfterPeak.size()+1) continue;  //couldn't use all of the samples required for the pedestal adjustment

        auto [minSample, maxSample] = std::minmax_element(samples.begin(),samples.end());
        if(*maxSample-*minSample>_pedestalAdjustmentMaxFluctuation) continue;  //ignore pulse, if the difference between the corrected samples is too large
        float adjustedPedestal = std::accumulate(samples.begin(),samples.end(), 0.0)/samples.size();  //find the average of the corrected samples

        //ignore pulses that are odd-shaped with a higher than usual tail
        if(ADCpeakPos+6<ADCs.size() && *ADCpeak>adjustedPedestal)
        {
          auto maxTailHeight=std::max_element(ADCs.begin()+ADCpeakPos+4,ADCs.begin()+ADCpeakPos+7);  //maximum of 4th,5th,6th sample after peak
          float tailRatio=(*maxTailHeight-adjustedPedestal)/(*ADCpeak-adjustedPedestal);
          if(tailRatio>_pedestalAdjustmentMaxTailRatio) continue;  //tail ratio exceeds the maximum
        }
        else continue;  //ignore this pulse, since the tail ratio cannot even be calculated

        if(adjustedPedestal-pedestal<_minAdjustedPedestalDifference || adjustedPedestal-pedestal>_maxAdjustedPedestalDifference) continue;
        pedestal=adjustedPedestal;
        pedestalFromDB=false;
      }

      //for signals: get pedestal from 1st ADC sample instead of DB for pulses that seem to be in an undershoot.
      //adjustment using the last ADC sample as done for dark counts cannot be done, since signal pulses are much longer.
      //due to strong sample-to-sample fluctuations, this is not a very precise pedestal value but it is sufficient for pulses > 5PEs.
      //values for _pedestalUndershootThreshold at 100000 turns it off. a value of -100000 uses the first sample as pedestal for every pulse.
      if(pedestal-((float)ADCs.at(0))>_pedestalUndershootThreshold && !_pedestalAdjustment)  //apply only if not doing _pedestalAdjustement above
      {
        pedestal=ADCs.at(0);
        pedestalFromDB=false;
      }

      //if pedestal<0, there was no valid pedestal in the database and none of the adjustments above found one
      //use first ADC sample instead
      if(pedestal<0)
      {
        pedestal=ADCs.at(0);
        pedestalFromDB=false;
      }

      //global pedestal adjustment
      pedestal+=_pedestalOffset;
      if(_pedestalOffset!=0) pedestalFromDB=false;

      //get calibration values
      double calibPulseArea = calib.pulseArea(channel);
      double calibPulseHeight = calib.pulseHeight(channel);
      double timeOffset = 0.0;
      if(_useTimeOffsetDB)
      {
        timeOffset = calib.timeOffset(channel);
        timeOffset*=_timeOffsetScale;   //random time offsets can be scaled to a wider or smaller spread
      }

      //do the fit
      _makeCrvRecoPulses->SetWaveform(ADCs, startTDC, CRVDigitizationPeriod, pedestal, calibPulseArea, calibPulseHeight);

      //extract fit results
      size_t n = _makeCrvRecoPulses->GetPEs().size();
      for(size_t j=0; j<n; ++j)
      {
        //the TDC times were recorded with respect to the event window start.
        //need to shift the times back to the original time scale (i.e. microbunch time)
        double pulseTime   = _makeCrvRecoPulses->GetPulseTimes().at(j) + TDC0time + timeOffset;
        double LEtime      = _makeCrvRecoPulses->GetLEtimes().at(j) + TDC0time + timeOffset;
        float  PEs         = _makeCrvRecoPulses->GetPEs().at(j);
        float  PEsPulseHeight = _makeCrvRecoPulses->GetPEsPulseHeight().at(j);
        float  pulseHeight = _makeCrvRecoPulses->GetPulseHeights().at(j);
        float  pulseBeta   = _makeCrvRecoPulses->GetPulseBetas().at(j);
        float  pulseFitChi2= _makeCrvRecoPulses->GetPulseFitChi2s().at(j);

        bool   failedFit              = _makeCrvRecoPulses->GetFailedFits().at(j);
        bool   zeroNdf                = _makeCrvRecoPulses->GetZeroNdfs().at(j);

        CrvRecoPulseFlags flags;
        if(failedFit)              flags.set(CrvRecoPulseFlagEnums::failedFit);
        if(zeroNdf)                flags.set(CrvRecoPulseFlagEnums::zeroNdf);

        if(calibPulseArea<=0) {PEs=0; flags.set(CrvRecoPulseFlagEnums::noCalibConstPulseArea);}
        if(calibPulseHeight<=0) {PEsPulseHeight=0; flags.set(CrvRecoPulseFlagEnums::noCalibConstPulseHeight);}

        double ringingArtifactTime   = _makeCrvRecoPulses->GetRingingArtifactTimes().at(j);
        float  ringingArtifactHeight = _makeCrvRecoPulses->GetRingingArtifactHeights().at(j);
        float  ringingArtifactBeta   = _makeCrvRecoPulses->GetRingingArtifactBetas().at(j);
        if(ringingArtifactHeight>0) ringingArtifactTime += TDC0time + timeOffset;

        bool   reflectedPulse=false;
        if(j==1)
        {
          if(!_makeCrvRecoPulses->GetFailedFits().at(j) && !_makeCrvRecoPulses->GetFailedFits().at(j-1) &&
             _makeCrvRecoPulses->GetPulseHeights().at(j)<_reflectedPulseMaxPulseHeightRatio*_makeCrvRecoPulses->GetPulseHeights().at(j-1) &&
             _makeCrvRecoPulses->GetPulseTimes().at(j)-_makeCrvRecoPulses->GetPulseTimes().at(j-1)>_reflectedPulseMinTimeDifference &&
             _makeCrvRecoPulses->GetPulseTimes().at(j)-_makeCrvRecoPulses->GetPulseTimes().at(j-1)<_reflectedPulseMaxTimeDifference) reflectedPulse=true;
        }

        crvRecoPulseCollection->emplace_back(PEs, PEsPulseHeight, pulseTime, pulseHeight, pulseBeta, pulseFitChi2, LEtime, j, flags,
                                             ringingArtifactTime, ringingArtifactHeight, ringingArtifactBeta,
                                             waveformIndices, barIndex, SiPM, ROC, FEB, FEBchannel, pedestal, pedestalFromDB, reflectedPulse);
      }

    }

    event.put(std::move(crvRecoPulseCollection),(_NZSdata?"NZS":""));
  } // end produce

  //older MC waveforms were produced without ringing
  //the ringing artifacts must not be subtracted for these waveforms, i.e. removeRingingArtifacts must be set to false
  //this function will be called if removeRingingArtifacts was set to true
  //if it sees an older or unknown waveform, it will print a warning and temporarily sets the option for the removal of the ringing artifacts to false
  void CrvRecoPulsesFinder::checkMCwaveform(const art::Event &event, const art::Handle<CrvDigiCollection> &crvDigiCollection)
  {
    _lastProcessHistoryID = event.processHistoryID();

    std::string waveformFileName;

    const auto *digiProvenance = crvDigiCollection.provenance();
    if(digiProvenance)
    {
      //need to find the MC waveform generator that produced these digis
      auto waveformsLabel = digiProvenance->parameterSet().get_if_present<std::string>("crvWaveformsModuleLabel");
      if(waveformsLabel)
      {
        //go through the entire history backwards from the newest to the oldest job
        //and skip all jobs that were run after the digi job
        //until it finds the waveform file name
        bool foundDigiProcess=false;
        for(auto iter=event.processHistory().rbegin(); iter!=event.processHistory().rend(); ++iter)
        {
          if(iter->processName()==digiProvenance->processName()) foundDigiProcess=true; //once the job that produced the digis is found, foundDigiProcess stays true
                                                                                        //even if the loop has to continue to earlier jobs.
                                                                                        //this covers the case, if the MCdigis were generated in a job before
                                                                                        //the digis were produced.
                                                                                        //so every job earlier than the digi job is considered as well
                                                                                        //(and not just the digi job itself).
          if(!foundDigiProcess) continue;                                               //skip job that are newer than the digi job
          auto pset = event.getProcessParameterSet(iter->processName());
          if(!pset) continue;
          auto fileName = pset->get_if_present<std::string>("physics.producers."+*waveformsLabel+".singlePEWaveformFileName");
          if(!fileName) continue;
          waveformFileName = *fileName;
          break;
        }
      }
    }

    if(waveformFileName.empty())
    {
      mf::LogWarning("CrvRecoPulseFinder")<<"No single PE waveform file found in the process history of the event.\n"
                                          <<"Therefore, there is no information, if the waveforms were produced with ringing.\n"
                                          <<"Setting removeRingingArtifacts to false\n";
      _makeCrvRecoPulses->UpdateRingingArtifactRemovalOption(false);
      return;
    }

    //AFE's LPF ringing included in single PE waveform file: singlePEWaveform_v4.txt and newer
    //no ringing included in single PE waveform file: singlePEWaveform.txt, singlePEWaveform_v2.txt, singlePEWaveform_v3.txt
    int version=-1;
    std::smatch match;
    if(std::regex_search(waveformFileName, match, std::regex("singlePEWaveform_v([0-9]+)\\.txt$"))) version=std::stoi(match[1]);
    else if(std::regex_search(waveformFileName, std::regex("singlePEWaveform\\.txt$"))) version=1;

    if(version<0)
    {
      mf::LogWarning("CrvRecoPulseFinder")<<"Unknown single PE waveform was used for this event.\n"
                                          <<"Therefore, there is no information, if the waveforms were produced with ringing.\n"
                                          <<"Setting removeRingingArtifacts to false\n";
      _makeCrvRecoPulses->UpdateRingingArtifactRemovalOption(false);
      return;
    }
    if(version<4)
    {
      mf::LogWarning("CrvRecoPulseFinder")<<"Single PE waveform with older version "<<version<<" was used for this event.\n"
                                          <<"The waveforms were produced without ringing.\n"
                                          <<"Setting removeRingingArtifacts to false\n";
      _makeCrvRecoPulses->UpdateRingingArtifactRemovalOption(false);
      return;
    }

    _makeCrvRecoPulses->UpdateRingingArtifactRemovalOption(true);
  }
} // end namespace mu2e

using mu2e::CrvRecoPulsesFinder;
DEFINE_ART_MODULE(CrvRecoPulsesFinder)
