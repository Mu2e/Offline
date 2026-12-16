//
// A module that finds the pedestals for Crv channels.
//
// Alternatively, the CrvCalibration module can be run (together with the CrvRecoPulsesFinder module) which produces the pedestal and the calibration constants.
// See e.g. PassN/CRV/CrvCalibration_extracted.fcl for the required reco pulse finder settings.
//
// Original Author: Ralf Ehrlich

#include "Offline/CosmicRayShieldGeom/inc/CosmicRayShield.hh"
#include "Offline/CRVConditions/inc/CRVCalib.hh"
#include "Offline/CRVConditions/inc/CRVOrdinal.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/CrvDigi.hh"
#include "Offline/DataProducts/inc/CRVId.hh"

#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"

#include "canvas/Persistency/Common/Ptr.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <TH1F.h>
#include <TF1.h>

namespace mu2e
{
  class CrvPedestalFinder : public art::EDAnalyzer
  {

    public:
    struct Config
    {
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      fhicl::Atom<std::string> crvDigiModuleLabel{Name("crvDigiModuleLabel"), Comment("module label for CrvDigis")};
      fhicl::Atom<bool>        useNZS{Name("useNZS"), Comment("use NZS data"), false};

      //for NZS data
      fhicl::Atom<double>      maxADCspread{Name("maxADCspread"), Comment("maximum spread of ADC values within a waveform for NZS data"), 8};

      //if ZS data is used, apply the same cuts as the reco pulse finder for dark counts
      fhicl::Atom<size_t> pedestalAdjustmentFirstPeakPos{Name("pedestalAdjustmentFirstPeakPos"), Comment("first allowed peak pos for precision pedestal adjustment for dark counts"), 2};
      fhicl::Atom<size_t> pedestalAdjustmentLastPeakPos{Name("pedestalAdjustmentLastPeakPos"), Comment("last allowed peak pos for precision pedestal adjustment for dark counts"), 3};
      fhicl::Sequence<size_t> pedestalAdjustmentSamplesAfterPeak{Name("pedestalAdjustmentSamplesAfterPeak"), Comment("sample positions after the peak for which the undershoot adjustment is done for precision pedestal adjustment for dark counts"), std::vector<size_t>{8}};
      fhicl::Sequence<float>  pedestalAdjustmentUndershoot{Name("pedestalAdjustmentUndershoot"), Comment("undershoot values for the sample positions after the peak for precision pedestal adjustment for dark counts"), std::vector<float>{0.012}};  //found from calibration run 124767 - reproduced in singlePEwaveform_v4
                                                                        //if samplesAfterPeak {7,8} is used, it will be {0.008,0.012}
      fhicl::Atom<float>  pedestalAdjustmentMaxFluctuation{Name("pedestalAdjustmentMaxFluctuation"), Comment("maximum pedestal fluctuation for precision pedestal adjustment for dark counts"), 5};
      fhicl::Atom<float>  pedestalAdjustmentMaxTailRatio{Name("pedestalAdjustmentMaxTailRatio"), Comment("maximum ratio of the tail (samples 4,5,6 after the peak) vs peak for precision pedestal adjustment for dark counts"), 0.35};  //pulses that had these high tails or even secondary peaks contributed to the noise in the calibration plots
      fhicl::Atom<float>  minADCdifference{Name("minADCdifference"), Comment("minimum ADC difference above pedestal to distinguish dark counts from long baseline fluctuations that crossed the trigger threshold"), 7};  //7 without this cut, the pedestal value would be found to be too high

      //same values as in calibration module
      fhicl::Atom<int>         histBinsPedestal{Name("histBinsPedestal"), Comment("pedestal histogram bins"), 2000};
      fhicl::Atom<double>      histMinPedestal{Name("histMinPedestal"), Comment("start range of pedestal histogram"), 1950.0};
      fhicl::Atom<double>      histMaxPedestal{Name("histMaxPedestal"), Comment("end range of pedestal histogram"), 2150.0};

      fhicl::Atom<std::string> tmpDBfileName{Name("tmpDBfileName"), Comment("name of the tmp. DB file name for the pedestals")};
    };

    typedef art::EDAnalyzer::Table<Config> Parameters;

    explicit CrvPedestalFinder(const Parameters& config);
    void analyze(const art::Event& e);
    void beginRun(const art::Run&);
    void endJob();

    private:
    std::string         _crvDigiModuleLabel;
    bool                _useNZS;
    double              _maxADCspread;
    int                 _histBinsPedestal;
    double              _histMinPedestal, _histMaxPedestal;
    size_t              _pedestalAdjustmentFirstPeakPos, _pedestalAdjustmentLastPeakPos;
    std::vector<size_t> _pedestalAdjustmentSamplesAfterPeak;
    std::vector<float>  _pedestalAdjustmentUndershoot;
    float               _pedestalAdjustmentMaxFluctuation;
    float               _pedestalAdjustmentMaxTailRatio;
    float               _minADCdifference;
    std::string         _tmpDBfileName;
    std::vector<TH1F*>  _pedestalHists;

    mu2e::ProditionsHandle<mu2e::CRVOrdinal> _channelMap_h;
    std::unordered_set<size_t>               _invalidChannels;
    bool                                     _first{true};
    int                                      _failedPedestals{0};
  };


  CrvPedestalFinder::CrvPedestalFinder(const Parameters& conf) :
    art::EDAnalyzer(conf),
    _crvDigiModuleLabel(conf().crvDigiModuleLabel()),
    _useNZS(conf().useNZS()),
    _maxADCspread(conf().maxADCspread()),
    _histBinsPedestal(conf().histBinsPedestal()),
    _histMinPedestal(conf().histMinPedestal()),
    _histMaxPedestal(conf().histMaxPedestal()),
    _pedestalAdjustmentFirstPeakPos(conf().pedestalAdjustmentFirstPeakPos()),
    _pedestalAdjustmentLastPeakPos(conf().pedestalAdjustmentLastPeakPos()),
    _pedestalAdjustmentSamplesAfterPeak(conf().pedestalAdjustmentSamplesAfterPeak()),
    _pedestalAdjustmentUndershoot(conf().pedestalAdjustmentUndershoot()),
    _pedestalAdjustmentMaxFluctuation(conf().pedestalAdjustmentMaxFluctuation()),
    _pedestalAdjustmentMaxTailRatio(conf().pedestalAdjustmentMaxTailRatio()),
    _minADCdifference(conf().minADCdifference()),
    _tmpDBfileName(conf().tmpDBfileName())
  {
    if(_pedestalAdjustmentSamplesAfterPeak.size()!=_pedestalAdjustmentUndershoot.size())
      throw cet::exception("CRVPEDESTAL")<<"pedestalAdjustmentSamplesAfterPeak and pedestalAdjustmentUndershoot have different numbers of entries."<<std::endl;
  }

  void CrvPedestalFinder::beginRun(const art::Run&)
  {
    if(_pedestalHists.size()>0) return;  //don't initialize again for additional runs

    GeomHandle<CosmicRayShield> CRS;
    const std::vector<std::shared_ptr<CRSScintillatorBar> > &counters = CRS->getAllCRSScintillatorBars();
    _pedestalHists.reserve(counters.size()*CRVId::nChanPerBar);

    art::ServiceHandle<art::TFileService> tfs;
    for(size_t barIndex=0; barIndex<counters.size(); ++barIndex)
    {
      for(size_t SiPM=0; SiPM<CRVId::nChanPerBar; ++SiPM)
      {
        //produce histograms also for non-existing channels to get a continuously running index
        size_t channelIndex=barIndex*CRVId::nChanPerBar + SiPM;
        _pedestalHists.emplace_back(tfs->make<TH1F>(Form("crvPedestalHist_%lu",channelIndex),
                                                    Form("crvPedestalHist_%lu",channelIndex),
                                                    _histBinsPedestal,_histMinPedestal,_histMaxPedestal));
      }
    }
  }

  void CrvPedestalFinder::endJob()
  {
    //this section is the same as the the calibration module
    TF1 funcPedestal("pedestal", "gaus");

    std::ofstream outputFile;
    outputFile.open(_tmpDBfileName);
    if(!outputFile.is_open()) throw cet::exception("CRVPEDESTAL") << "Couldn't create output txt file " << _tmpDBfileName << ".";
    outputFile<<"TABLE CRVSiPM"<<std::endl;
    outputFile<<"#channel,pedestal,calibPulseHeight,calibPulseArea"<<std::endl;

    for(size_t channel=0; channel<_pedestalHists.size(); ++channel)
    {
      TH1F *hist;
      double pedestal=-1;  //real pedestals are always positive

      hist=_pedestalHists.at(channel);
      if(hist->Integral(1,hist->GetNbinsX())>=100) //need a minimum number of entries
      {
        int maxbinPedestal = hist->GetMaximumBin();
        double peakPedestal = hist->GetBinCenter(maxbinPedestal);
        funcPedestal.SetRange(peakPedestal-4,peakPedestal+4);
        funcPedestal.SetParameter(1,peakPedestal);
        //fit needs L option to allow empty bins in between that are due to the discrete nature of the ADC samples
        if(hist->Fit(&funcPedestal,"LQR")==0)  //check if fit failed
        {
          pedestal=funcPedestal.GetParameter(1);
        }
      }

      outputFile<<channel<<","<<pedestal<<",-1,-1"<<std::endl;  //write to DB text file

      if(!_invalidChannels.count(channel)) //ignore channels that don't exist
      {
        if(pedestal<0) ++_failedPedestals;
      }
    }

    outputFile.close();

    if(_failedPedestals) mf::LogError("CrvPedestalFinder") << "Found " << _failedPedestals << " channels for which no pedestal could be found." << std::endl;
  }

  void CrvPedestalFinder::analyze(const art::Event& event)
  {
    art::Handle<CrvDigiCollection> crvDigiCollection;
    if(!event.getByLabel(_crvDigiModuleLabel,(_useNZS?"NZS":""),crvDigiCollection)) return;

    if(_first)
    {
      auto const& channelMap = _channelMap_h.get(event.id());
      for(size_t channel=0; channel<_pedestalHists.size(); ++channel)
      {
        if(!channelMap.onlineExists(channel)) _invalidChannels.insert(channel);
      }
      _first=false;
    }

    for(size_t i=0; i<crvDigiCollection->size(); ++i)
    {
      const CrvDigi &digi = crvDigiCollection->at(i);
      const std::vector<int16_t> &ADCs = digi.GetADCs();
      size_t channel = digi.GetScintillatorBarIndex().asUint()*CRVId::nChanPerBar + digi.GetSiPMNumber();

      auto hist = _pedestalHists.at(channel);

      if(_useNZS)
      {
        //we don't have any NZS data yet, so this part couldn't be tested, yet
        auto minmaxTest = std::minmax_element(ADCs.begin(),ADCs.end());
        if(*minmaxTest.second-*minmaxTest.first>_maxADCspread) continue;  //ignore waveforms that fluctuate too much.
                                                                          //they probably contain a signal or noise pulse

        for(size_t j=0; j<ADCs.size(); ++j)
        {
          hist->Fill(ADCs[j]);
        }
      }
      else
      {
        //pulse selection and pedestal adjustment from the reco pulse finder

        //check if two consecutive digis are continuations of each other
        //these digis are not used since their pedestals cannot be determined precisely.
        //(digis are ordered by time in each channel)
        auto continues = [](const CrvDigi &digi, const CrvDigi &nextDigi)
        {
          return digi.GetScintillatorBarIndex()==nextDigi.GetScintillatorBarIndex() &&
                 digi.GetSiPMNumber()==nextDigi.GetSiPMNumber() &&
                 digi.GetStartTDC()+digi.GetADCs().size()==nextDigi.GetStartTDC();
        };

        //check if the current digi is a continuation of the previous digi
        if(i>0 && continues(crvDigiCollection->at(i-1),digi)) continue;
        //check if the next digi is a continuation of the current digi
        if(i+1<crvDigiCollection->size() && continues(digi,crvDigiCollection->at(i+1))) continue;

        //get a more precise pedestal using the average of waveform sample 0
        //and the 8th sample after the peak (configurable - other samples can be used as well)
        //only consider waveforms where the peak sits at sample 2 or 3 (configurable - other samples can be used as well)
        //the samples after the peak need to be corrected for their undershoot, which depends on the pulse height.
        //the undershoot value (as a fraction of the peak height) is found from an average single PE waveform.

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
        float pedestal = std::accumulate(samples.begin(),samples.end(), 0.0)/samples.size();  //find the average of the corrected samples

        //ignore pulses that are odd-shaped with a higher than usual tail
        if(ADCpeakPos+6<ADCs.size() && *ADCpeak>pedestal)
        {
          auto maxTailHeight=std::max_element(ADCs.begin()+ADCpeakPos+4,ADCs.begin()+ADCpeakPos+7);  //maximum of 4th,5th,6th sample after peak
          float tailRatio=(*maxTailHeight-pedestal)/(*ADCpeak-pedestal);
          if(tailRatio>_pedestalAdjustmentMaxTailRatio) continue;  //tail ratio exceeds the maximum
        }
        else continue;  //ignore this pulse, since the tail ratio cannot even be calculated

        if(*ADCpeak-pedestal<_minADCdifference) continue; //this cut removes long baseline fluctuations that crossed the trigger threshold

        hist->Fill(pedestal);
      }
    }
  }

} // end namespace mu2e

using mu2e::CrvPedestalFinder;
DEFINE_ART_MODULE(CrvPedestalFinder)
