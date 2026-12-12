//
// A module that finds the pedestals and calibration constants for Crv channels.
// This module must be run together with the CrvRecoPulsesFinder module.
// See e.g. PassN/CRV/CrvCalibration_extracted.fcl for the required reco pulse finder settings.
//
// Original Author: Ralf Ehrlich

#include "Offline/CosmicRayShieldGeom/inc/CosmicRayShield.hh"
#include "Offline/CRVConditions/inc/CRVOrdinal.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/CrvRecoPulse.hh"
#include "Offline/DataProducts/inc/CRVId.hh"

#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"

#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <TMath.h>
#include <TH1F.h>
#include <TF1.h>
#include <TSpectrum.h>

namespace mu2e
{
  class CrvCalibration : public art::EDAnalyzer
  {

    public:
    struct Config
    {
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      fhicl::Atom<std::string> crvRecoPulsesModuleLabel{Name("crvRecoPulsesModuleLabel"), Comment("module label of the input CrvRecoPulses")};
      fhicl::Atom<bool>        useNZS{Name("useNZS"), Comment("use NZS data"), false};
      fhicl::Atom<int>         histBinsPedestal{Name("histBinsPedestal"), Comment("pedestal histogram bins"), 2000};
      fhicl::Atom<int>         histBinsPulseArea{Name("histBinsPulseArea"), Comment("pulseArea histogram bins"), 300};
      fhicl::Atom<int>         histBinsPulseHeight{Name("histBinsPulseHeight"), Comment("pulseHeight histogram bins"), 300};
      fhicl::Atom<double>      histMinPedestal{Name("histMinPedestal"), Comment("start range of pedestal histogram"), 1950.0};
      fhicl::Atom<double>      histMaxPedestal{Name("histMaxPedestal"), Comment("end range of pedestal histogram"), 2150.0};
      fhicl::Atom<double>      histMaxPulseArea{Name("histMaxPulseArea"), Comment("end range of pulseArea histogram"), 3000.0};
      fhicl::Atom<double>      histMaxPulseHeight{Name("histMaxPulseHeight"), Comment("end range of pulseArea histogram"), 150.0};
      fhicl::Atom<double>      fitRangeStart{Name("fitRangeStart"), Comment("low end of the 1PE fit range as fraction of peak"), 0.8};
      fhicl::Atom<double>      fitRangeEnd{Name("fitRangeEnd"), Comment("high end of the 1PE fit range as fraction of peak"), 1.2};
      fhicl::Atom<bool>        use2PE1PEdifference{Name("use2PE1PEdifference"), Comment("use the 2PE-1PE difference as calib constant"), false}; //removes impact of pedestal offsets, but returns unstable results
      fhicl::Atom<double>      fitRangeStart2PE{Name("fitRangeStart2PE"), Comment("low end of the 2PE fit range as fraction of peak"), 0.9};
      fhicl::Atom<double>      fitRangeEnd2PE{Name("fitRangeEnd2PE"), Comment("high end of the 2PE fit range as fraction of peak"), 1.1};
      fhicl::Atom<double>      minPeakPulseArea{Name("minPeakPulseArea"), Comment("minimum accepted 1PE peak for pulseArea histogram"), 280.0};
      fhicl::Atom<double>      minPeakPulseHeight{Name("minPeakPulseHeight"), Comment("minimum accepted 1PE peak for pulseHeight histogram"), 10.0};
      fhicl::Atom<int>         minHistEntries{Name("minHistEntries"), Comment("minimum number of entries required for a fit"), 100};
      fhicl::Atom<int>         spectrumNPeaks{Name("spectrumNPeaks"), Comment("maximum number of peaks searched by TSpectrum"), 100};
      fhicl::Atom<double>      spectrumPeakSigma{Name("spectrumPeakSigma"), Comment("TSpectrum search parameter sigma"), 4.0};
      fhicl::Atom<double>      spectrumPeakThreshold{Name("spectrumPeakThreshold"), Comment("TSpectrum search parameter threshold"), 0.01};
      fhicl::Atom<double>      maxFitDifferencePulseArea{Name("maxFitDifferencePulseArea"),
                                   Comment("maximum difference between the TSpectrum peak and the fitted peak (for pulse areas). Indicates fit problems."), 80.0};
      fhicl::Atom<double>      maxFitDifferencePulseHeight{Name("maxFitDifferencePulseHeight"),
                                   Comment("maximum difference between the TSpectrum peak and the fitted peak (for pulse heights). Indicates fit problems."), 3.0};
      fhicl::Atom<std::string> tmpDBfileName{Name("tmpDBfileName"), Comment("name of the tmp. DB file name for the pedestals")};
    };

    typedef art::EDAnalyzer::Table<Config> Parameters;

    explicit CrvCalibration(const Parameters& config);
    void analyze(const art::Event& e);
    void beginRun(const art::Run&);
    void endJob();
    bool Find1PEpeak(TH1F *hist, TSpectrum &spectrum, TF1 &function, double &OnePEpeak, double minPeak, double maxFitDifference);
    bool Find2PEpeak(TH1F *hist, TF1 &function2PE, double OnePEpeak, double &TwoPEpeak);
    void CheckRecoPulses(const art::Event &event, const art::Handle<CrvRecoPulseCollection> &crvRecoPulseCollection);

    private:
    std::string        _crvRecoPulsesModuleLabel;
    bool               _useNZS;
    int                _histBinsPedestal, _histBinsPulseArea, _histBinsPulseHeight;
    double             _histMinPedestal, _histMaxPedestal, _histMaxPulseArea, _histMaxPulseHeight;
    double             _fitRangeStart, _fitRangeEnd;
    bool               _use2PE1PEdifference;
    double             _fitRangeStart2PE, _fitRangeEnd2PE;
    int                _minHistEntries;
    double             _minPeakPulseArea, _minPeakPulseHeight;
    int                _spectrumNPeaks;
    double             _spectrumPeakSigma;
    double             _spectrumPeakThreshold;
    double             _maxFitDifferencePulseArea, _maxFitDifferencePulseHeight;
    std::string        _tmpDBfileName;
    std::vector<TH1F*> _pedestalHists;
    std::vector<TH1F*> _calibHistsPulseArea;
    std::vector<TH1F*> _calibHistsPulseHeight;
    bool               _first{true};

    mu2e::ProditionsHandle<mu2e::CRVOrdinal> _channelMap_h;
    std::unordered_set<size_t>               _invalidChannels;
    int                                      _failedPedestal{0};
    int                                      _failedCalibHeight{0};
    int                                      _failedCalibArea{0};

    art::ProcessHistoryID                    _lastProcessHistoryID;
  };


  CrvCalibration::CrvCalibration(const Parameters& conf) :
    art::EDAnalyzer(conf),
    _crvRecoPulsesModuleLabel(conf().crvRecoPulsesModuleLabel()),
    _useNZS(conf().useNZS()),
    _histBinsPedestal(conf().histBinsPedestal()),
    _histBinsPulseArea(conf().histBinsPulseArea()),
    _histBinsPulseHeight(conf().histBinsPulseHeight()),
    _histMinPedestal(conf().histMinPedestal()),
    _histMaxPedestal(conf().histMaxPedestal()),
    _histMaxPulseArea(conf().histMaxPulseArea()),
    _histMaxPulseHeight(conf().histMaxPulseHeight()),
    _fitRangeStart(conf().fitRangeStart()),
    _fitRangeEnd(conf().fitRangeEnd()),
    _use2PE1PEdifference(conf().use2PE1PEdifference()),
    _fitRangeStart2PE(conf().fitRangeStart2PE()),
    _fitRangeEnd2PE(conf().fitRangeEnd2PE()),
    _minHistEntries(conf().minHistEntries()),
    _minPeakPulseArea(conf().minPeakPulseArea()),
    _minPeakPulseHeight(conf().minPeakPulseHeight()),
    _spectrumNPeaks(conf().spectrumNPeaks()),
    _spectrumPeakSigma(conf().spectrumPeakSigma()),
    _spectrumPeakThreshold(conf().spectrumPeakThreshold()),
    _maxFitDifferencePulseArea(conf().maxFitDifferencePulseArea()),
    _maxFitDifferencePulseHeight(conf().maxFitDifferencePulseHeight()),
    _tmpDBfileName(conf().tmpDBfileName())
  {
  }

  void CrvCalibration::beginRun(const art::Run&)
  {
    if(_calibHistsPulseArea.size()>0) return;  //don't initialize again for additional runs

    GeomHandle<CosmicRayShield> CRS;
    const std::vector<std::shared_ptr<CRSScintillatorBar> > &counters = CRS->getAllCRSScintillatorBars();
    _pedestalHists.reserve(counters.size()*CRVId::nChanPerBar);
    _calibHistsPulseArea.reserve(counters.size()*CRVId::nChanPerBar);
    _calibHistsPulseHeight.reserve(counters.size()*CRVId::nChanPerBar);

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
        _calibHistsPulseArea.emplace_back(tfs->make<TH1F>(Form("crvCalibrationHistPulseArea_%lu",channelIndex),
                                                          Form("crvCalibrationHistPulseArea_%lu",channelIndex),
                                                          _histBinsPulseArea,0,_histMaxPulseArea));
        _calibHistsPulseHeight.emplace_back(tfs->make<TH1F>(Form("crvCalibrationHistPulseHeight_%lu",channelIndex),
                                                            Form("crvCalibrationHistPulseHeight_%lu",channelIndex),
                                                            _histBinsPulseHeight,0,_histMaxPulseHeight));
      }
    }
  }

  void CrvCalibration::endJob()
  {
    TF1 funcPedestal("pedestal", "gaus");
    TF1 function("calibPeak1PE","gaus");
    TF1 function2PE("calibPeak2PE","gaus");
    TSpectrum spectrum(_spectrumNPeaks);

    std::ofstream outputFile;
    outputFile.open(_tmpDBfileName);
    if(!outputFile.is_open()) throw cet::exception("CRVCALIB") << "Couldn't create output txt file " << _tmpDBfileName << ".";
    outputFile<<"TABLE CRVSiPM"<<std::endl;
    outputFile<<"#channel,pedestal,calibPulseHeight,calibPulseArea"<<std::endl;

    for(size_t channel=0; channel<_pedestalHists.size(); ++channel)
    {
      TH1F *hist;
      double pedestal=-1;  //real pedestals are always positive
      double calibValue[2]={-1,-1}; //read calibration constants are always positive

      //histogram for pedestal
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

      //histograms with pulse height calibration (0) and pulse area calibration (1)
      for(int i=0; i<2; ++i)
      {
        if(i==1) hist=_calibHistsPulseArea.at(channel);
        else hist=_calibHistsPulseHeight.at(channel);

        double OnePEpeak=-1;
        if(!Find1PEpeak(hist, spectrum, function, OnePEpeak, (i==0?_minPeakPulseHeight:_minPeakPulseArea), (i==0?_maxFitDifferencePulseHeight:_maxFitDifferencePulseArea))) continue;
        if(_use2PE1PEdifference)
        {
          double TwoPEpeak=-1;
          if(!Find2PEpeak(hist, function2PE, OnePEpeak, TwoPEpeak)) continue;
          calibValue[i]=TwoPEpeak-OnePEpeak;
        }
        else calibValue[i]=OnePEpeak;
      }

      outputFile<<channel<<","<<pedestal<<","<<calibValue[0]<<","<<calibValue[1]<<std::endl;  //write to DB text file

      if(!_invalidChannels.count(channel)) //ignore channels that don't exist
      {
        if(pedestal<0) ++_failedPedestal;
        if(calibValue[0]<0) ++_failedCalibHeight;
        if(calibValue[1]<0) ++_failedCalibArea;
      }
    }

    outputFile.close();

    if(_failedPedestal) mf::LogError("CrvCalibration") << "Found " << _failedPedestal << " channels for which no pedestal could be found." << std::endl;
    if(_failedCalibHeight) mf::LogError("CrvCalibration") << "Found " << _failedCalibHeight << " channels for which no height calibration constant could be found." << std::endl;
    if(_failedCalibArea) mf::LogError("CrvCalibration") << "Found " << _failedCalibArea << " channels for which no area calibration constant could be found." << std::endl;
  }

  void CrvCalibration::analyze(const art::Event& event)
  {
    art::Handle<CrvRecoPulseCollection> crvRecoPulseCollection;
    if(!event.getByLabel(_crvRecoPulsesModuleLabel,(_useNZS?"NZS":""),crvRecoPulseCollection)) return;

    //find the invalid channels from first event
    //need to assume that this list stays constant over the entire run
    if(_first)
    {
      _first=false;
      auto const& channelMap = _channelMap_h.get(event.id());
      for(size_t channel=0; channel<_pedestalHists.size(); ++channel)
      {
        if(!channelMap.onlineExists(channel)) _invalidChannels.insert(channel);
      }
    }

    if(event.processHistoryID()!=_lastProcessHistoryID) CheckRecoPulses(event,crvRecoPulseCollection);  //reco pulses could come from several processes

    for(auto iter=crvRecoPulseCollection->begin(); iter!=crvRecoPulseCollection->end(); ++iter)
    {
      //only use the first pulse of a waveform
      if(iter->GetSequenceIndex()>0) continue;
      //check for any error flags, but ignore calibration flags
      auto flags = iter->GetRecoPulseFlags();
      if(flags.test(CrvRecoPulseFlagEnums::failedFit)) continue;

      int barIndex = iter->GetScintillatorBarIndex().asInt();
      int SiPM = iter->GetSiPMNumber();
      int channelIndex=barIndex*CRVId::nChanPerBar+SiPM;

      _pedestalHists.at(channelIndex)->Fill(iter->GetPedestal());
      _calibHistsPulseArea.at(channelIndex)->Fill(iter->GetPulseBeta()*iter->GetPulseHeight()*TMath::E());
      _calibHistsPulseHeight.at(channelIndex)->Fill(iter->GetPulseHeight());
    }
  }

  bool CrvCalibration::Find1PEpeak(TH1F *hist, TSpectrum &spectrum, TF1 &function, double &OnePEpeak, double minPeak, double maxFitDifference)
  {
    if(hist->GetEntries()<_minHistEntries) return false; //not enough data

    int nPeaks = spectrum.Search(hist,_spectrumPeakSigma,"nodraw",_spectrumPeakThreshold);
    if(nPeaks<=0) return false;

    //peaks are returned sorted by Y
    //from our long-time experience:
    //-1PE peak is either the highest peak or second highest peak
    //-if the 1PE peak is the second highest, then the highest peak comes from the baseline
    //-the peak from the baseline is always below the minPeak threshold, while the 1PE peak is not
    //-the minPeak threshold may have to be adjusted for non-standard bias voltages
    double *peaksX = spectrum.GetPositionX();
    double x=peaksX[0];
    if(x<minPeak)
    {
      if(nPeaks==1) return false;
      x=peaksX[1];
      if(x<minPeak) return false;
    }

    if(hist->FindBin(x*_fitRangeStart)==hist->FindBin(x*_fitRangeEnd)) return false; //fit range start/end are in the same bin
    function.SetRange(x*_fitRangeStart,x*_fitRangeEnd);
    function.SetParameter(1,x);
    hist->Fit(&function, "QR");
    OnePEpeak = function.GetParameter(1);

    if(fabs(OnePEpeak-x)>maxFitDifference) return false;
    if(OnePEpeak<minPeak) return false;
    return true;
  }

  bool CrvCalibration::Find2PEpeak(TH1F *hist, TF1 &function2PE, double OnePEpeak, double &TwoPEpeak)
  {
    if(hist->GetEntries()<_minHistEntries) return false; //not enough data

    if(OnePEpeak<=0) return false;  //no valid 1PE peak

    hist->GetXaxis()->SetRangeUser(2.0*OnePEpeak*_fitRangeStart2PE,2.0*OnePEpeak*_fitRangeEnd2PE);
    float x = hist->GetBinCenter(hist->GetMaximumBin());
    hist->GetXaxis()->SetRange(0,0); //UnZoom()

    function2PE.SetRange(x*_fitRangeStart2PE,x*_fitRangeEnd2PE);
    function2PE.SetParameter(1,x);
    hist->Fit(&function2PE, "QR");
    TwoPEpeak = function2PE.GetParameter(1);

    if(TwoPEpeak<x*_fitRangeStart2PE || TwoPEpeak>x*_fitRangeEnd2PE) return false;
    return true;
  }

  void CrvCalibration::CheckRecoPulses(const art::Event &event, const art::Handle<CrvRecoPulseCollection> &crvRecoPulseCollection)
  {
    _lastProcessHistoryID = event.processHistoryID();

    const auto *provenance = crvRecoPulseCollection.provenance();
    bool pedestalAdjustment = provenance->parameterSet().get<bool>("pedestalAdjustment",false);

    if(!pedestalAdjustment)
    {
      throw cet::exception("CRVCALIB")<<"Tried to find the value of the pedestalAdjustment option for "<<provenance->moduleLabel()
                                      <<" (process name: "<<provenance->processName()<<") that produced the CrvRecoPulses.\n"
                                      <<"Either the information was not found or the option was set to false.\n"
                                      <<"It needs to be set to true for CrvRecoPulses that are used in this CrvCalibration module.\n";
    }
  }

} // end namespace mu2e

using mu2e::CrvCalibration;
DEFINE_ART_MODULE(CrvCalibration)
