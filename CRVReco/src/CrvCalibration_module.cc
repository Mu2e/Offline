//
// A module that finds the pedestals and calibration constants for Crv channels.
// This module must be run together with the CrvRecoPulsesFinder module.
// See e.g. PassN/CRV/CrvCalibration_extracted.fcl for the required reco pulse finder settings.
//
// Original Author: Ralf Ehrlich

#include "Offline/CosmicRayShieldGeom/inc/CosmicRayShield.hh"
#include "Offline/CRVConditions/inc/CRVDigitizationPeriod.hh"
#include "Offline/CRVConditions/inc/CRVOrdinal.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/CrvDigi.hh"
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

#include <algorithm>
#include <cmath>
#include <fstream>
#include <optional>
#include <unordered_set>
#include <vector>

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
      fhicl::Atom<std::string> crvDigiModuleLabel{Name("crvDigiModuleLabel"), Comment("module label for CrvDigis for dark count rate")};
      fhicl::Atom<bool>        useNZS{Name("useNZS"), Comment("use NZS data"), false};
      fhicl::Atom<int>         histBinsPedestal{Name("histBinsPedestal"), Comment("pedestal histogram bins"), 2000};
      fhicl::Atom<int>         histBinsPulseArea{Name("histBinsPulseArea"), Comment("pulseArea histogram bins"), 300};
      fhicl::Atom<int>         histBinsPulseHeight{Name("histBinsPulseHeight"), Comment("pulseHeight histogram bins"), 300};
      fhicl::Atom<int>         histBinsADC{Name("histBinsADC"), Comment("max ADC histogram bins for dark counts"), 4096};
      fhicl::Atom<double>      histMinPedestal{Name("histMinPedestal"), Comment("start range of pedestal histogram"), 1950.0};
      fhicl::Atom<double>      histMaxPedestal{Name("histMaxPedestal"), Comment("end range of pedestal histogram"), 2150.0};
      fhicl::Atom<double>      histMaxPulseArea{Name("histMaxPulseArea"), Comment("end range of pulseArea histogram"), 3000.0};
      fhicl::Atom<double>      histMaxPulseHeight{Name("histMaxPulseHeight"), Comment("end range of pulseArea histogram"), 150.0};
      fhicl::Atom<double>      histMaxADC{Name("histMaxADC"), Comment("end range of ADC histogram for dark counts"), 4095};  //bins will go from -0.5 ... 4095.5
      fhicl::Atom<double>      fitRangeStart{Name("fitRangeStart"), Comment("low end of the 1PE fit range as fraction of peak"), 0.8};
      fhicl::Atom<double>      fitRangeEnd{Name("fitRangeEnd"), Comment("high end of the 1PE fit range as fraction of peak"), 1.2};
      fhicl::Atom<bool>        use2PE1PEdifference{Name("use2PE1PEdifference"),
                                 Comment("use the 2PE-1PE difference as calib constant"), false}; //removes impact of pedestal offsets, but returns unstable results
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
      fhicl::Atom<int>         darkCountInitialEvents{Name("darkCountInitialEvents"),
                                 Comment("number of events to find the time window so that the end regions can be ignored"),
                                 1000};  //the start and end samples usually show some anomalies depending on the trigger mechanism
      fhicl::Atom<double>      darkCountCutoff1{Name("darkCountCutoff1"),
                                 Comment("fraction of 1PE used as 1PE cutoff in the pulse height calib histograms (for dark count rate and cross talk)"),
                                 0.65};
      fhicl::Atom<double>      darkCountCutoff2{Name("darkCountCutoff2"),
                                 Comment("fraction of 1PE used as 1PE cutoff in the max ADC histograms (for dark count rate and cross talk)"),
                                 0.80};
      fhicl::Atom<double>      darkCountCutoff3{Name("darkCountCutoff3"),
                                 Comment("multiple of 1PE used as 2PE cutoff in the pulse height calib hists and max ADC hists (for dark count rate and cross talk)"),
                                 1.50};
      fhicl::Atom<int>         nSamplesForDarkCountCorrection{Name("nSamplesForDarkCountCorrection"),
                                 Comment("number of samples in a 12-sample digi in which a second dark count could be hidden"), 10};
      fhicl::Atom<int>         nSamplesForCrossTalkCorrection{Name("nSamplesForCrossTalkCorrection"),
                                 Comment("number of samples in which a second dark count could be merged into the primary dark count to appear as 2PE dark count"), 2};
      fhicl::Atom<std::string> tmpDBcalibFileName{Name("tmpDBcalibFileName"), Comment("name of the tmp. DB file name for the calibration constants and pedestals")};
      fhicl::Atom<std::string> tmpDBinfoFileName{Name("tmpDBinfoFileName"), Comment("name of the tmp. DB file name for the dark count rate and cross talk")};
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
    std::string        _crvDigiModuleLabel;
    bool               _useNZS;
    int                _histBinsPedestal, _histBinsPulseArea, _histBinsPulseHeight, _histBinsADC;
    double             _histMinPedestal, _histMaxPedestal, _histMaxPulseArea, _histMaxPulseHeight, _histMaxADC;
    double             _fitRangeStart, _fitRangeEnd;
    bool               _use2PE1PEdifference;
    double             _fitRangeStart2PE, _fitRangeEnd2PE;
    int                _minHistEntries;
    double             _minPeakPulseArea, _minPeakPulseHeight;
    int                _spectrumNPeaks;
    double             _spectrumPeakSigma;
    double             _spectrumPeakThreshold;
    double             _maxFitDifferencePulseArea, _maxFitDifferencePulseHeight;
    long               _darkCountInitialEvents;
    double             _darkCountCutoff1, _darkCountCutoff2, _darkCountCutoff3;
    int                _nSamplesForDarkCountCorrection;
    int                _nSamplesForCrossTalkCorrection;
    std::string        _tmpDBcalibFileName;
    std::string        _tmpDBinfoFileName;
    std::vector<TH1F*> _pedestalHists;
    std::vector<TH1F*> _calibHistsPulseArea;
    std::vector<TH1F*> _calibHistsPulseHeight;
    std::vector<TH1F*> _maxADCHists;
    std::optional<uint16_t> _minTdc, _maxTdc;
    std::optional<uint16_t> _minTdcShortened, _maxTdcShortened;
    std::vector<double>     _ratiosPulseHeightMaxADC_sum;
    std::vector<int>        _ratiosPulseHeightMaxADC_count;
    bool               _first{true};
    long               _nEventsInitial{0}, _nEvents{0};
    size_t             _maxWaveformSamples{0};

    mu2e::ProditionsHandle<mu2e::CRVOrdinal> _channelMap_h;
    std::unordered_set<size_t>               _invalidChannels;
    int                                      _failedPedestal{0};
    int                                      _failedCalibHeight{0};
    int                                      _failedCalibArea{0};
    int                                      _failedDarkCountRate{0};
    int                                      _failedCrossTalkProb{0};

    art::ProcessHistoryID                    _lastProcessHistoryID;
  };


  CrvCalibration::CrvCalibration(const Parameters& conf) :
    art::EDAnalyzer(conf),
    _crvRecoPulsesModuleLabel(conf().crvRecoPulsesModuleLabel()),
    _crvDigiModuleLabel(conf().crvDigiModuleLabel()),
    _useNZS(conf().useNZS()),
    _histBinsPedestal(conf().histBinsPedestal()),
    _histBinsPulseArea(conf().histBinsPulseArea()),
    _histBinsPulseHeight(conf().histBinsPulseHeight()),
    _histBinsADC(conf().histBinsADC()),
    _histMinPedestal(conf().histMinPedestal()),
    _histMaxPedestal(conf().histMaxPedestal()),
    _histMaxPulseArea(conf().histMaxPulseArea()),
    _histMaxPulseHeight(conf().histMaxPulseHeight()),
    _histMaxADC(conf().histMaxADC()),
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
    _darkCountInitialEvents(conf().darkCountInitialEvents()),
    _darkCountCutoff1(conf().darkCountCutoff1()),
    _darkCountCutoff2(conf().darkCountCutoff2()),
    _darkCountCutoff3(conf().darkCountCutoff3()),
    _nSamplesForDarkCountCorrection(conf().nSamplesForDarkCountCorrection()),
    _nSamplesForCrossTalkCorrection(conf().nSamplesForCrossTalkCorrection()),
    _tmpDBcalibFileName(conf().tmpDBcalibFileName()),
    _tmpDBinfoFileName(conf().tmpDBinfoFileName())
  {
    if(_darkCountInitialEvents<=0) throw cet::exception("CRVCALIB") << "darkCountInitialEvents must be > 0";
  }

  void CrvCalibration::beginRun(const art::Run&)
  {
    if(_calibHistsPulseArea.size()>0) return;  //don't initialize again for additional runs

    GeomHandle<CosmicRayShield> CRS;
    const std::vector<std::shared_ptr<CRSScintillatorBar> > &counters = CRS->getAllCRSScintillatorBars();
    _pedestalHists.reserve(counters.size()*CRVId::nChanPerBar);
    _calibHistsPulseArea.reserve(counters.size()*CRVId::nChanPerBar);
    _calibHistsPulseHeight.reserve(counters.size()*CRVId::nChanPerBar);
    _maxADCHists.reserve(counters.size()*CRVId::nChanPerBar);
    _ratiosPulseHeightMaxADC_sum.resize(counters.size()*CRVId::nChanPerBar);
    _ratiosPulseHeightMaxADC_count.resize(counters.size()*CRVId::nChanPerBar);

    art::ServiceHandle<art::TFileService> tfs;
    art::TFileDirectory dirPedestal    = tfs->mkdir("pedestal");
    art::TFileDirectory dirPulseArea   = tfs->mkdir("pulseArea");
    art::TFileDirectory dirPulseHeight = tfs->mkdir("pulseHeight");
    art::TFileDirectory dirMaxADC      = tfs->mkdir("maxADC");
    for(size_t barIndex=0; barIndex<counters.size(); ++barIndex)
    {
      for(size_t SiPM=0; SiPM<CRVId::nChanPerBar; ++SiPM)
      {
        //produce histograms also for non-existing channels to get a continuously running index
        size_t channelIndex=barIndex*CRVId::nChanPerBar + SiPM;
        _pedestalHists.emplace_back(dirPedestal.make<TH1F>(Form("crvPedestalHist_%lu",channelIndex),
                                                           Form("crvPedestalHist_%lu",channelIndex),
                                                           _histBinsPedestal,_histMinPedestal,_histMaxPedestal));
        _calibHistsPulseArea.emplace_back(dirPulseArea.make<TH1F>(Form("crvCalibrationHistPulseArea_%lu",channelIndex),
                                                                  Form("crvCalibrationHistPulseArea_%lu",channelIndex),
                                                                  _histBinsPulseArea,0,_histMaxPulseArea));
        _calibHistsPulseHeight.emplace_back(dirPulseHeight.make<TH1F>(Form("crvCalibrationHistPulseHeight_%lu",channelIndex),
                                                                      Form("crvCalibrationHistPulseHeight_%lu",channelIndex),
                                                                      _histBinsPulseHeight,0,_histMaxPulseHeight));
        _maxADCHists.emplace_back(dirMaxADC.make<TH1F>(Form("crvMaxADCHist_%lu",channelIndex),
                                                       Form("crvMaxADCHist_%lu",channelIndex),
                                                       _histBinsADC,-0.5,_histMaxADC+0.5));
        _ratiosPulseHeightMaxADC_sum.at(channelIndex)=0.0;
        _ratiosPulseHeightMaxADC_count.at(channelIndex)=0;
      }
    }
  }

  void CrvCalibration::endJob()
  {
    TF1 funcPedestal("pedestal", "gaus");
    TF1 function("calibPeak1PE","gaus");
    TF1 function2PE("calibPeak2PE","gaus");
    TSpectrum spectrum(_spectrumNPeaks);

    double timeWindow = (_minTdc && _maxTdc) ? (_maxTdc.value()-_minTdc.value()+1)*CRVDigitizationPeriod : 0;
    double timeWindowShortened = (_minTdcShortened && _maxTdcShortened) ? (_maxTdcShortened.value()-_minTdcShortened.value()+1)*CRVDigitizationPeriod : 0;
    mf::LogInfo("CrvCalibration") << "Found a time window of " << timeWindow << " ns based on the start times of the CrvDigis. "
                                  << "The dark count rate is based on a time window shortened at the start and end by one full ZS waveform of "
                                  << _maxWaveformSamples << " samples: " << timeWindowShortened << " ns." << std::endl;

    if(_nEventsInitial<_darkCountInitialEvents) mf::LogWarning("CrvCalibration") << "Fewer events than the required initial events to set the time window were found. "
                                                                                 << "Consider reducing the number of initial events."<<std::endl;
    if(_nEvents==0) mf::LogWarning("CrvCalibration") << "No events beyond the initial events to set the time window were found. "
                                                     << "Consider reducing the number of initial events."<<std::endl;

    std::ofstream outputCalibFile, outputInfoFile;
    outputCalibFile.open(_tmpDBcalibFileName);
    outputInfoFile.open(_tmpDBinfoFileName);
    if(!outputCalibFile.is_open()) throw cet::exception("CRVCALIB") << "Couldn't create calib output txt file " << _tmpDBcalibFileName << ".";
    if(!outputInfoFile.is_open()) throw cet::exception("CRVCALIB") << "Couldn't create info output txt file " << _tmpDBinfoFileName << ".";
    outputCalibFile<<"TABLE CRVSiPM"<<std::endl;
    outputCalibFile<<"#channel,pedestal,calibPulseHeight,calibPulseArea"<<std::endl;
    outputInfoFile<<"TABLE CRVInfo"<<std::endl;
    outputInfoFile<<"#channel,darkCountRate [kHz],crossTalkProb"<<std::endl;

    const int minNumberOfEntries = 100;

    for(size_t channel=0; channel<_pedestalHists.size(); ++channel)
    {
      double pedestal=-1;  //real pedestals are always positive
      double calibValue[2]={-1,-1}; //read calibration constants are always positive

      //histogram for pedestal
      TH1F *pedestalHist=_pedestalHists.at(channel);
      if(pedestalHist->Integral(1,pedestalHist->GetNbinsX())>=minNumberOfEntries) //need a minimum number of entries to find the pedestal
      {
        int maxbinPedestal = pedestalHist->GetMaximumBin();
        double peakPedestal = pedestalHist->GetBinCenter(maxbinPedestal);
        funcPedestal.SetRange(peakPedestal-4,peakPedestal+4);
        funcPedestal.SetParameter(1,peakPedestal);
        //fit needs L option to allow empty bins in between that are due to the discrete nature of the ADC samples
        if(pedestalHist->Fit(&funcPedestal,"LQR")==0)  //check if fit failed
        {
          pedestal=funcPedestal.GetParameter(1);
        }
      }

      //histograms with pulse height calibration (0) and pulse area calibration (1)
      for(int i=0; i<2; ++i)
      {
        TH1F *calibHist;
        if(i==1) calibHist=_calibHistsPulseArea.at(channel);
        else calibHist=_calibHistsPulseHeight.at(channel);

        double OnePEpeak=-1;
        if(!Find1PEpeak(calibHist, spectrum, function, OnePEpeak, (i==0?_minPeakPulseHeight:_minPeakPulseArea), (i==0?_maxFitDifferencePulseHeight:_maxFitDifferencePulseArea))) continue;
        if(_use2PE1PEdifference)
        {
          double TwoPEpeak=-1;
          if(!Find2PEpeak(calibHist, function2PE, OnePEpeak, TwoPEpeak)) continue;
          calibValue[i]=TwoPEpeak-OnePEpeak;
        }
        else calibValue[i]=OnePEpeak;
      }

      outputCalibFile<<channel<<","<<pedestal<<","<<calibValue[0]<<","<<calibValue[1]<<std::endl;  //write to DB text file

      //for the dark count rate and cross talk probability, the pulse height calib hists (cleaner than the pulse area calib hists) and the max ADC hists are used
      //there are several ranges in these histograms
      // *pulse height calib hists:
      //    1PE range between darkCountCutoff1 (0.65PE) and darkCountCutoff3 (1.5PE):
      //        there is too much noise below 0.65PE, but the range below 0.65PE wouldn't contribute much to the 1PE dark counts,
      //        so that it is a good compromise to make a cut at this point.
      //        a fraction of the dark counts gets filtered by the reco pulse finder, so that it cannot be used directly for the calculation of the dark count rate.
      //    >=2PE range above darkCountCutoff3 (1.5PE / midpoint between 1PE and 2PE peaks):
      //        a *different* fraction of the dark counts gets filtered by the reco pulse finder, so that it cannot be used directly for the calculation
      //        of the dark count rate and also not for the cross talk probability (which would require that both filter fractions are equal).
      // *max ADC hists:
      //    1PE range between darkCountCutoff2 (0.8PE) and darkCountCutoff3 (1.5PE):
      //        there is too much noise between 0.65PE and 0.8PE for some channels and still a small noise contribution for normal channels.
      //        no dark counts get filtered, so that it could be used for the calculation of the dark count rate.
      //        however, the range below 0.8PE contributes too much to the 1PE dark counts, so that it cannot be ignored.
      //        solution: the full range between 0.65PE and 1.5PE is found by a comparison with the pulse height calib hists where the noise is filtered out.
      //        --use the range between 0.8PE and 1.5PE to find the filter fraction of the 1PE dark counts in the pulse height calib hists.
      //        --use this filter fraction to scale the range between 0.65PE and 1.5PE in the pulse height calib hists.
      //        --this gives the dark count rate for dark counts of 1PE (R_1).
      //    >=2PE range above darkCountCutoff3 (1.5PE / midpoint between 1PE and 2PE peaks):
      //        no dark counts get filtered, so that it can be used for the dark rate of dark counts of 2PE and more (R_2).
      //        the sum of both dark count rates is the total dark count rate (R_t=R_1+R_2).
      //        the cross talk probability is found by R_2/R_t
      //it is assumed that only an insignificant fraction of the remaining entries comes from non-dark counts (e.g. cosmics).

      double darkCountRate=-1;
      double crossTalkProb=-1;

      if(pedestal>=0 && calibValue[0]>0 && timeWindowShortened>0 && _nEvents>0)
      {
        TH1F *calibHist  = _calibHistsPulseHeight.at(channel);
        TH1F *maxADChist = _maxADCHists.at(channel);

        //The cutoffs of the pulse height histograms and max ADC histograms are based on the pulse height calibration constant (calibValue[0])
        //which represents the pulse height of a 1PE pulse.
        double cutoff1 = _darkCountCutoff1*calibValue[0];
        double cutoff2 = _darkCountCutoff2*calibValue[0];
        double cutoff3 = _darkCountCutoff3*calibValue[0];

        //The reco pulse height is usually a little bit higher than the maximum ADC value of a pulse due to the discrete sampling
        //The average ratio between both values is found here.
        //This ratio will be used to scale the cutoffs in the max ADC hits
        //so that the cuts in reco pulse height hits and max ADC hits both correspond to the same number of PEs.
        double cutoffRatio = 1.0;
        if(_ratiosPulseHeightMaxADC_count.at(channel)>=minNumberOfEntries)
        {
          cutoffRatio = _ratiosPulseHeightMaxADC_sum.at(channel)/_ratiosPulseHeightMaxADC_count.at(channel);
        }
        else mf::LogWarning("CrvCalibration") << "Couldn't find the ratio between reco pulse height and ADC peak for channel " << channel << ". "
                                              << "Using a ratio of 1.0 instead." << std::endl;
        //The maxADC histograms are not pedestal subtracted, so that the pedestal needs to be added to the cutoffs
        double cutoff1_inMaxADC = pedestal + cutoff1/cutoffRatio;
        double cutoff2_inMaxADC = pedestal + cutoff2/cutoffRatio;
        double cutoff3_inMaxADC = pedestal + cutoff3/cutoffRatio;

        //Find the dark count rate for dark counts of 1PE
        double darkCountRate1PE = 0.0;
        double darkCountsCutoff1 = calibHist->Integral(calibHist->GetXaxis()->FindBin(cutoff1), calibHist->GetXaxis()->FindBin(cutoff3)-1);
        double darkCountsCutoff2 = calibHist->Integral(calibHist->GetXaxis()->FindBin(cutoff2), calibHist->GetXaxis()->FindBin(cutoff3)-1);
        double darkCountsCutoff1_inMaxADC = maxADChist->Integral(maxADChist->GetXaxis()->FindBin(std::ceil(cutoff1_inMaxADC)),
                                                                 maxADChist->GetXaxis()->FindBin(std::ceil(cutoff3_inMaxADC))-1);
        double darkCountsCutoff2_inMaxADC = maxADChist->Integral(maxADChist->GetXaxis()->FindBin(std::ceil(cutoff2_inMaxADC)),
                                                                 maxADChist->GetXaxis()->FindBin(std::ceil(cutoff3_inMaxADC))-1);

        if(darkCountsCutoff2>=minNumberOfEntries && darkCountsCutoff2_inMaxADC>=minNumberOfEntries)  //require a minimum number of entries to calculate the filter fraction
                                                                                                     //otherwise use the max ADC histogram by itself
        {
          double filterFraction = darkCountsCutoff2/darkCountsCutoff2_inMaxADC;  //this filter fraction contains the adjustment for the shortened time window
          darkCountRate1PE = (darkCountsCutoff1/filterFraction)/(_nEvents*timeWindowShortened) * 1.0e6;  //in kHz  //use shortened time window and the
                                                                                                                   //number of dark counts from the pulse height hists
                                                                                                                   //adjusted by the inverse filter fraction
        }
        else
        {
          mf::LogWarning("CrvCalibration") << "Couldn't find the dark count filter fraction for channel " << channel << ". "
                                           << "Using the max ADC histogram by itself instead." << std::endl;
          darkCountRate1PE = darkCountsCutoff1_inMaxADC/(_nEvents*timeWindowShortened) * 1.0e6;  //in kHz  //use shortened time window and the
                                                                                                           //number of dark counts from the max ADC hists
        }

        //Find the dark count rate for dark counts of 2PE and more from the max ADC histograms
        double darkCountsCutoff3_inMaxADC = maxADChist->Integral(maxADChist->GetXaxis()->FindBin(std::ceil(cutoff3_inMaxADC)), maxADChist->GetNbinsX());
        double darkCountRate2PEandMore = darkCountsCutoff3_inMaxADC/(_nEvents*timeWindowShortened) * 1.0e6;  //in kHz  //use shortened time window

        //Find total dark count rate and cross talk probability
        darkCountRate = darkCountRate1PE + darkCountRate2PEandMore;
        if(darkCountRate>0) crossTalkProb = darkCountRate2PEandMore / darkCountRate;
      }

      //correction for dark count rate: single independent dark counts could happen close to each other so that they could happen in one digi.
      if(darkCountRate>0)
      {
        //assuming only digis with 12 samples are used (otherwise the fcl parameter _nSamplesForDarkCountCorrection needs to be changed)
        //first two samples are pre-trigger samples, which leaves 10 samples (i.e. T=10*12.5ns=125ns) in which a second dark count could be hidden
        //additional dark counts within T=125ns do not trigger a new digi.
        //total time measured: t_total
        //number of dark counts (=number of digis) measured within t_total: n
        //dead time: t_dead = n*T
        //active time: t_active = t_total-t_dead
        //true dark count rate: R_true = n/t_active
        //measured dark count rate: R_m = n/t_total = n/(t_active+t_dead)
        //--> R_m = n/(t_active+n*T)
        //--> R_m = R_true*t_active / (t_active+n*T)
        //--> R_m = R_true / (1+R_true*T)
        //--> R_m * (1+R_true*T) = R_true
        //--> R_m + R_m*R_true*T = R_true
        //--> R_m = R_true*(1-R_m*T)
        //--> R_m/(1-R_m*T) = R_true
        double T = CRVDigitizationPeriod*_nSamplesForDarkCountCorrection/1.0e6; //in ms to work with kHz used for the dark count rate
        if(darkCountRate*T<1.0) darkCountRate = darkCountRate/(1.0-darkCountRate*T);
      }

      //correction for cross talk: single independent dark counts could happen close to each other to make them look like a merged 2PE dark count.
      if(crossTalkProb>0 && darkCountRate>0)
      {
        //dark count rate: R
        //time interval: T
        //average number of dark counts within T after the first dark count: n_avg=R*T
        //number of dark counts: n
        //Poisson probability that n dark counts occur within T after the first dark count: P(n) = exp(-n_avg) * n_avg^n / n!
        //Poisson probability that no dark count occurs within T after the first dark count: P(n=0) = exp(-n_avg)
        //Poisson probability that >=1 dark counts occur within T after the first dark count: P(n>=1) = 1 - P(n=0) = 1 - exp(-n_avg)
        //probability of no true cross talk: 1-p_true
        //probability of no additional merged dark count that makes it look like cross talk: 1-P(n>=1)
        //probability of no measured cross talk: 1-p_m = (1-p_true)*(1-P(n>=1))
        //--> 1-p_m = (1-p_true)*exp(-n_avg)
        //--> (1-p_m)*exp(n_avg) = 1-p_true
        //--> p_true = 1-(1-p_m)*exp(n_avg) = 1-(1-p_m)*exp(R*T)
        //the time interval T during which a second independent dark count could be merged into 2PE dark count is assumed to be 2 sample periods (25ns)
        double T = CRVDigitizationPeriod*_nSamplesForCrossTalkCorrection/1.0e6; //in ms to work with kHz used for the dark count rate
        crossTalkProb = 1.0-(1.0-crossTalkProb)*exp(darkCountRate*T);
        if(crossTalkProb<0) crossTalkProb=0;
      }

      outputInfoFile<<channel<<","<<darkCountRate<<","<<crossTalkProb<<std::endl;  //write to DB text file

      if(!_invalidChannels.count(channel)) //ignore channels that don't exist
      {
        if(pedestal<0) ++_failedPedestal;
        if(calibValue[0]<0) ++_failedCalibHeight;
        if(calibValue[1]<0) ++_failedCalibArea;
        if(darkCountRate<0) ++_failedDarkCountRate;
        if(crossTalkProb<0) ++_failedCrossTalkProb;
      }
    }

    outputCalibFile.close();
    outputInfoFile.close();

    if(_failedPedestal) mf::LogError("CrvCalibration") << "Found " << _failedPedestal << " channels for which no pedestal could be found." << std::endl;
    if(_failedCalibHeight) mf::LogError("CrvCalibration") << "Found " << _failedCalibHeight << " channels for which no height calibration constant could be found." << std::endl;
    if(_failedCalibArea) mf::LogError("CrvCalibration") << "Found " << _failedCalibArea << " channels for which no area calibration constant could be found." << std::endl;
    if(_failedDarkCountRate) mf::LogError("CrvCalibration") << "Found " << _failedDarkCountRate << " channels for which no dark count rate could be found." << std::endl;
    if(_failedCrossTalkProb) mf::LogError("CrvCalibration") << "Found " << _failedCrossTalkProb << " channels for which no cross talk could be found." << std::endl;
  }

  void CrvCalibration::analyze(const art::Event& event)
  {
    art::Handle<CrvRecoPulseCollection> crvRecoPulseCollection;
    if(!event.getByLabel(_crvRecoPulsesModuleLabel,(_useNZS?"NZS":""),crvRecoPulseCollection)) return;

    art::Handle<CrvDigiCollection> crvDigiCollection;
    event.getByLabel(_crvDigiModuleLabel,"",crvDigiCollection);  //the methods below won't work with NZS data, because
                                                                 //the NZS digis are always recorded regardless of content
                                                                 //and are very long so that multiple dark counts can occur within one digi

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

      //find ratio between reco pulse height and maximum ADC value of the digi
      if(!crvDigiCollection.isValid() || _useNZS) continue;  //didn't find ZS digis and/or the reco pulses were not based on ZS reco pulses
                                                             //cannot find ratio between reco pulse height and max ADC value
      size_t digiIndex = iter->GetWaveformIndices().at(0);  //use only first digi, since we also use only the first sequence index
      const auto &ADCs = crvDigiCollection->at(digiIndex).GetADCs();
      auto ADCpeak=std::max_element(ADCs.begin(),ADCs.end());  //will be the correct peak most of the time
      if(ADCpeak!=ADCs.end())
      {
        _ratiosPulseHeightMaxADC_sum.at(channelIndex)+=iter->GetPulseHeight()/(*ADCpeak-iter->GetPedestal());
        _ratiosPulseHeightMaxADC_count.at(channelIndex)++;
      }
    }

    if(!crvDigiCollection.isValid()) return; //didn't find ZS digis
    if(_nEventsInitial<_darkCountInitialEvents)
    {
      ++_nEventsInitial;
      for(auto iter=crvDigiCollection->begin(); iter!=crvDigiCollection->end(); ++iter)
      {
        uint16_t tdc = iter->GetStartTDC();
        _minTdc = _minTdc ? std::min(tdc,*_minTdc) : tdc;
        _maxTdc = _maxTdc ? std::max(tdc,*_maxTdc) : tdc;

        _maxWaveformSamples = std::max(_maxWaveformSamples, iter->GetADCs().size());
      }
      if(_nEventsInitial==_darkCountInitialEvents)
      {
        if(!_minTdc || !_maxTdc)
          mf::LogError("CrvCalibration")<<"Found no time window for dark count study. Cannot calculate dark count rate and cross talk probability."<<std::endl;
        else if(*_minTdc+2*_maxWaveformSamples>*_maxTdc)
          mf::LogError("CrvCalibration")<<"The time window for the dark count study is too short."<<std::endl;
        else
        {
          _minTdcShortened=*_minTdc+_maxWaveformSamples;
          _maxTdcShortened=*_maxTdc-_maxWaveformSamples;
        }
      }
    }
    else
    {
      if(!_minTdcShortened || !_maxTdcShortened) return; //no time window for dark count study

      ++_nEvents;
      for(auto iter=crvDigiCollection->begin(); iter!=crvDigiCollection->end(); ++iter)
      {
        uint16_t tdc = iter->GetStartTDC();
        if(tdc<_minTdcShortened || tdc>_maxTdcShortened) continue;

        int barIndex = iter->GetScintillatorBarIndex().asInt();
        int SiPM = iter->GetSiPMNumber();
        int channelIndex=barIndex*CRVId::nChanPerBar+SiPM;

        std::vector<int16_t> ADCs=iter->GetADCs();
        auto ADCpeak=std::max_element(ADCs.begin(),ADCs.end());
        if(ADCpeak!=ADCs.end()) _maxADCHists.at(channelIndex)->Fill(*ADCpeak);
      }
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
