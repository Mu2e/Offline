#include "Offline/CRVConditions/inc/CRVDigitizationPeriod.hh"
#include "Offline/CRVConditions/inc/CRVStatus.hh"
#include "Offline/CRVReco/inc/MakeCrvRecoPulses.hh"
#include "Offline/DataProducts/inc/CRVId.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/CrvDigi.hh"

#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

#include <TGraph.h>
#include <TF1.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <memory>
#include <bitset>
#include <string>
#include <vector>

namespace mu2e
{
  class CrvAverageSinglePEWaveform : public art::EDAnalyzer
  {
    public:
    struct Config
    {
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      fhicl::Atom<std::string> crvDigiModuleLabel{Name("crvDigiModuleLabel"), Comment("module label for CrvDigis")};
      //pulse reconstruction
      //values are similar to the ones used by CrvRecoPulseFinder for the dark count calibration
      //(see prolog_v12 and calibration fcl).
      fhicl::Atom<float>  minADCdifference{Name("minADCdifference"), Comment("minimum ADC difference above pedestal to be considered for reconstruction"), 7.0};
      fhicl::Atom<float>  defaultBeta{Name("defaultBeta"), Comment("initialization value for fit"), 10.0};
      fhicl::Atom<float>  minBeta{Name("minBeta"), Comment("smallest accepted beta for valid fit [ns]"), 5.0};
      fhicl::Atom<float>  maxBeta{Name("maxBeta"), Comment("largest accepted beta for valid fit [ns]"), 40.0};
      fhicl::Atom<float>  maxTimeDifference{Name("maxTimeDifference"), Comment("largest accepted difference between time of largest ADC value and fitted peak [ns]"), 15.0};
      fhicl::Atom<float>  minPulseHeightRatio{Name("minPulseHeightRatio"), Comment("smallest accepted ratio between largest ADC value and fitted peak"), 0.7};
      fhicl::Atom<float>  maxPulseHeightRatio{Name("maxPulseHeightRatio"), Comment("largest accepted ratio between largest ADC value and fitted peak"), 1.5};
      fhicl::Atom<int>    samplesBefore{Name("samplesBefore"), Comment("number of samples before the peak to be included in fit"), 4};
      fhicl::Atom<int>    samplesAfter{Name("samplesAfter"), Comment("number of samples after the peak to be included in fit"), 3};
      //pulse selection
      fhicl::Atom<size_t> numberSamples{Name("numberSamples"), Comment("number of samples of a digi"), 12};
      fhicl::Atom<int>    peakSampleMin{Name("peakSampleMin"), Comment("first allowed position of the largest sample"), 2};
      fhicl::Atom<int>    peakSampleMax{Name("peakSampleMax"), Comment("last allowed position of the largest sample"), 4};
      fhicl::Atom<size_t> minPulsesPerChannel{Name("minPulsesPerChannel"), Comment("minimum number of pulses to find the 1PE height of a channel"), 200};
      fhicl::Atom<float>  minOnePEheight{Name("minOnePEheight"), Comment("minimum 1PE height in the histogram"), 10.0};
      fhicl::Atom<float>  heightWindow{Name("heightWindow"), Comment("accepted relative deviation from the 1PE height"), 0.2};
      //waveform file
      fhicl::Atom<std::string> fileName{Name("fileName"), Comment("name of the single PE waveform file"), "singlePEWaveform.txt"};
      fhicl::Atom<float>  singlePEWaveformPrecision{Name("singlePEWaveformPrecision"), Comment("time step of the waveform [ns]"), 0.5};
      fhicl::Atom<float>  peakTime{Name("peakTime"), Comment("time of the peak after the avalanche [ns]"), 23.81};  //as previous waveform, MC times unchanged
      fhicl::Atom<float>  peakVoltage{Name("peakVoltage"), Comment("peak voltage [V]"), 4.991e-3};  //as previous waveform, MC heights unchanged
      fhicl::Atom<float>  measuredRange{Name("measuredRange"), Comment("waveform is taken from data up to this time after the fitted pulse time [ns]"), 88.0};
      fhicl::Atom<float>  baselineStart{Name("baselineStart"), Comment("start of the baseline region relative to the fitted pulse time [ns]"), -35.0};
      fhicl::Atom<float>  baselineEnd{Name("baselineEnd"), Comment("end of the baseline region relative to the fitted pulse time [ns]"), -25.0};
      fhicl::Atom<float>  peakFitHalfWidth{Name("peakFitHalfWidth"), Comment("half width of the Gaussian fit that finds the peak of the average [ns]"), 3.0};
      //undershoot values come from fcl file
      fhicl::Sequence<float> undershootTimes{Name("undershootTimes"), Comment("times after the peak beyond measuredRange [ns]")};
      fhicl::Sequence<float> undershootValues{Name("undershootValues"), Comment("waveform at undershootTimes as fraction of the peak")};
      fhicl::Atom<float>  undershootEnd{Name("undershootEnd"), Comment("time after the avalanche where the undershoot reaches 0 [ns]")};
    };

    typedef art::EDAnalyzer::Table<Config> Parameters;

    explicit CrvAverageSinglePEWaveform(const Parameters& conf);
    void analyze(const art::Event& event);
    void endJob();

    private:
    struct Pulse
    {
      size_t             channel;
      float              height;   //fitted height in ADC counts
      float              time;     //fitted time after the first sample
      std::vector<float> samples;  //pedestal subtracted ADC samples
      Pulse(size_t c, float h, float t, std::vector<float> s) : channel(c), height(h), time(t), samples(s) {}
    };

    std::string                                   _crvDigiModuleLabel;
    boost::shared_ptr<mu2eCrv::MakeCrvRecoPulses> _makeCrvRecoPulses;

    size_t             _numberSamples;
    int                _peakSampleMin, _peakSampleMax;
    size_t             _minPulsesPerChannel;
    float              _minOnePEheight;
    float              _heightWindow;
    std::string        _fileName;
    float              _precision;
    float              _peakTime, _peakVoltage;
    float              _measuredRange;
    float              _baselineStart, _baselineEnd;
    float              _peakFitHalfWidth;
    std::vector<float> _undershootTimes, _undershootValues;
    float              _undershootEnd;

    std::vector<Pulse>          _pulses;

    ProditionsHandle<CRVStatus> _sipmStatus;
  };

  CrvAverageSinglePEWaveform::CrvAverageSinglePEWaveform(const Parameters& conf) :
    art::EDAnalyzer(conf),
    _crvDigiModuleLabel(conf().crvDigiModuleLabel()),
    _numberSamples(conf().numberSamples()),
    _peakSampleMin(conf().peakSampleMin()),
    _peakSampleMax(conf().peakSampleMax()),
    _minPulsesPerChannel(conf().minPulsesPerChannel()),
    _minOnePEheight(conf().minOnePEheight()),
    _heightWindow(conf().heightWindow()),
    _fileName(conf().fileName()),
    _precision(conf().singlePEWaveformPrecision()),
    _peakTime(conf().peakTime()),
    _peakVoltage(conf().peakVoltage()),
    _measuredRange(conf().measuredRange()),
    _baselineStart(conf().baselineStart()),
    _baselineEnd(conf().baselineEnd()),
    _peakFitHalfWidth(conf().peakFitHalfWidth()),
    _undershootTimes(conf().undershootTimes()),
    _undershootValues(conf().undershootValues()),
    _undershootEnd(conf().undershootEnd())
  {
    //same as in reco code
    _makeCrvRecoPulses=boost::shared_ptr<mu2eCrv::MakeCrvRecoPulses>(new mu2eCrv::MakeCrvRecoPulses(conf().minADCdifference(),
                                                                                                    conf().defaultBeta(),
                                                                                                    conf().minBeta(),
                                                                                                    conf().maxBeta(),
                                                                                                    conf().maxTimeDifference(),
                                                                                                    conf().minPulseHeightRatio(),
                                                                                                    conf().maxPulseHeightRatio(),
                                                                                                    0,         //leading edge not needed
                                                                                                    conf().samplesBefore(),
                                                                                                    conf().samplesAfter(),
                                                                                                    false,     //ringing artifact is not removed
                                                                                                    0, 0, 0)); //it needs to be part of the 1PE waveform
    if(_undershootTimes.size()!=_undershootValues.size())
      throw cet::exception("CrvAverageSinglePEWaveform")<<"undershootTimes and undershootValues need to have the same size.\n";
    if(_baselineStart>=_baselineEnd)
      throw cet::exception("CrvAverageSinglePEWaveform")<<"baselineStart needs to be before baselineEnd.\n";

    //two time axes are used in this module.
    //(1) time relative to the fitted pulse time (from MakeCrvRecoPulses):
    //    used by baselineStart, baselineEnd, and measuredRange.
    //(2) time in the singlePEwaveform file:
    //    starts at 0. the pulse shape in this file is moved in such a way that its peak is at _peakTime (defined in the fcl).
    //the combined shape of all all dark counts has its peak in time axis (1) at p.
    //p is around 1ns in (1), and not exactly at 0 due to the following reasons.
    //    - tiny deviations of the average pulse shape from Gumbel function
    //    - large sampling time steps
    //    - jitter due to noise
    //time 0 in (2) corresponds to p - peakTime = 1ns - 24ns = -23ns in (1).
    //The baseline region must end before time 0 in (2), i.e. baselineEnd < p - peakTime, so that no part of the pulse that is
    //written to the file is used as baseline. p is only known at the end of the job; this check assumes p >= 0 from experience.
    if(_baselineEnd>-_peakTime)
      throw cet::exception("CrvAverageSinglePEWaveform")<<"baselineEnd needs to be <= -peakTime, "
                                                        <<"so that the baseline region ends before the start of the waveform file.\n";
  }

  void CrvAverageSinglePEWaveform::analyze(const art::Event& event)
  {
    art::Handle<CrvDigiCollection> crvDigiCollection;
    event.getByLabel(_crvDigiModuleLabel,crvDigiCollection);

    //check if two consecutive digis are continuations of each other
    //these digis are not used
    auto continues = [](const CrvDigi &digi, const CrvDigi &nextDigi)
    {
      return digi.GetScintillatorBarIndex()==nextDigi.GetScintillatorBarIndex() &&
             digi.GetSiPMNumber()==nextDigi.GetSiPMNumber() &&
             digi.GetStartTDC()+digi.GetADCs().size()==nextDigi.GetStartTDC();
    };

    auto const& sipmStatus = _sipmStatus.get(event.id());

    for(size_t i=0; i<crvDigiCollection->size(); ++i)
    {
      const CrvDigi &digi = crvDigiCollection->at(i);
      size_t channel = digi.GetScintillatorBarIndex().asUint()*CRVId::nChanPerBar + digi.GetSiPMNumber();

      //ignore flagged channels
      std::bitset<16> status(sipmStatus.status(channel));
      if(status.any()) continue;

      //check if the current digi is a continuation of the previous digi
      if(i>0 && continues(crvDigiCollection->at(i-1),digi)) continue;
      //check if the next digi is a continuation of the current digi
      if(i+1<crvDigiCollection->size() && continues(digi,crvDigiCollection->at(i+1))) continue;

      //only use digis that have 12 samples and where the peak is between sample 2 and 4.
      const std::vector<int16_t> &ADCs = digi.GetADCs();
      if(ADCs.size()!=_numberSamples) continue;
      int peakSample = std::distance(ADCs.begin(),std::max_element(ADCs.begin(),ADCs.end()));
      if(peakSample<_peakSampleMin || peakSample>_peakSampleMax) continue;

      //get the pedestal from the first ADC sample
      float pedestal = ADCs.at(0);
      _makeCrvRecoPulses->SetWaveform(ADCs, 0, CRVDigitizationPeriod, pedestal, 1.0, 1.0); //timestamps and calib consts not needed
      if(_makeCrvRecoPulses->GetPEs().size()!=1) continue;   //require exactly one pulse
      if(_makeCrvRecoPulses->GetFailedFits().at(0)) continue; //fit must have succeeded

      //collect all pulses (reco values and ADC samples) of all channels
      std::vector<float> samples(ADCs.begin(),ADCs.end());
      for(size_t j=0; j<samples.size(); ++j) samples[j]-=pedestal;
      _pulses.emplace_back(channel,_makeCrvRecoPulses->GetPulseHeights().at(0),_makeCrvRecoPulses->GetPulseTimes().at(0),samples);
    }
  }

  void CrvAverageSinglePEWaveform::endJob()
  {
    //first, one needs to select all pulses that are 1PE.
    //so a pulse height calibration needs to be done.
    //build a histogram of the reconstructed pulse heights for each channel

    //collect all heights, sorted by channel
    std::map<size_t,std::vector<float> > heights;
    for(const auto &pulse : _pulses) heights[pulse.channel].push_back(pulse.height);

    std::map<size_t,float> onePEheights;  //peaks of the pulse height histograms of each channel
    //loop through all channels
    for(const auto &[channel,h] : heights)
    {
      if(h.size()<_minPulsesPerChannel) continue;

      //build the histogram for this channel
      const double binWidth=0.25;
      std::vector<int> hist(400,0);
      //fill the histogram
      for(float height : h) {size_t bin=height/binWidth; if(bin<hist.size()) hist[bin]++;}

      //find the max bin of the histogram (using a smooth average over 5 bins)
      int maxSum=0;
      size_t maxBin=0;
      for(size_t bin=2; bin+2<hist.size(); ++bin)
      {
        int sum=hist[bin-2]+hist[bin-1]+hist[bin]+hist[bin+1]+hist[bin+2];
        if(sum>maxSum) {maxSum=sum; maxBin=bin;}
      }
      float onePEheight=(maxBin+0.5)*binWidth;
      if(onePEheight<_minOnePEheight) continue; //reject 1PE height, if it is probably just a noise peak of the histogram
      onePEheights[channel]=onePEheight;
    }
    if(onePEheights.empty()) throw cet::exception("CrvAverageSinglePEWaveform")<<"No channel with enough pulses.\n";

    //find the average pulse shapes in the time around the fitted pulses times (t=0) in a grid with bin size 0.5ns (=_precision)
    //start with setting up the bins of the grid
    size_t nBins = lrint((_measuredRange-_baselineStart)/_precision)+1;  //number of bins
    std::vector<double> bins(nBins,0);   //average value in each bin
    std::vector<double> n(nBins,0); //number of samples in each bin
    for(const auto &pulse : _pulses)
    {
      auto onePEheight=onePEheights.find(pulse.channel);
      if(onePEheight==onePEheights.end()) continue;  //ignore channels for which the 1PE height wasn't found
      if(std::fabs(pulse.height/onePEheight->second-1.0)>_heightWindow) continue; //only use pulses that are within 20% of the 1PE height
      //fill the grid with the samples of the pulse
      for(size_t i=0; i<pulse.samples.size(); ++i)
      {
        long k=lrint((i*CRVDigitizationPeriod-pulse.time-_baselineStart)/_precision);  //find the bin in the grid
        if(k<0 || k>=static_cast<long>(nBins)) continue;
        bins[k]+=pulse.samples[i]/onePEheight->second;  //add the sample ADC value to the bin
        n[k]++;  //increase the bin's counter
      }
    }
    //find the average value for all bins of the grid
    for(size_t k=0; k<nBins; ++k) bins[k]=(n[k]>0?bins[k]/n[k]:0);

    //find the baseline by averaging the bin values between _baselineStart and _baselineEnd
    double baseline=0, nBaseline=0;
    for(size_t k=0; k<nBins; ++k)
    {
      double time=_baselineStart+k*_precision;  //time of each bin
      if(time<_baselineStart || time>_baselineEnd || n[k]==0) continue;
      baseline+=bins[k];
      nBaseline++;
    }
    if(nBaseline==0) throw cet::exception("CrvAverageSinglePEWaveform")<<"No entries in the baseline region.\n";
    baseline/=nBaseline;

    //subtract the baseline from all bins of the grid
    for(size_t k=0; k<nBins; ++k) bins[k]-=baseline;

    //find the peak of the averaged pulse shape
    std::vector<double> averageTimes(nBins);
    for(size_t k=0; k<nBins; ++k) averageTimes[k]=_baselineStart+k*_precision;
    long kMax=std::distance(bins.begin(),std::max_element(bins.begin(),bins.end()));
    TGraph g(nBins,averageTimes.data(),bins.data());
    TF1 peakFit("peakFit","gaus",averageTimes[kMax]-_peakFitHalfWidth,averageTimes[kMax]+_peakFitHalfWidth);
    peakFit.SetParameters(bins[kMax],averageTimes[kMax],10.0);
    if(static_cast<int>(g.Fit(&peakFit,"QNR"))!=0) throw cet::exception("CrvAverageSinglePEWaveform")<<"Peak fit failed.\n";
    double peakOffset=(peakFit.GetParameter(1)-_baselineStart)/_precision;  //peak position in units of _precision from _baselineStart
    double peakValue=peakFit.GetParameter(0);

    //peak p of the average pulse shape:
    //in (1) - pulse fit time frame: at +1ns as derived by the Gauss fit above (but the Gumbel fits are at 0ns in (1))
    //in (2) - file time frame: at +24ns as required by the fcl setting, so that the peak sits at a given value
    //therefore, the offset between (1) and (2) is 23ns.
    //therefore, the waveform file start is 0ns in (2) and -23ns in (1).
    //
    //the end of the waveform is at _measuredRange after the fitted pulse time,
    //i.e. at _measuredRange of +88ns in (1) corresponding to 88ns+23ns=111ns in (2)
    //
    //_baselineStart + peakOffset*_precision is the peak time p in (1) = 1ns
    //
    //    _baselineStart      file start       fitted pulse   average pulse shape                     end of waveform
    //    (=grid start)                                peak   peak
    //       bin0                bin24                bin70  bin72                                        bin246
    //(1)     | -35ns              | -23ns              | 0ns  | +1ns                                       | +88ns
    //(2)                          | 0ns                |23ns  |+24ns                                       |+111ns
    //
    //        |<-----------peakOffset*_precision-------------->|
    //                           bin24 is the firstBinNeeded

    //find the first bin of the grid needed for the waveform file, i.e. bin 24 at 0ns in (2)
    float  firstBinFloat  = peakOffset-_peakTime/_precision;
    if(firstBinFloat<0) throw cet::exception("CrvAverageSinglePEWaveform")<<"The avg. pulse shape peak is too far before the fitted pulse time.\n";
    size_t firstBin       = std::ceil(firstBinFloat);
    //find the time of this first bin in (2)
    double firstTime      = (firstBin-firstBinFloat)*_precision;
    std::vector<std::pair<float,float>> waveform;
    waveform.emplace_back(0,0);
    for(size_t iBin=firstBin; iBin<nBins; ++iBin)
    {
      if(firstTime+(iBin-firstBin)*_precision<=0) continue;  //unlikely case
      waveform.emplace_back(firstTime+(iBin-firstBin)*_precision,bins[iBin]/peakValue*_peakVoltage);
    }

    FILE *f=fopen(_fileName.c_str(),"w");
    if(!f) throw cet::exception("CrvAverageSinglePEWaveform")<<"Cannot write "<<_fileName<<"\n";
    for(size_t k=0; k<waveform.size(); ++k) fprintf(f,"%.4f\t%.4E\n",waveform[k].first,waveform[k].second);
    for(size_t i=0; i<_undershootTimes.size(); ++i) fprintf(f,"%.4f\t%.4E\n",_peakTime+_undershootTimes[i],_undershootValues[i]*_peakVoltage);
    fprintf(f,"%.4f\t%.4E\n",_undershootEnd,0.0);
    fclose(f);

    art::ServiceHandle<art::TFileService> tfs;
    std::vector<double> times(waveform.size()), waveformValues(waveform.size()), binTimes(nBins), binsNormalized(nBins);
    for(size_t k=0; k<waveform.size(); ++k) {times[k]=waveform[k].first; waveformValues[k]=waveform[k].second;}
    for(size_t k=0; k<nBins; ++k) {binTimes[k]=_baselineStart+k*_precision; binsNormalized[k]=bins[k]/peakValue;}
    tfs->makeAndRegister<TGraph>("waveform","average 1PE waveform (normalized);t [ns];",waveform.size(),times.data(),waveformValues.data());
    tfs->makeAndRegister<TGraph>("average","average after baseline subtraction (normalized);t - t_{fit} [ns];",nBins,binTimes.data(),binsNormalized.data());
    tfs->makeAndRegister<TGraph>("entries","entries per bin;t - t_{fit} [ns];samples",nBins,binTimes.data(),n.data());
  }

} // end namespace mu2e

using mu2e::CrvAverageSinglePEWaveform;
DEFINE_ART_MODULE(CrvAverageSinglePEWaveform)
