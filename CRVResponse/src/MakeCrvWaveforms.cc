#include "Offline/CRVResponse/inc/MakeCrvWaveforms.hh"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <iostream>
#include <fstream>
#include <stdexcept>

namespace mu2eCrv
{

void MakeCrvWaveforms::LoadSinglePEWaveform(const std::string &filename, double singlePEWaveformPrecision, double singlePEWaveformStretchFactor,
                                            double singlePEWaveformScaleFactor, double singlePEWaveformMaxTime, double singlePEReferenceCharge)
{
  _singlePEWaveformPrecision = singlePEWaveformPrecision;
  _singlePEWaveformMaxTime = singlePEWaveformMaxTime;
  _singlePEReferenceCharge = singlePEReferenceCharge;
  std::ifstream f(filename.c_str());
  if(!f.good()) throw std::logic_error("Could not open single PE waveform file. "+filename);

  //read the waveform from the text file
  double t=0, v=0;
  std::vector<std::pair<double,double>> tmpWaveform;
  while(f >> t >> v) tmpWaveform.emplace_back(t,v);
  f.close();

  if(tmpWaveform.empty()) throw std::logic_error("Could not read any single PE waveform points from "+filename);

  //find the peak time
  double peakTime=std::max_element(tmpWaveform.begin(), tmpWaveform.end(), [](const auto& a, const auto& b){return a.second<b.second;})->first;

  //scale the waveform and stretch it (with the waveform peak being the center so that the peak time doesn't get changed)
  for(auto& w: tmpWaveform)
  {
    w.first=peakTime-(peakTime-w.first)*singlePEWaveformStretchFactor;
    w.second*=singlePEWaveformScaleFactor;
  }

  //build the _singlePEWaveform vector in steps of singlePEWaveformPrecision
  size_t index=1;
  for(double currentTime=0; currentTime<=singlePEWaveformMaxTime; currentTime+=singlePEWaveformPrecision)
  {
    while(index<tmpWaveform.size())
    {
      double t1=tmpWaveform[index-1].first;
      double v1=tmpWaveform[index-1].second;
      double t2=tmpWaveform[index].first;
      double v2=tmpWaveform[index].second;
      if(currentTime<t1) //this can happen at the beginning for squeezed waveforms
      {
        _singlePEWaveform.push_back(0);
        break;
      }
      if(currentTime>=t1 && currentTime<t2)
      {
        double fraction=(currentTime-t1)/(t2-t1);
        double voltage=(v2-v1)*fraction+v1;
        _singlePEWaveform.push_back(voltage);
        break;
      }
      index++;
    }
  }

  _singlePEMaxVoltage = *std::max_element(_singlePEWaveform.begin(), _singlePEWaveform.end());
}

void MakeCrvWaveforms::MakeWaveform(const std::vector<std::pair<double,double> > &timesAndCharges,
                                    std::vector<double> &waveform,
                                    double startTime, double digitizationPrecision)
{
  waveform.clear();

  if(timesAndCharges.size()==0) return;
  size_t estimatedNumberOfSamples=(timesAndCharges.back().first-timesAndCharges.front().first+_singlePEWaveformMaxTime)/digitizationPrecision;
  waveform.resize(estimatedNumberOfSamples);

  std::vector<std::pair<double,double> >::const_iterator iterTimesAndCharges=timesAndCharges.begin();
  for(; iterTimesAndCharges!=timesAndCharges.end(); ++iterTimesAndCharges)
  {
    double timeOfCharge=iterTimesAndCharges->first;  //the time when the charge happened
    double charge=iterTimesAndCharges->second/_singlePEReferenceCharge;  //scale it to the 1PE reference charge used for the single PE waveform
    double waveformIndexTmp = ceil((timeOfCharge-startTime)/digitizationPrecision);
    if(waveformIndexTmp<0) waveformIndexTmp=0;
    size_t waveformIndex = static_cast<size_t>(lrint(waveformIndexTmp));  //waveform index of the first digitization point for this particular charge
    double waveformTime = waveformIndex*digitizationPrecision + startTime;  //the time for this waveform index

    for(; ; waveformIndex++, waveformTime+=digitizationPrecision)
    {
      double singlePEWaveformTime = waveformTime - timeOfCharge;
      if(singlePEWaveformTime<0) continue;
      size_t singlePEwaveformIndex=static_cast<size_t>(lrint(singlePEWaveformTime/_singlePEWaveformPrecision));
      if(singlePEwaveformIndex>=_singlePEWaveform.size()) break;

      if(waveform.size()<waveformIndex+1) waveform.resize(waveformIndex+1,0);  //new vector elements are set to 0
      waveform[waveformIndex]+=_singlePEWaveform[singlePEwaveformIndex]*charge;
    }
  }
}

void MakeCrvWaveforms::AddElectronicNoise(std::vector<double> &waveform, double noise, CLHEP::RandGaussQ &randGaussQ)
{
  std::vector<double>::iterator iter;
  for(iter=waveform.begin(); iter!=waveform.end(); iter++)
  {
    double n = randGaussQ.fire(0, noise);
    *iter+=n;
  }
}

}
