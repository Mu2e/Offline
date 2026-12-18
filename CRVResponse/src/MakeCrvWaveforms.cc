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
                                            double singlePEWaveformScaleFactor, double singlePEWaveformEndTime, double singlePEReferenceCharge)
{
  _singlePEWaveformPrecision = singlePEWaveformPrecision;
  _singlePEWaveformEndTime = singlePEWaveformEndTime;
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
  for(double currentTime=0; currentTime<=singlePEWaveformEndTime; currentTime+=singlePEWaveformPrecision)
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

  //find maximum voltage of single PE waveform
  _singlePEMaxVoltage = *std::max_element(_singlePEWaveform.begin(), _singlePEWaveform.end());
  if(_singlePEMaxVoltage<=0) throw std::logic_error("There is no positive value in the single PE waveform.");

  //find time of the single PE waveform where the undershoot starts
  //search from the end, exclude very last element of waveform
  auto undershootStart = std::find_if(_singlePEWaveform.rbegin()+1, _singlePEWaveform.rend(), [](double v) {return v > 0;});
  if(undershootStart==_singlePEWaveform.rend()) throw std::logic_error("Cannot find the undershoot start");
  _undershootStartTime = std::distance(undershootStart,_singlePEWaveform.rend())*_singlePEWaveformPrecision;
}

void MakeCrvWaveforms::MakeWaveform(const std::vector<std::pair<double,double> > &timesAndCharges,
                                    std::vector<double> &waveform,
                                    double startTime, double digitizationPrecision, double endTime)
{
  waveform.clear();

  if(timesAndCharges.size()==0) return;
  if(startTime>endTime) throw std::logic_error("endTime of waveform cannot be before its startTime.");

  //the waveform samples are 12.5ns apart, the single PE waveform points are 0.5ns apart.
  //so one step through the waveform samples covers 25 points in the single PE waveform.
  const long singlePEWaveformStep=lrint(digitizationPrecision/_singlePEWaveformPrecision);
  if(singlePEWaveformStep<1 || std::fabs(singlePEWaveformStep*_singlePEWaveformPrecision-digitizationPrecision)>1e-6)
    throw std::logic_error("Change the single PE waveform precision. The digitization period needs to be a multiple of the single PE waveform precision.");

  //calculate the number of waveform samples between startTime and endTime.
  //the NZS waveforms don't give an end time (they use std::numeric_limits<double>::max() as default) - use a very large number of samples for this case.
  long maxNumberOfSamples=std::numeric_limits<long>::max();
  if(endTime<std::numeric_limits<double>::max()) maxNumberOfSamples=static_cast<long>(std::floor((endTime-startTime)/digitizationPrecision))+1;

  //calculate the number of waveform samples based the time differences between first and last charge and the length of the single PE waveform
  //this is used, if no end time is given
  long estimatedNumberOfSamples=(timesAndCharges.back().first-timesAndCharges.front().first+_singlePEWaveformEndTime)/digitizationPrecision;
  waveform.resize(std::min(estimatedNumberOfSamples,maxNumberOfSamples));

  const long singlePEWaveformSize=_singlePEWaveform.size();
  for(const auto &timeAndCharge : timesAndCharges)
  {
    double timeOfCharge=timeAndCharge.first;  //the time when the charge happened
    double charge=timeAndCharge.second/_singlePEReferenceCharge;  //scale it to the 1PE reference charge used for the single PE waveform
    double waveformIndexTmp = ceil((timeOfCharge-startTime)/digitizationPrecision); //find the first waveform sample this charge can contribute to
    if(waveformIndexTmp<0) waveformIndexTmp=0;
    long waveformIndex = lrint(waveformIndexTmp);  //waveform index of the first digitization point for this particular charge
    double waveformTime = waveformIndex*digitizationPrecision + startTime;  //the time for this waveform index
    long singlePEWaveformIndex = lrint((waveformTime-timeOfCharge)/_singlePEWaveformPrecision);  //the first waveform sample for this charge will generally
                                                                                                 //not be at the time when the charge happened.
                                                                                                 //so this first waveform sample won't occur at the beginning
                                                                                                 //of the single PE waveform, but a few points later.
    while(singlePEWaveformIndex<0) {++waveformIndex; singlePEWaveformIndex+=singlePEWaveformStep;}  //can happen due to rounding
    if(singlePEWaveformIndex>=singlePEWaveformSize) continue;  //cannot actually happen - only if the single PE waveform is extremely short

    //the last waveform index that this charge contributes to gets calculated in this way:
    //remaining points in the single PE waveform:
    //-the full single PE waveform has singlePEWaveformSize points, e.g. 8000.
    //-so the last index in the single PE waveform is at e.g. 8000-1.
    //-if we start a few points later in the single PE waveform (e.g. 7), these points can be subtracted (e.g. 8000-1-7)
    //
    //a waveform sample corresponds to 25 points in the single PE waveform.
    //so these remaining points in the single PE waveform correspond to e.g. (8000-1-7)/25=319 waveform samples
    //(the integer division rounds it down to the next integer - same as the floor function)
    //
    //these waveform samples need to be added to the current waveform index to get the index of the last waveform sample
    long lastWaveformIndex=waveformIndex+(singlePEWaveformSize-1-singlePEWaveformIndex)/singlePEWaveformStep;

    //if an endTime is given (to ignore the long undershoot), this last waveform sample can occur earlier
    lastWaveformIndex=std::min(lastWaveformIndex,maxNumberOfSamples-1);

    //the waveform may need to be extended
    if(lastWaveformIndex>=static_cast<long>(waveform.size())) waveform.resize(lastWaveformIndex+1,0);  //new elements are set to 0

    //loop through the waveform samples (++waveformIndex) and in lock-step also through the single PE waveform (in steps of singlePEWaveformStep)
    //for each waveform sample, add the voltage of the single PE waveform scaled by the charge fraction
    for(; waveformIndex<=lastWaveformIndex; ++waveformIndex, singlePEWaveformIndex+=singlePEWaveformStep)
      waveform[waveformIndex]+=_singlePEWaveform[singlePEWaveformIndex]*charge;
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
