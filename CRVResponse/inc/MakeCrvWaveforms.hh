#ifndef MakeCrvWaveforms_h
#define MakeCrvWaveforms_h

#include <string>
#include <vector>
#include <limits>
#include "CLHEP/Random/Randomize.h"

namespace mu2eCrv
{

class MakeCrvWaveforms
{
  public:
    MakeCrvWaveforms() {}
    ~MakeCrvWaveforms() {}

//the precision (0.5ns) which is used when the single PE waveform is stored must be an integer fraction (25) of the digitizaionInterval (12.5ns) of the final waveform
    void LoadSinglePEWaveform(const std::string &filename, double singlePEWaveformPrecision, double singlePEWaveformStretchFactor,
                              double singlePEWaveformScaleFactor, double singlePEWaveformEndTime, double singlePEReferenceCharge);
    void MakeWaveform(const std::vector<std::pair<double,double> > &timesAndCharges,
                      std::vector<double> &waveform,
                      double startTime, double digitizationInterval,
                      double endTime=std::numeric_limits<double>::max());
    void AddElectronicNoise(std::vector<double> &waveform, double noise, CLHEP::RandGaussQ &randGaussQ);
    double GetSinglePEMaxVoltage() {return _singlePEMaxVoltage;}
    double GetUndershootStartTime() {return _undershootStartTime;}

  private:
    std::vector<double> _singlePEWaveform;
    double _singlePEWaveformPrecision{0.0};
    double _singlePEWaveformEndTime{0.0};
    double _singlePEReferenceCharge{0.0};
    double _singlePEMaxVoltage{0.0};
    double _undershootStartTime{0.0};
};

}

#endif
