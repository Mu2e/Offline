#ifndef Mu2eUtilities_ConversionSpectrum_hh
#define Mu2eUtilities_ConversionSpectrum_hh

//
// Leading-log radiatively corrected conversion electron/positron spectrum:
// a delta function at E_max plus a radiative tail (plus distribution),
// normalized to 1 over [m_e, E_max]. Used by BinnedSpectrum ("ceLeadingLog").
//

namespace mu2e {

  class ConversionSpectrum {

  public:

    ConversionSpectrum(double maxEnergy, double bin);

    // probability of the bin of width bin centered at E (the bin reaching E_max includes the delta function)
    double getWeight(double E) const;
    // integral of the radiative tail (no delta function) over [emin, emax], clipped below at m_e; requires emax < E_max
    double integral (double emin, double emax) const;

  private:

    double _bin;   // bin width
    double _eMax;  // endpoint energy
    double _me;    // electron mass
    double _alpha; // fine structure constant
  };

} // end of namespace mu2e

#endif /* Mu2eUtilities_ConversionSpectrum_hh */
