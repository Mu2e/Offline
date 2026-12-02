//
// conversion electron/positron spectrum, radiatively corrected
//
//
// Mu2e includes
#include <stddef.h>
#include <algorithm>
#include <cmath>
// C++ includes
#include <iostream>

#include "cetlib_except/exception.h"

#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"

#include "gsl/gsl_integration.h"
#include "gsl/gsl_math.h"

#include "Offline/Mu2eUtilities/inc/ConversionSpectrum.hh"

using namespace std;


namespace mu2e {

  ConversionSpectrum::ConversionSpectrum(double maxEnergy, double bin, int RadCorrected) :
    _bin          (bin         ),
    _spectrumType (RadCorrected)
  {
    GlobalConstantsHandle<ParticleDataList> pdt;

    _par.me    = pdt->particle(PDGCode::e_minus ).mass();
    _par.alpha = 1./137.035999139;
    _par.eMax  = maxEnergy;
    _nbins     = maxEnergy/_bin;
    double de = _bin;
    if (_nbins*_bin < maxEnergy){
      _nbins += 1;
      de = _par.eMax-_bin*(_nbins-1);
    }
                                        // calculate integral.... for n-1 bins;
     _integral = evalIntegral(de);

  }


//-----------------------------------------------------------------------------
  double ConversionSpectrum::my_f(double E, void *p) {
    const double eMax  = ((ConversionSpectrum::Params_t*) p)->eMax;
    const double me    = ((ConversionSpectrum::Params_t*) p)->me;
    const double alpha = ((ConversionSpectrum::Params_t*) p)->alpha;
    if(E < me) return 0.;

    // Eq. 3 of R. Szafron Radiative Corrections in Bound States (2017)
    // m_mu/Gamma_0 dGamma/dE_e = m_mu delta(E_max - E_e)
    //  + alpha/2pi * [(ln[4E_max^2/m_e^2] - 2)(E_e^2 + m_mu^2)/(m_mu(E_max-E_e))] + W(E_e)
    // Replace E_max ~ m_mu assumption with explicit E_max that is more appropriate for both e- and e+ conversion
    const double f = (1./eMax)*(alpha/(2*M_PI))*(log(4*eMax*eMax/me/me)-2.)*((E*E+eMax*eMax)/eMax/(eMax-E));

    return f;
  }

//-----------------------------------------------------------------------------
  double ConversionSpectrum::getCorrectedConversionSpectrum(double e) const {
    return ConversionSpectrum::my_f(e,(void*) &_par);
  }

//-----------------------------------------------------------------------------
// this function is called only from one place - BinnedSpectrum.hh
// the whole thing is inconsistent, but assume that. for the caller,
// E represents the left edge of the bin, so need to shift it by half-bin
// RJB - fixed so now BinnedSpectrum calls from bin center
//-----------------------------------------------------------------------------
  double ConversionSpectrum::getWeight(double E) const {

    double weight(0.);

    int    bin = E/_bin ;

    if (bin < _nbins-1) {
      weight = _bin* getCorrectedConversionSpectrum(E);
    }
    else {
      // last bin
      weight =( 1.-_integral);
    }

    return weight;
  }

//-----------------------------------------------------------------------------
// integral of the radiative tail (excluding the delta function) over [emin, emax],
// clipped below at m_e. The tail diverges logarithmically at E_max (the plus
// distribution), so emax must be below E_max.
//-----------------------------------------------------------------------------
  double ConversionSpectrum::integral(double emin, double emax) const {
    if(emax >= _par.eMax)
      throw cet::exception("BADCONFIG") << "ConversionSpectrum::integral: upper bound " << emax
                                        << " must be below E_max = " << _par.eMax;
    emin = std::max(emin, _par.me);
    if(emax <= emin) return 0.;

    gsl_function F;
    F.function = &my_f;
    F.params   = const_cast<Params_t*>(&_par);

    const size_t limit  = 1000;
    const double epsabs = 0.;    // relative tolerance only: the tail integral can be << 1
    const double epsrel = 1.e-6;

    gsl_integration_workspace * ws = gsl_integration_workspace_alloc(limit);

    double result(0.), abserr(0.);
    gsl_integration_qags(&F,
                         emin, emax,
                         epsabs,
                         epsrel,
                         limit,
                         ws,
                         &result,
                         &abserr);

    gsl_integration_workspace_free(ws);
    return result;
  }

//-----------------------------------------------------------------------------
// integral of the radiative tail up to the start of the final (delta function) bin
//-----------------------------------------------------------------------------
  double ConversionSpectrum::evalIntegral(double de){
    return integral(_par.me, _par.eMax-de);
  }
}
