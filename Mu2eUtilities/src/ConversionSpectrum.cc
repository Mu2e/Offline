//
// conversion electron/positron spectrum, radiatively corrected
//
//
// C++ includes
#include <algorithm>
#include <cmath>

#include "cetlib_except/exception.h"

// Mu2e includes
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"

#include "Offline/Mu2eUtilities/inc/ConversionSpectrum.hh"

namespace mu2e {

  ConversionSpectrum::ConversionSpectrum(double maxEnergy, double bin, int RadCorrected) :
    _bin          (bin         ),
    _spectrumType (RadCorrected)
  {
    GlobalConstantsHandle<ParticleDataList> pdt;

    _par.me    = pdt->particle(PDGCode::e_minus ).mass();
    _par.alpha = 1./137.035999139;
    _par.eMax  = maxEnergy;
    if(!(_bin > 0.))
      throw cet::exception("BADCONFIG") << "ConversionSpectrum: bin width must be positive, not " << _bin;
    if(!(_par.eMax > _par.me))
      throw cet::exception("BADCONFIG") << "ConversionSpectrum: E_max = " << _par.eMax
                                        << " must be above the electron mass";
  }

//-----------------------------------------------------------------------------
// radiative tail (excluding the delta function at E_max), per MeV
//-----------------------------------------------------------------------------
  double ConversionSpectrum::my_f(double E, void *p) {
    const double eMax  = ((ConversionSpectrum::Params_t*) p)->eMax;
    const double me    = ((ConversionSpectrum::Params_t*) p)->me;
    const double alpha = ((ConversionSpectrum::Params_t*) p)->alpha;
    if(E < me || E >= eMax) return 0.;

    // Eq. 3 of R. Szafron, Radiative Corrections in Bound States (2017):
    // m_mu/Gamma_0 dGamma/dE_e = m_mu delta(E_max - E_e)
    //  + alpha/2pi * [(ln[4E_max^2/m_e^2] - 2)(E_e^2 + m_mu^2)/(m_mu(E_max-E_e))]_+ + W(E_e)
    // with m_mu -> E_max in the splitting function and prefactor. This is equivalent at leading
    // order in Z*alpha for e- conversion and is required for the correct soft-photon limit when
    // E_max differs from m_mu (e.g. e+ conversion). W(E_e) is neglected.
    const double f = (1./eMax)*(alpha/(2*M_PI))*(std::log(4*eMax*eMax/me/me)-2.)*((E*E+eMax*eMax)/eMax/(eMax-E));

    return f;
  }

//-----------------------------------------------------------------------------
  double ConversionSpectrum::getCorrectedConversionSpectrum(double e) const {
    return ConversionSpectrum::my_f(e,(void*) &_par);
  }

//-----------------------------------------------------------------------------
// Probability of the bin centered at E (called by BinnedSpectrum with bin centers).
// Regular bins get the exact integral of the radiative tail over the bin. The bin
// reaching E_max (it may be truncated) gets the delta function plus the rest of the
// plus distribution: 1 - (tail integral from m_e to its lower edge). The weights of
// bins tiling [m_e, E_max] therefore sum to 1, for any lower edge and bin alignment.
//-----------------------------------------------------------------------------
  double ConversionSpectrum::getWeight(double E) const {
    const double lo  = E - 0.5*_bin;
    const double hi  = E + 0.5*_bin;
    const double tol = 1.e-6*_bin; // floating point tolerance on the bin edges

    if(hi >= _par.eMax - tol) return 1. - integral(_par.me, lo); // final (delta function) bin
    return integral(lo, hi);
  }

//-----------------------------------------------------------------------------
// Integral of the radiative tail (excluding the delta function) over [emin, emax],
// clipped below at m_e. The tail diverges logarithmically at E_max (the plus
// distribution), so emax must be below E_max. Analytic: with u = E_max - E,
// (E^2 + E_max^2)/u = 2 E_max^2/u - 2 E_max + u.
//-----------------------------------------------------------------------------
  double ConversionSpectrum::integral(double emin, double emax) const {
    const double eMax = _par.eMax;
    if(emax >= eMax)
      throw cet::exception("BADCONFIG") << "ConversionSpectrum::integral: upper bound " << emax
                                        << " must be below E_max = " << eMax;
    emin = std::max(emin, _par.me);
    if(emax <= emin) return 0.;

    const double norm = (_par.alpha/(2*M_PI))*(std::log(4*eMax*eMax/_par.me/_par.me)-2.)/(eMax*eMax);
    const double ua   = eMax - emin; // u at the lower energy edge
    const double ub   = eMax - emax; // u at the upper energy edge
    return norm*(2.*eMax*eMax*std::log(ua/ub) - 2.*eMax*(ua - ub) + 0.5*(ua*ua - ub*ub));
  }
}
