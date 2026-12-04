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

#include "Offline/Mu2eUtilities/inc/BinnedSpectrum.hh"
#include "Offline/Mu2eUtilities/inc/ConversionSpectrum.hh"

namespace mu2e {

  ConversionSpectrum::ConversionSpectrum(double maxEnergy, double bin) :
    _bin  (bin),
    _eMax (maxEnergy),
    _me   (GlobalConstantsHandle<ParticleDataList>()->particle(PDGCode::e_minus).mass()),
    _alpha(1./137.035999139)
  {
    if(!(_bin > 0.))
      throw cet::exception("BADCONFIG") << "ConversionSpectrum: bin width must be positive, not " << _bin;
    if(!(_eMax > _me))
      throw cet::exception("BADCONFIG") << "ConversionSpectrum: E_max = " << _eMax
                                        << " must be above the electron mass";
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
    const double tol = BinnedSpectrum::kEdgeTolerance*_bin; // same tolerance as BinnedSpectrum's final bin

    if(hi >= _eMax - tol) return 1. - integral(_me, lo); // final (delta function) bin
    return integral(lo, hi);
  }

//-----------------------------------------------------------------------------
// Integral of the radiative tail (excluding the delta function) over [emin, emax],
// clipped below at m_e. The tail diverges logarithmically at E_max (the plus
// distribution), so emax must be below E_max.
//
// Spectrum, per MeV (Eq. 3 of R. Szafron, Acta Phys. Pol. B 48, 2183 (2017)):
//   1/Gamma_0 dGamma/dE = delta(E_max - E)
//     + 1/E_max * alpha/2pi * [(ln(4 E_max^2/m_e^2) - 2) (E^2 + E_max^2)/(E_max (E_max - E))]_+
// - m_mu is replaced by E_max in the splitting function and prefactor. This is
//   equivalent at leading order in Z*alpha for e- conversion, and gives the correct
//   soft-photon limit when E_max differs from m_mu (e.g. e+ conversion).
// - Leading-log choice: the collinear log is evaluated at E_max, as in the published
//   Eq. 3. Szafron's 2016 talk (Mu2e DocDB 7615, slide 11) evaluates it at the lepton
//   energy, ln(4 E^2/m_e^2). The two differ by 2 ln(E/E_max) times the splitting
//   function, which has no large log and is the same order as the neglected
//   non-universal term W(E); near the endpoint the E_max form has ~0.4% less weight.
//
// Analytic integral: with u = E_max - E, (E^2 + E_max^2)/u = 2 E_max^2/u - 2 E_max + u.
//-----------------------------------------------------------------------------
  double ConversionSpectrum::integral(double emin, double emax) const {
    if(emax >= _eMax)
      throw cet::exception("BADCONFIG") << "ConversionSpectrum::integral: upper bound " << emax
                                        << " must be below E_max = " << _eMax;
    emin = std::max(emin, _me);
    if(emax <= emin) return 0.;

    const double norm = (_alpha/(2*M_PI))*(std::log(4*_eMax*_eMax/_me/_me)-2.)/(_eMax*_eMax);
    const double ua   = _eMax - emin; // u at the lower energy edge
    const double ub   = _eMax - emax; // u at the upper energy edge
    return norm*(2.*_eMax*_eMax*std::log(ua/ub) - 2.*_eMax*(ua - ub) + 0.5*(ua*ua - ub*ub));
  }
}
