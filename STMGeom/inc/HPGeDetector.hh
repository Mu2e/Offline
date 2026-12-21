#ifndef STMGeom_HPGeDetector_hh
#define STMGeom_HPGeDetector_hh

// Germanium Detector Object
//
// Author: Haichuan Cao
// Sept 2023

#include <string>

#include "CLHEP/Vector/Rotation.h"
#include "CLHEP/Vector/ThreeVector.h"

namespace mu2e {

  class HPGeDetector {
  public:
    HPGeDetector(bool build,
               std::string const & crystalMaterial,
               std::string const & holeMaterial,
               std::string const & windowMaterial,
               std::string const & wallMaterial,
               std::string const & capsuleMaterial,
               std::string const & capsuleInteriorMaterial,
               std::string const & capsuleMylarMaterial,
               double EndcapR, double EndcapL,
               double CrystalR, double CrystalL, double CrystalEdgeR,
               double Z_HPGe, double HoleR, double HoleL, double HoleBottomR,
               double Capsule_RadialGap,
               double Capsule_Wallthick, double Capsule_Windowthick, double Capsule_Mylarthick,
               double Capsule_Endthick, double Capsule_Walllength,
               double WindowD, double EndcapD, double AirD,
               double offsetX_HPGe, double offsetY_HPGe,
               bool pinBuild, double pinR, std::string const & pinMaterial,
               CLHEP::Hep3Vector const & originInMu2e = CLHEP::Hep3Vector(),
               CLHEP::HepRotation const & rotation = CLHEP::HepRotation()
              ):
      _build(build),
      _crystalMaterial(crystalMaterial),
      _holeMaterial(holeMaterial),
      _windowMaterial(windowMaterial),
      _wallMaterial(wallMaterial),
      _capsuleMaterial(capsuleMaterial),
      _capsuleInteriorMaterial(capsuleInteriorMaterial),
      _capsuleMylarMaterial(capsuleMylarMaterial),
      _EndcapR(EndcapR), _EndcapL(EndcapL),
      _CrystalR(CrystalR), _CrystalL(CrystalL), _CrystalEdgeR(CrystalEdgeR),
      _Z_HPGe(Z_HPGe), _HoleR(HoleR), _HoleL(HoleL), _HoleBottomR(HoleBottomR),
      _Capsule_RadialGap(Capsule_RadialGap),
      _Capsule_Wallthick(Capsule_Wallthick), _Capsule_Windowthick(Capsule_Windowthick),
      _Capsule_Mylarthick(Capsule_Mylarthick),
      _Capsule_Endthick(Capsule_Endthick), _Capsule_Walllength(Capsule_Walllength),
      _WindowD(WindowD), _EndcapD(EndcapD), _AirD(AirD),
      _offsetX_HPGe(offsetX_HPGe), _offsetY_HPGe(offsetY_HPGe),
      _pinBuild(pinBuild), _pinR(pinR), _pinMaterial(pinMaterial),
      _originInMu2e(originInMu2e),
      _rotation(rotation)
    {}

    bool   build()                               const {return _build;}
    std::string const & crystalMaterial()        const {return _crystalMaterial;}
    std::string const & holeMaterial()           const {return _holeMaterial;}
    std::string const & windowMaterial()         const {return _windowMaterial;}
    std::string const & wallMaterial()           const {return _wallMaterial;}
    std::string const & capsuleMaterial()        const {return _capsuleMaterial;}
    // Empty when the geometry file has no stm.HPGe.capsuleInteriorMaterial (STM_v08, v09):
    // no volume is placed in the capsule, which then holds the parent's air.
    std::string const & capsuleInteriorMaterial() const {return _capsuleInteriorMaterial;}
    // Empty when Capsule_Mylarthick is 0 (STM_v08, v09): no Mylar layer.
    std::string const & capsuleMylarMaterial()   const {return _capsuleMylarMaterial;}
    std::string const & pinMaterial()            const {return _pinMaterial;}

    double EndcapR()                    const {return _EndcapR;}
    double EndcapL()                    const {return _EndcapL;}
    double CrystalR()                   const {return _CrystalR;}
    double CrystalL()                   const {return _CrystalL;}
    double CrystalEdgeR()               const {return _CrystalEdgeR;}
    double Z_HPGe()                          const {return _Z_HPGe;}
    double HoleR()                           const {return _HoleR;}
    double HoleL()                           const {return _HoleL;}
    double HoleBottomR()                     const {return _HoleBottomR;}
    double Capsule_RadialGap()               const {return _Capsule_RadialGap;}
    double Capsule_Wallthick()               const {return _Capsule_Wallthick;}
    double Capsule_Windowthick()             const {return _Capsule_Windowthick;}
    double Capsule_Mylarthick()              const {return _Capsule_Mylarthick;}
    double Capsule_Endthick()                const {return _Capsule_Endthick;}
    double Capsule_Walllength()              const {return _Capsule_Walllength;}
    double WindowD()                         const {return _WindowD;}
    double EndcapD()                         const {return _EndcapD;}
    double AirD()                            const {return _AirD;}
    double offsetX_HPGe()                    const {return _offsetX_HPGe;}
    double offsetY_HPGe()                    const {return _offsetY_HPGe;}
    bool   pinBuild()                        const {return _pinBuild;}
    double pinR()                            const {return _pinR;}


    CLHEP::Hep3Vector const &  originInMu2e() const { return _originInMu2e; }
    CLHEP::HepRotation const & rotation()     const { return _rotation; }

    //double zBegin()          const { return _originInMu2e.z() - zHalfLength(); }
    //double zEnd()            const { return _originInMu2e.z() + zHalfLength(); }


    // Genreflex can't do persistency of vector<HPGeDetector> without a default constructor
    HPGeDetector() {}
  private:

    bool               _build;
    std::string        _crystalMaterial;
    std::string        _holeMaterial;
    std::string        _windowMaterial;
    std::string        _wallMaterial;
    std::string        _capsuleMaterial;
    std::string        _capsuleInteriorMaterial;
    std::string        _capsuleMylarMaterial;
    double _EndcapR;
    double _EndcapL;
    double _CrystalR;
    double _CrystalL;
    double _CrystalEdgeR;
    double _Z_HPGe;
    double _HoleR;
    double _HoleL;
    double _HoleBottomR;
    double _Capsule_RadialGap;
    double _Capsule_Wallthick;
    double _Capsule_Windowthick;
    double _Capsule_Mylarthick;
    double _Capsule_Endthick;
    double _Capsule_Walllength;
    double _WindowD;
    double _EndcapD;
    double _AirD;
    double _offsetX_HPGe;
    double _offsetY_HPGe;
    bool               _pinBuild;
    double             _pinR;
    std::string        _pinMaterial;

    CLHEP::Hep3Vector  _originInMu2e;
    CLHEP::HepRotation _rotation; // wrt to parent volume

  };

}

#endif/*STMGeom_HPGeDetector_hh*/
