//
// David Norvil Brown, University of Louisville, March 2016
//
// Build Electronic Racks, Pipes, etc.  (AKA Services)

#include "Offline/Mu2eG4/inc/constructServicesGeom.hh"

#include "CLHEP/Vector/TwoVector.h"
#include "CLHEP/Vector/ThreeVector.h"
#include "CLHEP/Vector/Rotation.h"
#include "CLHEP/Units/SystemOfUnits.h"
#include "cetlib_except/exception.h"

// Include each ServicesGeom element here...
#include "Offline/ServicesGeom/inc/Pipe.hh"
#include "Offline/ServicesGeom/inc/ElectronicRack.hh"

// etc...
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include "Offline/GeometryService/inc/G4GeometryOptions.hh"
#include "Offline/DetectorSolenoidGeom/inc/DetectorSolenoid.hh"
#include "Offline/GeometryService/inc/WorldG4.hh"
#include "Offline/Mu2eG4/inc/findMaterialOrThrow.hh"
#include "Offline/Mu2eG4Helper/inc/VolumeInfo.hh"
#include "Offline/GeomPrimitives/inc/Torus.hh"
#include "Offline/GeomPrimitives/inc/TorusParams.hh"
#include "Offline/GeomPrimitives/inc/Tube.hh"
#include "Offline/GeomPrimitives/inc/TubsParams.hh"
#include "Offline/ConfigTools/inc/SimpleConfig.hh"
#include "Offline/Mu2eG4/inc/nestBox.hh"
#include "Offline/Mu2eG4/inc/nestTubs.hh"
#include "Offline/Mu2eG4/inc/nestTorus.hh"
#include "Offline/Mu2eG4/inc/finishNesting.hh"
#include "Offline/GeneralUtilities/inc/OrientationResolver.hh"
#include "Offline/ProductionSolenoidGeom/inc/PSEnclosure.hh"
#include "Offline/Mu2eG4Helper/inc/Mu2eG4Helper.hh"

// G4 includes
#include "Geant4/G4Material.hh"
#include "Geant4/G4Color.hh"
#include "Geant4/G4Orb.hh"
#include "Geant4/G4Box.hh"
#include "Geant4/G4Tubs.hh"
#include "Geant4/G4Cons.hh"
#include "Geant4/G4SubtractionSolid.hh"
#include "Geant4/G4TwoVector.hh"
#include "Geant4/G4NistManager.hh"

#include "Geant4/G4LogicalVolume.hh"

#include <vector>
#include <sstream>
#include <algorithm>
#include <iostream>
#include <string>
#include <array>

namespace mu2e {


  void constructServicesGeom(const VolumeInfo& parent, const SimpleConfig& config) {

    GeomHandle<Pipe>   pipeSet;
    GeomHandle<ElectronicRack>   rackSet;

    // Utility for converting orientations to rotations
    OrientationResolver* OR = new OrientationResolver();

    // Get config info
    const auto geomOptions = art::ServiceHandle<GeometryService>()->geomOptions();
    geomOptions->loadEntry( config, "services",       "services");
    geomOptions->loadEntry( config, "electronicRack", "electronicRack");
    geomOptions->loadEntry( config, "pipe",           "pipe");
    geomOptions->loadEntry( config, "psEnclosure", "psEnclosure");

    const bool electronicRackIsVisible = geomOptions->isVisible("electronicRack");
    const bool electronicRackIsSolid   = geomOptions->isSolid("electronicRack");
    const bool pipeIsVisible           = geomOptions->isVisible("pipe");
    const bool pipeIsSolid             = geomOptions->isSolid("pipe");
    const bool doSurfaceCheck          = geomOptions->doSurfaceCheck("services");
    const bool forceAuxEdgeVisible     = geomOptions->forceAuxEdgeVisible("services");
    const bool placePV                 = geomOptions->placePV("services");


    // Load PSEnclosure for PS vacuum pipe subtracted volume
    GeomHandle<PSEnclosure> pse;
    double consParams[7] = { pse->shellCone().innerRadius1(),
      pse->shellCone().outerRadius1(),
      pse->shellCone().innerRadius2(),
      pse->shellCone().outerRadius2(),
      pse->shellCone().halfLength(),
      pse->shellCone().phi0(),
      pse->shellCone().deltaPhi() };
    CLHEP::Hep3Vector extraOffset(0.,0.,pse->getExtraOffset());

    G4Cons *psEnclosureFull = new G4Cons("PSEnclosureShellFull",0.,consParams[1],
                                     0.,consParams[3],consParams[4],consParams[5],
                                     consParams[6]);

    Mu2eG4Helper* _helper = &(*art::ServiceHandle<Mu2eG4Helper>());

    // *******************************************************
    // ==> Make Pipes <========
    // *******************************************************

    // Load up the vectors needed for building.
    std::vector<int>            nPipes = pipeSet->getNPipes();
    std::vector<int>            nComps = pipeSet->getNComponentsInPipe();
    std::vector<Pipe::Flavor>   pFlav  = pipeSet->getFlavor();
    std::vector<std::string>    pFill  = pipeSet->getFillMaterialNames();

    std::vector<std::vector<CLHEP::Hep3Vector> > pCent = pipeSet->getCentersOfPipes();
    std::vector<std::vector<std::string> > pOrient = pipeSet->getOrientations();
    std::vector<std::vector<double> > pLeng = pipeSet->getLengths();

    std::vector<std::vector<double> > cInRad = pipeSet->getInnerRads();
    std::vector<std::vector<double> > cOutRad = pipeSet->getOuterRads();
    std::vector<std::vector<std::string> > cMats = pipeSet->getMaterialNames();
    std::vector<std::vector<double> > cUOff = pipeSet->getUOffsets();
    std::vector<std::vector<double> > cVOff = pipeSet->getVOffsets();

    // ***************************************************
    // *** Loop over the types and construct all *********
    // ***************************************************

    for ( unsigned int it = 0; it < nPipes.size(); it++ ) {

      int nPipe = nPipes[it];
      int nComp = nComps[it];
      bool isBend = ( pFlav[it] == Pipe::Flavor::bend );

      std::string fillMat = pFill[it];

      // *** Now loop over the individual pipes ***
      for ( int ip = 0; ip < nPipe; ip++ ) {
        // skip obsolete pump pipes
        if (!isBend && it== 2 && ( ip == 0 || ip == 2 ) )  continue;

        double len = pLeng[it][ip];
        // Make the container ("mother") volume for the type.
        TubsParams  pipeParams(0.0,cOutRad[it][0],len/2.0);
        TorusParams bendParams(0.0,cOutRad[it][0],len);

        std::ostringstream motherTubeName;
        if ( isBend ) {
          motherTubeName << "pBendType" << it+1 << "PBend" << ip+1;
        } else {
            motherTubeName << "pipeType" << it+1 << "Pipe" << ip+1;
        }

        std::ostringstream motherName;
        if ( isBend ) {
          motherName << "pBendLogicVolType" << it+1 << "PBend" << ip+1;
        } else {
            motherName << "pipeLogicVolType" << it+1 << "Pipe" << ip+1;
        }

        CLHEP::HepRotation* pipeRotat = new
          CLHEP::HepRotation(CLHEP::HepRotation::IDENTITY);
        OR->getRotationFromOrientation( *pipeRotat, pOrient[it][ip] );

        CLHEP::Hep3Vector pipePosInMu2e = pCent[it][ip]
          - parent.centerInMu2e();

        VolumeInfo motherLogVol;
        if ( isBend ) {
          motherLogVol = nestTorus(motherName.str(),
                                   bendParams,
                                   findMaterialOrThrow(fillMat),
                                   pipeRotat,
                                   pipePosInMu2e,
                                   parent,
                                   ip,
                                   pipeIsVisible,
                                   G4Colour::Magenta(),
                                   pipeIsSolid,
                                   forceAuxEdgeVisible,
                                   placePV,
                                   doSurfaceCheck);
        } else {
          if (it ==3 && ip==0){
            // build the full pipe
            G4VSolid* vacuumTub = new G4Tubs("PSVacuumPipeFull", 0., cOutRad[it][ip], len/2., 0., CLHEP::twopi);
            G4RotationMatrix* inverseRotation =  new G4RotationMatrix(pipeRotat->inverse());
            G4RotationMatrix rotRel = *pipeRotat;

            // subtract PS Ecnclosure outer shell
            G4ThreeVector transRel =
              rotRel * (pse->shellCone().originInMu2e() + extraOffset - pCent[it][ip]);

            G4SubtractionSolid* aSolid =
              new G4SubtractionSolid ( "pipeFirstCut",
                                       vacuumTub,
                                       psEnclosureFull,
                                       inverseRotation,
                                       transRel);
            // subtract the vacuum pump
            int it2=6;
            int ip2=0;
            CLHEP::HepRotation* vacuumPumpRotation = new
              CLHEP::HepRotation(CLHEP::HepRotation::IDENTITY);
            OR->getRotationFromOrientation( *vacuumPumpRotation, pOrient[it2][ip2] );
            G4Tubs* vacuumPump = new G4Tubs("PSVacuumPump", 0., cOutRad[it2][ip2], pLeng[it2][ip2]/2, 0., CLHEP::twopi);
            auto* rotRel2 = new G4RotationMatrix( *vacuumPumpRotation * pipeRotat->inverse() );
            G4ThreeVector transRel2 =
              *pipeRotat * (pCent[it2][ip2]-pCent[it][ip]);

            G4SubtractionSolid* aSolid2 =
                  new G4SubtractionSolid ( motherName.str(),
                                           aSolid,
                                           vacuumPump,
                                           rotRel2,
                                           transRel2);
            G4ThreeVector _hallOriginInMu2e = parent.centerInMu2e();
            VolumeInfo motherPipeVol(motherName.str(),
                         pCent[it][ip] - _hallOriginInMu2e,
                         parent.centerInWorld);
            motherPipeVol.solid = aSolid2;
            motherPipeVol.solid->SetName(motherPipeVol.name);
            motherLogVol = motherPipeVol;
            VolumeInfo useAsParent = _helper->locateVolInfo( parent.name );
            finishNesting(motherLogVol,
                          findMaterialOrThrow(fillMat),
                          pipeRotat,
                          pipePosInMu2e,  // offset
                          useAsParent.logical,
                          0,
                          G4Colour::Blue(),
                          motherName.str()
                          );
          }
          else {
            motherLogVol = nestTubs(motherName.str(),
                                    pipeParams,
                                    findMaterialOrThrow(fillMat),
                                    pipeRotat,
                                    pipePosInMu2e,
                                    parent.logical,
                                    ip,
                                    pipeIsVisible,
                                    G4Colour::Magenta(),
                                    pipeIsSolid,
                                    forceAuxEdgeVisible,
                                    placePV,
                                    doSurfaceCheck);
          }
        } // end of making mother logical if isBend, etc

        for ( int ic = 0; ic < nComp; ic++ ) {
          // Create a tube for each "component" pipe and embed in the mother
          // Logical volume
          if ((it==2 || it==6) && ic==1) len=cVOff[it][ic]; // special case: pump oil (DS and PS diffusion pumps)
          TubsParams componentParams(cInRad[it][ic],cOutRad[it][ic],len/2.0);
          TorusParams compTorParams(cInRad[it][ic],cOutRad[it][ic],len-cUOff[it][ic]);

          std::ostringstream compName;
          if ( isBend ) {
            compName << "pBendType" << it+1 << "PBend" << ip+1 <<
            "Component" << ic+1;
          } else {
            compName << "pipeType" << it+1 << "Pipe" << ip+1 <<
            "Component" << ic+1;
          }

          // Until we place it, the mother should be centered at 0,0,0
          // So place relative to that using u- and v-components and w=0.
          CLHEP::Hep3Vector posComp(cUOff[it][ic],cVOff[it][ic],0.0);
          // Special for DS and PS pump oil: place it at the bottom of the pump
          if ((it==2 || it==6) && ic==1){
            posComp.setY(0.);
            posComp.setZ(pLeng[it][ip]/2.-len/2.);
          }
          CLHEP::Hep3Vector tPosComp(0.0,0.0,cVOff[it][ic]);
          if ( isBend ) {
            nestTorus ( compName.str(), compTorParams,
                        findMaterialOrThrow(cMats[it][ic]),
                        0, tPosComp, motherLogVol,
                        ic,
                        pipeIsVisible,
                        G4Colour::Magenta(),
                        pipeIsSolid,
                        forceAuxEdgeVisible,
                        placePV,
                        doSurfaceCheck);
          } else {
            if (it ==3 && ip==0){

              double len = pLeng[it][ip];
              G4VSolid* vacuumTub = new G4Tubs("PipeFull",cInRad[it][ic],cOutRad[it][ic],len/2.0, 0., CLHEP::twopi);
              G4RotationMatrix* inverseRotation =  new G4RotationMatrix(pipeRotat->inverse());
              G4RotationMatrix rotRel = *pipeRotat;
              G4ThreeVector transRel =
                rotRel * (pse->shellCone().originInMu2e() + extraOffset - pCent[it][ip]);

              G4SubtractionSolid* aSolid =
                new G4SubtractionSolid ( "FirstPipeShellCut",
                                         vacuumTub,
                                         psEnclosureFull,
                                         inverseRotation,
                                         transRel);

              // subtract the vacuum pump
              int it2=6;
              int ip2=0;
              CLHEP::HepRotation* vacuumPumpRotation = new
                CLHEP::HepRotation(CLHEP::HepRotation::IDENTITY);
              OR->getRotationFromOrientation( *vacuumPumpRotation, pOrient[it2][ip2] );
              G4Tubs* vacuumPump = new G4Tubs("PSVacuumPump", 0., cOutRad[it2][ip2], pLeng[it2][ip2]/2, 0., CLHEP::twopi);
              auto* rotRel2 = new G4RotationMatrix( *vacuumPumpRotation * pipeRotat->inverse() );
              G4ThreeVector transRel2 =
                *pipeRotat * (pCent[it2][ip2]-pCent[it][ip]);

              G4SubtractionSolid* aSolid2 =
                new G4SubtractionSolid ( compName.str(),
                                         aSolid,
                                         vacuumPump,
                                         rotRel2,
                                         transRel2);
              G4ThreeVector _hallOriginInMu2e = parent.centerInMu2e();
              VolumeInfo pipe4(compName.str(),
                               pCent[it][ip]-_hallOriginInMu2e,
                               parent.centerInWorld);
              pipe4.solid = aSolid2;
              pipe4.solid->SetName(pipe4.name);
              VolumeInfo useAsParent = _helper->locateVolInfo( parent.name );
              finishNesting(pipe4,
                          findMaterialOrThrow(cMats[it][ic]),
                          0,
                          posComp,  // offset
                          motherLogVol.logical,
                          0,
                          G4Colour::Red(),
                          compName.str()
                          );
            }
            else {
              if (it==6 && ic==0){
                double len = pLeng[it][ip];
                G4VSolid* vacuumTub = new G4Tubs("PipeFull",cInRad[it][ic],cOutRad[it][ic],len/2.0, 0., CLHEP::twopi);
                int it2=3;
                int ip2=0;
                CLHEP::HepRotation* highCondLineRotation = new
                  CLHEP::HepRotation(CLHEP::HepRotation::IDENTITY);
                OR->getRotationFromOrientation( *highCondLineRotation, pOrient[it2][ip2] );

                G4Tubs* highCondLine = new G4Tubs("HighCondLine", 0., cOutRad[it2][ip2], pLeng[it2][ip2]/2.+100., 0., CLHEP::twopi);

                auto* rotRel = new G4RotationMatrix( *highCondLineRotation * pipeRotat->inverse() );
                G4ThreeVector transRel =
                  *pipeRotat * (pCent[it2][ip2]-pCent[it][ip]);

                G4SubtractionSolid* aSolid =
                  new G4SubtractionSolid ( compName.str(),
                                           vacuumTub,
                                           highCondLine,
                                           rotRel,
                                           transRel);
                G4ThreeVector _hallOriginInMu2e = parent.centerInMu2e();
                VolumeInfo pipe7(compName.str(),
                                 pCent[it][ip]-_hallOriginInMu2e,
                                 parent.centerInWorld);
                pipe7.solid = aSolid;
                pipe7.solid->SetName(pipe7.name);
                VolumeInfo useAsParent = _helper->locateVolInfo( parent.name );
                finishNesting(pipe7,
                              findMaterialOrThrow(cMats[it][ic]),
                              0,
                              posComp,  // offset
                              motherLogVol.logical,
                              0,
                              G4Colour::Red(),
                              compName.str()
                              );
              }
              else{
                nestTubs( compName.str(),  componentParams,
                          findMaterialOrThrow(cMats[it][ic]),
                          0, posComp, motherLogVol,
                          ic,
                          pipeIsVisible,
                          G4Colour::Magenta(),
                          pipeIsSolid,
                          forceAuxEdgeVisible,
                          placePV,
                          doSurfaceCheck);
              }
            }
          } // end of if isBend
        } // end of loop over components

      } // end of loop over pipes of this type.

    } // end of loop over pipe types

    //----------------------------------------------------------------
    // Electronics Rack Boxes <=====
    //----------------------------------------------------------------
    // Fill the vectors of information about the boxes that are
    // the racks

    std::vector<std::vector<double> > dimsER = rackSet->getBoxDimensions();
    std::vector<std::string> matsER = rackSet->getMaterialNames();
    std::vector<CLHEP::Hep3Vector> sitesER = rackSet->getCentersOfBoxes();
    std::vector<std::string> orientsER = rackSet->getOrientations();

    int nBoxER = dimsER.size();

    for(int i = 0; i < nBoxER; i++)
   {

        // Dimensions for this rack
        std::vector<double> lwhsER = dimsER[i];

        //  Make the name of the box
        std::ostringstream nameER;
        nameER << "ElectronicRackBox_" << i+1 ;

        // Make the needed rotation by parsing orientation
        CLHEP::HepRotation* itsRotatER= new
          CLHEP::HepRotation(CLHEP::HepRotation::IDENTITY);
        std::string orientInitER = orientsER[i];

        OR->getRotationFromOrientation(*itsRotatER, orientInitER);

        // Build each box here

        nestBox( nameER.str(), lwhsER, findMaterialOrThrow(matsER[i]),
                 itsRotatER, sitesER[i]-parent.centerInMu2e(),
                 parent.logical,
                 0,
                 electronicRackIsVisible,
                 G4Colour::Magenta(),
                 electronicRackIsSolid,
                 forceAuxEdgeVisible,
                 placePV,
                 doSurfaceCheck);
   } // end loop over ElectronicRack boxes


  } // end of constructServicesGeom fn

} // namespace mu2e

