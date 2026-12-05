//
// Construct VirtualDetectors
//
//

#include <iostream>
#include <iomanip>
#include <cmath>

// Framework includes
#include "messagefacility/MessageLogger/MessageLogger.h"

// Mu2e includes
#include "Offline/GeometryService/inc/VirtualDetectorMaker.hh"
#include "Offline/GeometryService/inc/VirtualDetector.hh"
#include "Offline/ConfigTools/inc/SimpleConfig.hh"
#include "Offline/CosmicRayShieldGeom/inc/CosmicRayShield.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/GeometryService.hh"
#include "Offline/GeometryService/inc/Mu2eEnvelope.hh"
#include "Offline/ProtonBeamDumpGeom/inc/ProtonBeamDump.hh"
#include "Offline/BeamlineGeom/inc/Beamline.hh"
#include "Offline/BeamlineGeom/inc/Collimator_TS1.hh"
#include "Offline/ProductionSolenoidGeom/inc/PSVacuum.hh"
#include "Offline/ProductionSolenoidGeom/inc/PSEnclosure.hh"
#include "Offline/DetectorSolenoidGeom/inc/DetectorSolenoid.hh"
#include "Offline/ExtinctionMonitorFNAL/Geometry/inc/ExtMonFNALBuilding.hh"
#include "Offline/ExtinctionMonitorFNAL/Geometry/inc/ExtMonFNAL.hh"
#include "Offline/StoppingTargetGeom/inc/StoppingTarget.hh"
#include "Offline/ProductionTargetGeom/inc/ProductionTarget.hh"
#include "Offline/DetectorSolenoidGeom/inc/DetectorSolenoidShielding.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/DataProducts/inc/VirtualDetectorId.hh"
#include "Offline/PTMGeom/inc/PTM.hh"
#include "Offline/STMGeom/inc/STM.hh"

#include "Offline/CalorimeterGeom/inc/DiskCalorimeter.hh"

//#include "Mu2eG4Helper/inc/Mu2eG4Helper.hh"
//#include "Mu2eG4Helper/inc/VolumeInfo.hh"

using namespace std;
using namespace CLHEP;

namespace mu2e {

  std::unique_ptr<VirtualDetector> VirtualDetectorMaker::make(const SimpleConfig& c) {

    unique_ptr<VirtualDetector> vd(new VirtualDetector());

    art::ServiceHandle<GeometryService> geom;

    vd = unique_ptr<VirtualDetector>(new VirtualDetector());

    if(c.getBool("hasVirtualDetector",false)) {

      const double vdHL = c.getDouble("vd.halfLength",0.01*mm);
      vd->_halfLength = vdHL;

      // Add configurable control for verbosity.
      const int verbosityLevel = c.getInt("vd.verbosityLevel",0);

      // Need some data from other subsystems
      GeomHandle<Beamline> bg;
      double solenoidOffset = bg->solenoidOffset();

      // VD Coll1_In and Coll1_Out are at the front and back of
      // collimator 1, which is placed inside TS1.

      double coll1HL = bg->getTS().getColl1().halfLength();
      double coll1ColLen = bg->getTS().getColl1().collarHalfLength() * 2.0;
      const HepRotation *ts1rot = bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS1,
                                                        TransportSolenoid::TSRadialPart::IN)->getRotation();
      Hep3Vector   ts1pos = bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS1,
                                                  TransportSolenoid::TSRadialPart::IN)->getGlobal();

      Hep3Vector coll1pos = bg->getTS().getColl1().getLocal();
      double zDiff = bg->getTS().getColl1().collarMarginZ();


      Hep3Vector deltaZ1(0,0,coll1HL-vdHL);
      Hep3Vector deltaZ1Collar(0,0,coll1HL - vdHL - zDiff);
      Hep3Vector deltaZ0Collar(0,0,coll1HL - coll1ColLen - zDiff + vdHL);

      vd->addVirtualDetector( VirtualDetectorId::Coll1_In,
                               ts1pos, ts1rot, coll1pos-deltaZ1);
      vd->addVirtualDetector( VirtualDetectorId::Coll1_Out,
                               ts1pos, ts1rot, coll1pos+deltaZ1);
      vd->addVirtualDetector( VirtualDetectorId::Coll1_pBarCollar_Out,
                              ts1pos, ts1rot, coll1pos+deltaZ1Collar);
      vd->addVirtualDetector( VirtualDetectorId::Coll1_pBarCollar_In,
                              ts1pos, ts1rot, coll1pos+deltaZ0Collar);

      //************************************************************
      // VD TS2_Bend, TS4_Bend are placed at the nominal beamline in
      // the centers of the bends of TS2 and TS4.  DNB (Lou) 17 Jan 2016

      // This gives us the center of curvature of the bend
      Hep3Vector   ts2pos = bg->getTS().getTSCryo(
            TransportSolenoid::TSRegion::TS2,
            TransportSolenoid::TSRadialPart::IN)->getGlobal();

      // Now displace from center of curvature to nominal beamline
      double rTor = bg->getTS().torusRadius();

      // Because of rotation of the torus 90 degrees, have to switch put
      // desire z-displacement in negative y-direction...
      Hep3Vector displace(rTor*sin(45.0*CLHEP::deg),
                          -rTor*cos(45.0*CLHEP::deg),0.0);

      const HepRotation *ts2rot =
              bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS2,
                                    TransportSolenoid::TSRadialPart::IN)->getRotation();

      vd->addVirtualDetector( VirtualDetectorId::TS2_Bend,
                              ts2pos, ts2rot, displace);

      Hep3Vector   ts4pos = bg->getTS().getTSCryo(
            TransportSolenoid::TSRegion::TS4,
            TransportSolenoid::TSRadialPart::IN)->getGlobal();

      const HepRotation *ts4rot =
              bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS4,
                                    TransportSolenoid::TSRadialPart::IN)->getRotation();

      vd->addVirtualDetector( VirtualDetectorId::TS4_Bend,
                              ts4pos, ts4rot, -displace );

      //***************************************************
      // VD Coll31_In, Coll31_Out, Coll32_In, Coll32_Out are placed
      // around two sections of collimator 3

      double coll31HL = bg->getTS().getColl31().halfLength();
      double coll32HL = bg->getTS().getColl32().halfLength();

      const HepRotation *ts3rot = bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS3,
                                                        TransportSolenoid::TSRadialPart::IN)->getRotation();
      Hep3Vector   ts3pos = bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS3,
                                                  TransportSolenoid::TSRadialPart::IN)->getGlobal();

      Hep3Vector coll31pos = bg->getTS().getColl31().getLocal();
      Hep3Vector coll32pos = bg->getTS().getColl32().getLocal();
      Hep3Vector deltaZ31(0,0,coll31HL-vdHL);
      Hep3Vector deltaZ32(0,0,coll32HL-vdHL);

      vd->addVirtualDetector( VirtualDetectorId::Coll31_In,
                               ts3pos, ts3rot, coll31pos-deltaZ31);
      vd->addVirtualDetector( VirtualDetectorId::Coll31_Out,
                               ts3pos, ts3rot, coll31pos+deltaZ31);
      vd->addVirtualDetector( VirtualDetectorId::Coll32_In,
                               ts3pos, ts3rot, coll32pos-deltaZ32);
      vd->addVirtualDetector( VirtualDetectorId::Coll32_Out,
                               ts3pos, ts3rot, coll32pos+deltaZ32);

      // VD Coll5_In, Coll5_Out are at the front and back of collimator
      // 5, which is placed inside TS5.

      double coll5HL = bg->getTS().getColl51().halfLength();

      const HepRotation *ts5rot = bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS5,
                                                        TransportSolenoid::TSRadialPart::IN)->getRotation();
      Hep3Vector   ts5pos = bg->getTS().getTSCryo(TransportSolenoid::TSRegion::TS5,
                                                        TransportSolenoid::TSRadialPart::IN)->getGlobal();
      Hep3Vector coll5pos = bg->getTS().getColl51().getLocal();


      Hep3Vector deltaZ5(0,0,coll5HL-vdHL);

      vd->addVirtualDetector( VirtualDetectorId::Coll5_In,
                               ts5pos, ts5rot, coll5pos-deltaZ5);
      vd->addVirtualDetector( VirtualDetectorId::Coll5_Out,
                               ts5pos, ts5rot, coll5pos+deltaZ5);

      // VD ST_In, ST_Out are placed inside DS2, just before and after
      // stopping target

      GeomHandle<StoppingTarget> target;
      GeomHandle<DetectorSolenoid> ds;

      const CLHEP::Hep3Vector ds2centerInMu2e(ds->position().x(), ds->position().y(), ds->vac_zLocDs23Split() - ds->vac_halfLengthDs2());
      const Hep3Vector targetOffset(target->centerInMu2e() - ds2centerInMu2e);
      Hep3Vector shift(0., 0., vdHL + target->cylinderLength()/2);

      vd->addVirtualDetector( VirtualDetectorId::ST_In,
                               ds2centerInMu2e, 0, targetOffset-shift);
      vd->addVirtualDetector( VirtualDetectorId::ST_Out,
                               ds2centerInMu2e, 0, targetOffset+shift);


      /*******new virtual detector for STM Upstream halfway between coll5Out and STIn   ****/

      // Both ends in the Mu2e frame: coll5pos is local to TS5 and targetOffset
      // is relative to the DS2 center, so they cannot be mixed directly.
      const double coll5OutZ = vd->getGlobal(VirtualDetectorId::Coll5_Out).z();
      const double stInZ     = vd->getGlobal(VirtualDetectorId::ST_In).z();
      if ( verbosityLevel > 0 ) {
        std::cout << "STMUpstream between Coll5_Out z = " << coll5OutZ << " and ST_In z = " << stInZ << std::endl;
      }
      const Hep3Vector STMOffset(targetOffset.x()-shift.x(),targetOffset.y()-shift.y(), 0.5*(coll5OutZ+stInZ) - ds2centerInMu2e.z());
      vd->addVirtualDetector( VirtualDetectorId::STMUpstream,
                              ds2centerInMu2e,0,STMOffset);



      if (c.getBool("hasTracker",false)){

        ostringstream vdName(VirtualDetectorId::name(VirtualDetectorId::TT_Mid));

        if(StrawId::_nplanes%2!=0){
          throw cet::exception("GEOM")
            << "This virtual detector " << vdName.str()
            << " can only be placed if the Tracker has an even number of planes \n";
        }

        Tracker const & tracker = *(GeomHandle<Tracker>());
        Hep3Vector ttOffset(-solenoidOffset,0.,tracker.g4Tracker()->z0());

        // VD TT_Mid is placed inside the tracker mother volume in the
        // middle of the tracker shifted by the half length of vd
        // VD TT_MidInner is placed inside the tracker at the same z position as
        // VD TT_Mid but from radius 0 to the inner radius of the tracker
        // mother volume. However, its mother volume is DS3Vacuum
        // which has a different offset. We will use the global offset
        // here (!) as DS is not in the geometry service yet


        Hep3Vector vdTTMidOffset(0.,0.,0.);
        // Version 4 adds brass rings in Tracker, have to move vd to the side
        if ( c.getBool("TrackerHasBrassRings",false) ) vdTTMidOffset.setZ(10.1);

        vd->addVirtualDetector( VirtualDetectorId::TT_Mid,
                                 ttOffset, 0, vdTTMidOffset);

        vd->addVirtualDetector( VirtualDetectorId::TT_MidInner,
                                 ttOffset, 0, vdTTMidOffset);

        //       if (verbosityLevel >0) {
        //         for ( int vdId=11; vdId<=12; ++vdId) {
        //           cout << __func__ << " VD " << vdId << " offsets L, G " <<
        //             vd->getLocal(vdId) << ", " <<
        //             vd->getGlobal(vdId) << endl;
        //         }
        //       }

        // Optional virtual detectors on the upstream face of the front-end
        // board (FEB) of every second tracker plane, plus one behind the last
        // plane.  Off unless a geometry explicitly asks for them.
        if ( c.getBool("hasTrackerFEBVirtualDetectors",false) ){
          TubsParams planeEnvelope = tracker.g4Tracker()->getPlaneEnvelopeParams();
          double dzplane = planeEnvelope.zHalfLength();
          for ( int ipln=0; ipln<StrawId::_nplanes+1; ipln+=2 ){
            Hep3Vector vdTracker_FEB_offset(0.,0.,0.);
            double zplane;
            double z_Tracker_FEB;
            if (ipln < StrawId::_nplanes){
              zplane = tracker.getPlane(ipln).origin().z();
              z_Tracker_FEB = zplane-dzplane-vdHL;
            }
            else{
              zplane = -tracker.getPlane(0).origin().z();
              z_Tracker_FEB = zplane+dzplane+vdHL;
            }
            vdTracker_FEB_offset.setZ(z_Tracker_FEB);

            if ( verbosityLevel > 0 ) {
              cout << " z_Tracker_FEB_" << ipln/2 << "=" << z_Tracker_FEB
                   << " zplane=" << zplane << " dzplane=" << dzplane << endl;
            }

            int vdId = VirtualDetectorId::Tracker_FEB_0_SurfIn+ipln/2;
            vd->addVirtualDetector( vdId, ttOffset, 0, vdTracker_FEB_offset);
          }
        }

        // Global position is in Mu2e coordinates; local position in the detector system.
        double zFrontGlobal = tracker.g4Tracker()->mother().position().z()-tracker.g4Tracker()->mother().tubsParams().zHalfLength()-vdHL;
        double zBackGlobal  = tracker.g4Tracker()->mother().position().z()+tracker.g4Tracker()->mother().tubsParams().zHalfLength()+vdHL;
        double zFrontLocal  = zFrontGlobal - tracker.g4Tracker()->z0();
        double zBackLocal   = zBackGlobal  - tracker.g4Tracker()->z0();

        Hep3Vector vdTTFrontOffset(0.,
                                   0.,
                                   zFrontLocal);

        // VD TT_FrontHollow is placed outside the tracker mother
        // volume in front of the tracker "outside" of the proton
        // absorber


        // formally VD TT_FrontHollow, TT_FrontPA are placed in DS3Vacuum, but it is a
        // complicated subtraction volume, so we pretend to place them in
        // the Tracker and rely on the global offsets in the mu2e
        // detector frame (note that their local offsets are wrt Tracker)

        vd->addVirtualDetector( VirtualDetectorId::TT_FrontHollow,
                                 ttOffset,
                                 0,
                                 vdTTFrontOffset);

        // we add another VD detector at the same Z "inside" the proton absorber

        if (c.getBool("hasProtonAbsorber",false)){

          vd->addVirtualDetector(  VirtualDetectorId::TT_FrontPA,
                                    ttOffset,
                                    0,
                                    vdTTFrontOffset);
        }

        Hep3Vector vdTTBackOffset(0.,
                                  0.,
                                  zBackLocal);

        vd->addVirtualDetector( VirtualDetectorId::TT_Back,
                                 ttOffset,
                                 0,
                                 vdTTBackOffset);

        // these next two detectors are also thin, but they are not disks but cylinders
        // placed on the inner and outer surface of the tracker envelope

        Hep3Vector vdTTOutSurfOffset(0.,0.,tracker.g4Tracker()->mother().position().z()-tracker.g4Tracker()->z0());

        vd->addVirtualDetector( VirtualDetectorId::TT_OutSurf,
                                 ttOffset, 0, vdTTOutSurfOffset);

        vd->addVirtualDetector( VirtualDetectorId::TT_InSurf,
                                 ttOffset, 0, vdTTOutSurfOffset);

      }

      if(geom->hasElement<ExtMonFNALBuilding>() && c.getBool("extMonFNAL.filter.vd.enabled", false)) {
        CLHEP::Hep3Vector vzero;
        // These detectors will be placed in the collimator channels.
        // Computing offsets here is inconvenient. Just ignore them.
        vd->addVirtualDetector(VirtualDetectorId::EMFC1Entrance, vzero, 0, vzero);
        vd->addVirtualDetector(VirtualDetectorId::EMFC1Exit, vzero, 0, vzero);
        vd->addVirtualDetector(VirtualDetectorId::EMFC2Entrance, vzero, 0, vzero);
        vd->addVirtualDetector(VirtualDetectorId::EMFC2Exit, vzero, 0, vzero);
      }

      // This VD is related to PS
      if(true) {
        const CLHEP::Hep3Vector vzero(0,0,0);

        // This detector will be placed on the front (-Z direction) exit of PS.
        // Computing offsets in G4 since PS is not in GeomHandle.
        vd->addVirtualDetector(VirtualDetectorId::PS_FrontExit,
                                vzero, 0, vzero
                                );

        if (c.getBool("targetPS.hasVD.backward",false)) {

                GeomHandle<ProductionTarget> tgt;
                const CLHEP::Hep3Vector vBCKWOff(0,0,-tgt->halfLength()+c.getDouble("vd.halfLength",0.0));

                vd->addVirtualDetector(VirtualDetectorId::PT_Back,
                                        vzero, 0, vBCKWOff
                                        );
        }
        if (c.getBool("targetPS.hasVD.forward",false)) {

                GeomHandle<ProductionTarget> tgt;
                const CLHEP::Hep3Vector vFRNWOff(0,0,tgt->halfLength()-c.getDouble("vd.halfLength",0.0));

                vd->addVirtualDetector(VirtualDetectorId::PT_Front,
                                        vzero, 0, vFRNWOff
                                        );
        }

      }

      if(c.getBool("vd.ExtMonCommonPlane.enabled", false)) {
        // Position and half length of this detector are best computed
        // in one place.  Since the VirtualDetector data structure
        // does not store half size, we'll do the computations later.
        vd->addVirtualDetector(VirtualDetectorId::ExtMonCommonPlane, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
      }


      if(c.getBool("vd.ProtonBeamDumpCoreFace.enabled", false)) {
        // Position and half length of this detector are best computed
        // in one place.  Since the VirtualDetector data structure
        // does not store half size, we'll do the computations later.
        vd->addVirtualDetector(VirtualDetectorId::ProtonBeamDumpCoreFace, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
      }

      if(c.hasName("extMonFNAL.vd.enabled")) {
        throw cet::exception("BADCONFIG")<<"Error: geometry parameter extMonFNAL.vd.enabled is obsolete and should not be used.\n";
      }
      if(geom->hasElement<ExtMonFNAL::ExtMon>() && c.getBool("extMonFNAL.detector.vd.enabled", false)) {
        vd->addVirtualDetector(VirtualDetectorId::EMFDetectorUpEntrance, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFDetectorUpExit, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFDetectorDnEntrance, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFDetectorDnExit, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
      }

      if(geom->hasElement<ExtMonFNAL::ExtMon>() && c.getBool("extMonFNAL.box.vd.enabled", false)) {
        vd->addVirtualDetector(VirtualDetectorId::EMFBoxFront, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFBoxSW, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFBoxBottom, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFBoxBack, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFBoxNE, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
        vd->addVirtualDetector(VirtualDetectorId::EMFBoxTop, CLHEP::Hep3Vector(), 0, CLHEP::Hep3Vector());
      }

      // VD Coll5_OutSurf is at the outer surfaceof the collimator
      // 5, which is placed inside TS5.

      vd->addVirtualDetector( VirtualDetectorId::Coll5_OutSurf,
                               ts5pos, ts5rot, coll5pos);

      // VD DSNeutronShieldExit is at the downstream part of the
      // aperture in the neutron shielding outside of the IFB/VPSP
      if ( c.getBool("vd.DSNeutronShieldExit.build", false ) ) {

//         const std::vector<CLHEP::Hep3Vector>& ENSCBcentersOfBoxes = enscendb->centersOfBoxes();

//         size_t nBox = ENSCBcentersOfBoxes.size();
//         size_t ib;
//         for(ib = 0; ib < nBox; ++ib) {
//           if ( enscendb->hasHole(ib) ) break;
//         }
//         int hID = enscendb->holeIndex(ib);
//         // locations are wrt HallAir
//         // for some reason the location has to be taken from the box and not the hole tbd
//         //        CLHEP::Hep3Vector holeLocation = enscendb->holeLocation(hID);
//        CLHEP::Hep3Vector holeLocation = ENSCBcentersOfBoxes[ib];
        CLHEP::Hep3Vector holeLocation(
                                       c.getDouble("ExtShieldDownstream.detecHoleX")*CLHEP::mm,
                                       c.getDouble("ExtShieldDownstream.detecHoleY")*CLHEP::mm,
                                       c.getDouble("ExtShieldDownstream.detecHoleZ")*CLHEP::mm);
        double holeHalfLength = c.getDouble("ExtShieldDownstream.detecHoleHalflength")*CLHEP::mm;

        // End of bit added by Dave (Louisville) Brown

        GeomHandle<DetectorSolenoid> ds;
        CLHEP::Hep3Vector const & dsP ( ds->position() );
        CLHEP::Hep3Vector vdPositionInMu2e(dsP.x(), dsP.y(),
                                           holeLocation.z() + holeHalfLength + vd->getHalfLength());

        GeomHandle<Mu2eEnvelope> env;
        const CLHEP::Hep3Vector hallFormalCenterInMu2e(
                                                       (env->xmax() + env->xmin())/2.,
                                                       (env->ymax() + env->ymin())/2.,
                                                       (env->zmax() + env->zmin())/2.
                                                       );

        vd->addVirtualDetector( VirtualDetectorId::DSNeutronShieldExit,
                                hallFormalCenterInMu2e,
                                0x0,
                                vdPositionInMu2e - hallFormalCenterInMu2e);


        if ( verbosityLevel > 0) {
           cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::DSNeutronShieldExit) << endl;
           cout << "               at local=" << vd->getLocal(VirtualDetectorId::DSNeutronShieldExit) << " global="<< vd->getGlobal(VirtualDetectorId::DSNeutronShieldExit) <<endl;
        }

      }



      if (c.getBool("hasDiskCalorimeter",true))
      {
        GeomHandle<DiskCalorimeter> cg;

        int vdIdDiskSurf = VirtualDetectorId::EMC_Disk_0_SurfIn;
        int vdIdDiskEdge = VirtualDetectorId::EMC_Disk_0_EdgeIn;
        int vdIdFEBEdge  = VirtualDetectorId::EMC_FEB_0_EdgeIn;
        int vdIdFEBSurf  = VirtualDetectorId::EMC_FEB_0_SurfIn;

        CLHEP::Hep3Vector parentInMu2e = cg->G4Info().get<CLHEP::Hep3Vector>("caloOrigin");

        for (size_t idisk=0;idisk<cg->nDisks();++idisk)
        {
           const auto& thisDisk = cg->disk(idisk);
           const CLHEP::Hep3Vector& sizeDisk = thisDisk.diskInfo().size();
           CLHEP::Hep3Vector posDiskLocal  = thisDisk.diskInfo().origin() - parentInMu2e;
           CLHEP::Hep3Vector posCrateLocal = posDiskLocal + CLHEP::Hep3Vector(0.0,0.0,thisDisk.diskInfo().FEBZOffset());

           CLHEP::Hep3Vector  posFrontDisk = posDiskLocal - CLHEP::Hep3Vector (0,0,sizeDisk.z()/2.0-vdHL);
           CLHEP::Hep3Vector  posBackDisk  = posDiskLocal + CLHEP::Hep3Vector (0,0,sizeDisk.z()/2.0-vdHL);
           CLHEP::Hep3Vector  posInnerDisk = posDiskLocal;

           CLHEP::Hep3Vector  posFrontFEB  = posFrontDisk  - CLHEP::Hep3Vector(0.0,0.0,thisDisk.diskInfo().FEBZOffset());
           CLHEP::Hep3Vector  posBackFEB   = posFrontFEB   + CLHEP::Hep3Vector (0,0,thisDisk.diskInfo().FEBZLength());
           CLHEP::Hep3Vector  posInnerFEB  = (posBackFEB+posFrontFEB)/2.0;

           vd->addVirtualDetector(vdIdDiskSurf, parentInMu2e,0,posFrontDisk);
           ++vdIdDiskSurf;

           vd->addVirtualDetector(vdIdDiskSurf,parentInMu2e,0,posBackDisk);
           ++vdIdDiskSurf;

           vd->addVirtualDetector(vdIdDiskEdge,parentInMu2e,0,posInnerDisk);
           ++vdIdDiskEdge;

           vd->addVirtualDetector(vdIdDiskEdge,parentInMu2e,0,posInnerDisk);
           ++vdIdDiskEdge;

           vd->addVirtualDetector(vdIdFEBSurf,parentInMu2e,0,posFrontFEB);
           ++vdIdFEBSurf;

           vd->addVirtualDetector(vdIdFEBSurf,parentInMu2e,0,posBackFEB);
           ++vdIdFEBSurf;

           vd->addVirtualDetector(vdIdFEBEdge,parentInMu2e,0,posInnerFEB);
           ++vdIdFEBEdge;

           vd->addVirtualDetector(vdIdFEBEdge,parentInMu2e,0,posInnerFEB);
           ++vdIdFEBEdge;
        }
      }

      if ( c.getBool("hasSTM",false) )
      {
      STM const & stmgh = *(GeomHandle<STM>());

      GeomHandle<Mu2eEnvelope> env;
      const CLHEP::Hep3Vector parentPositionInMu2e((env->xmax() + env->xmin())/2.,(env->ymax() + env->ymin())/2.,(env->zmax() + env->zmin())/2.);
      GeomHandle<DetectorSolenoid> ds;
      CLHEP::Hep3Vector const & dsP ( ds->position() );
      const CLHEP::Hep3Vector zeroVector(0.,0.,0.);

      // Reference z of the STM geometry, the same value STMMaker uses. It used to be the downstream edge of CRV
      // sector "D", which the Run 1 CRV does not have (the sector lookup then returned 0 without an error).
      const double stmReferenceZ = c.getDouble("stm.referenceZ");

      // Create a reference position (most things in the STM geometry will be defined w.r.t. this position)
      const CLHEP::Hep3Vector mstmReferencePositionInMu2e(dsP.x(), 0.0, stmReferenceZ);
      const CLHEP::Hep3Vector mstmReferencePositionInParent = mstmReferencePositionInMu2e - parentPositionInMu2e;

      //WARNING: This must be the same as in constructMSTM.cc for now.
      GeomHandle<Mu2eHall> hall;
      const double z_hall_inside_max = hall->getWallExtentz("dsArea",1)/CLHEP::mm;//the integer allows you to specify which side of which wall you want the z for: 1 = west side of east wall (i.e. the z of the inside surface of the east wall)
      const double mstmMotherHalfLength = (z_hall_inside_max - stmReferenceZ)/2.0;

      // Create a reference position for the downstream area
      const CLHEP::Hep3Vector BeamAxisAtEastWallInMu2e(dsP.x(), 0.0, z_hall_inside_max );
      const double yExtentLow = std::abs(c.getDouble("yOfFloorSurface.below.mu2eOrigin") ); //defines vertical position of hall air volume. 2312mm
      const CLHEP::Hep3Vector FloorAtEastWallInMu2e = BeamAxisAtEastWallInMu2e - CLHEP::Hep3Vector(0.0, yExtentLow, 0.0);

      STMDownstreamEnvelope const & pSTMDnStrEnvParams = *stmgh.getSTMDnStrEnvPtr();
      double stmDnStrEnvHalfLength  = pSTMDnStrEnvParams.zHalfLength();
      double stmDnStrEnvHalfHeight  = pSTMDnStrEnvParams.yHalfLength();
      const CLHEP::Hep3Vector stmDnStrEnvPositionInMu2e = FloorAtEastWallInMu2e + CLHEP::Hep3Vector(0.0, +stmDnStrEnvHalfHeight, -stmDnStrEnvHalfLength);

      // Define the z offset from stmDnStrEnvPositionInMu2e to the dnstr plate of the SSC (copper)
      STM_SSC const & pSTM_SSCParams = *stmgh.getSTM_SSCPtr();

      // The z of the front shielding's downstream face, measured from
      // STMShieldingRef (the reference constructSTM places the downstream
      // STM from). VD88, VD89 and VD90 are placed a set distance behind
      // it; in VD101 and VD116 it cancels.
      //
      // Earlier description (STM_v09 and before): this is
      // FrontShielding::Front_Thickness(), whereas constructSTM places the
      // detectors from Front_T = Front_Thickness() + STM_SSC.ZGap. The two
      // differ by ZGap (12.7 mm), so VD89 and VD90 end up 13.7 mm in front
      // of their detectors rather than the 1 mm their offsets intend, and
      // VD88 12.7 mm further upstream than its offset says. This is left
      // as it is so that the VD positions behind past analyses are not
      // disturbed.
      //
      // Updated (hand-stacked) description: the back face of the right
      // half's copper lining, the same Front_T constructSTM uses, so the
      // VD offsets below hold as designed (VD89 and VD90 1 mm in front of
      // their detectors).
      const double frontShieldingBackZ = stmgh.handstacked()
        ? stmgh.getFrontShieldingRightPtr()->backZ()
        : stmgh.getFrontShieldingPtr()->Front_Thickness();

      const double stmDnStrEnvToSSCBack = -stmDnStrEnvPositionInMu2e.z() + pSTM_SSCParams.originInMu2e().z() - (pSTM_SSCParams.Wdepth_f()/2) + frontShieldingBackZ - c.getDouble("stm.BackShielding.BPThick") - c.getDouble("stm.BackShielding.ShieldingPipeGap");

      if ( c.getBool("vd.STMUpStr.build", false) ) {//VD86, xy plane size of CRV 1mm downstream from CRS
      CLHEP::Hep3Vector vdPositionWRTparent(0.0, 0.0, 1.0-vd->_halfLength);
      vd->addVirtualDetector(VirtualDetectorId::STM_UpStr, mstmReferencePositionInMu2e, 0x0, vdPositionWRTparent);
      //(ID, parentPositionInMu2e (reference position), rotation, placement w.r.t. reference)

      if ( verbosityLevel > 0) {
      cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_UpStr) << endl;
      cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_UpStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_UpStr) <<endl;
      }
      }


      if ( c.getBool("vd.STMUpStrHole.build", false) ) {//VD115, which is the VD86 hole filler, defined in x,y,z as VD86, defined relative to the CRS end.
      //const double y_vd_center = 0.0;
      //CLHEP::Hep3Vector vdPositionWRTparent     = mstmReferencePositionInParent + CLHEP::Hep3Vector(0.0,y_vd_center, 1.0*mm-vd->_halfLength);

      CLHEP::Hep3Vector vdPositionWRTparent(0.0, 0.0, 1-vd->_halfLength);
      vd->addVirtualDetector(VirtualDetectorId::STM_UpStrHole, mstmReferencePositionInMu2e, 0x0, vdPositionWRTparent);

      if ( verbosityLevel > 0) {
        cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_UpStrHole) << endl;
        cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_UpStrHole) << " global="<< vd->getGlobal(VirtualDetectorId::STM_UpStrHole) <<endl;
      }
      }


      if ( c.getBool("vd.STMFieldOfViewCollDnStr.build", false) ) {//VD100, 100mm downstream from sweeper magnet location, defined relative to the sweeper magnet location.
        STMCollimator const & pSTMFOVCollimatorParams = *stmgh.getSTMFOVCollimatorPtr();
        double CollimatorVD100Offset = 100.0;
        //Define space from end of CRS to VD100
        double z_offset = pSTMFOVCollimatorParams.originInMu2e().z() //Position of midpoint of FOVCollimator
          + pSTMFOVCollimatorParams.halfLength() // Half width of FOV collimator
          + CollimatorVD100Offset //Offset from Collimator frrom VD100
          - vd->_halfLength
          - mstmReferencePositionInMu2e.z();

        TransportPipe const & pSTMTransportPipeParams = *stmgh.getSTMTransportPipePtr();
        //if (c.getBool("stm.pipe.build", false)){
        if (pSTMTransportPipeParams.build()){
          //z_offset +=  2.0*c.getDouble("stm.pipe.DnStrHalfLength");
          z_offset += 2.0*pSTMTransportPipeParams.dnStrHalflength();
        }

        CLHEP::Hep3Vector vdPositionWRTparent = mstmReferencePositionInParent + CLHEP::Hep3Vector(0.0,0.0,z_offset);
        vd->addVirtualDetector(VirtualDetectorId::STM_FieldOfViewCollDnStr, //ID
                               parentPositionInMu2e,    //reference position
                               0x0,                     //rotation
                               vdPositionWRTparent);    //placement w.r.t. reference


        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_FieldOfViewCollDnStr) << endl;
          cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_FieldOfViewCollDnStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_FieldOfViewCollDnStr) <<endl;
        }
      }


      if ( c.getBool("vd.STMMagDnStr.build", false) ) {//VD87 - in front of magnet before FOV collimator
        PermanentMagnet const & pSTMMagnetParams = *stmgh.getSTMMagnetPtr();
        double z_offset = pSTMMagnetParams.zEnd()+vd->_halfLength-stmReferenceZ;
        TransportPipe const & pSTMTransportPipeParams = *stmgh.getSTMTransportPipePtr();
        if (pSTMTransportPipeParams.build()){
          z_offset += 2.0*pSTMTransportPipeParams.dnStrHalflength();//c.getDouble("stm.pipe.DnStrHalfLength");
        }
        STMCollimator const & pSTMFOVCollimatorParams = *stmgh.getSTMFOVCollimatorPtr();
        if (pSTMFOVCollimatorParams.build()){
          z_offset += 0.5*(pSTMFOVCollimatorParams.originInMu2e().z()-pSTMFOVCollimatorParams.halfLength()-pSTMMagnetParams.originInMu2e().z()-pSTMMagnetParams.zHalfLength());
        }
        CLHEP::Hep3Vector vdPositionWRTparent     = mstmReferencePositionInParent +  CLHEP::Hep3Vector(0.0, 0.0, z_offset );
        vd->addVirtualDetector(VirtualDetectorId::STM_MagDnStr, //ID
                               parentPositionInMu2e,
                               0x0,                 //rotation
                               vdPositionWRTparent);


        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_MagDnStr) << endl;
          cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_MagDnStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_MagDnStr) <<endl;
        }
      }


      if ( c.getBool("vd.STMSSCollUpStr.build", false) ) {//VD101, just upstream of Spot Size Collimator
        double VD101_offset = 15.0;
        double zOffset = stmDnStrEnvToSSCBack // Get to back of SSC
          - frontShieldingBackZ // Get to front of SSC
          - VD101_offset // Avoid the overlap
          - vd->_halfLength; // position of the VD
        CLHEP::Hep3Vector vdPositionWRTparent(0.0, 0.0, zOffset);
        vd->addVirtualDetector(VirtualDetectorId::STM_SpotSizeCollUpStr, //ID
                               stmDnStrEnvPositionInMu2e, //parentPositionInMu2e, //reference position
                               0x0,                  //rotation
                               vdPositionWRTparent); //placement w.r.t. reference

        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_SpotSizeCollUpStr) << endl;
          cout << "  at local=" << vd->getLocal(VirtualDetectorId::STM_SpotSizeCollUpStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_SpotSizeCollUpStr) <<endl;
        }
      }

      if ( c.getBool("vd.STMSSCollUpStr.build", false) ) {//VD116, 2.5 m upstream of Spot Size Collimator
        // How far upstream of STMShieldingRef (the SSC cradle's front in
        // the updated geometry) the VD sits. A new key; geometry files
        // from before it existed lack it and keep the original 2.5 m.
        double VD116_offset =  c.getDouble("vd.STMUpStrLarge.offset", 2.5*CLHEP::m);
        double zOffset = stmDnStrEnvToSSCBack // Get to back of SSC
          - frontShieldingBackZ // Get to front of SSC
          - VD116_offset - vd->_halfLength; // position of the VD
        CLHEP::Hep3Vector vdPositionWRTparent(0.0, 0.0, zOffset);
        vd->addVirtualDetector(VirtualDetectorId::STM_UpStrLarge, //ID
                               stmDnStrEnvPositionInMu2e, //parentPositionInMu2e, //reference position
                               0x0,                  //rotation
                               vdPositionWRTparent); //placement w.r.t. reference

        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_UpStrLarge) << endl;
          cout << "  at local=" << vd->getLocal(VirtualDetectorId::STM_UpStrLarge) << " global="<< vd->getGlobal(VirtualDetectorId::STM_UpStrLarge) <<endl;
        }
      }

      if ( c.getBool("vd.STMDnStrPlane.build", false) ) {//VD136, hall-wide plane upstream of the cradle front
        // offset is the distance from STMShieldingRef (the cradle front) to
        // the VD's center, going in -z (upstream): unlike VD116,
        // vd->_halfLength is not subtracted.
        // xMin..xMax and yBottom..yTop are the main rectangle's edges in
        // Mu2e coordinates; the VD is registered at its center. The
        // solid, including the optional alcove tab, is built in
        // constructVirtualDetectors (in HallAir); constructSTM cuts a slot
        // for it through the downstream envelope. The alcove keys are
        // only checked here.
        const double VD136_offset  = c.getDouble("vd.STMDnStrPlane.offset");
        const double VD136_xMin    = c.getDouble("vd.STMDnStrPlane.xMin");
        const double VD136_xMax    = c.getDouble("vd.STMDnStrPlane.xMax");
        const double VD136_yBottom = c.getDouble("vd.STMDnStrPlane.yBottom");
        const double VD136_yTop    = c.getDouble("vd.STMDnStrPlane.yTop");
        if ( VD136_xMin >= VD136_xMax || VD136_yBottom >= VD136_yTop ) {
          throw cet::exception("GEOM")
            << "VirtualDetectorMaker: vd.STMDnStrPlane needs xMin < xMax and"
            << " yBottom < yTop; got x " << VD136_xMin << " .. " << VD136_xMax
            << ", y " << VD136_yBottom << " .. " << VD136_yTop << ".\n";
        }
        if ( c.getBool("vd.STMDnStrPlane.alcove.build", true) ) {
          // The tab runs from inside the main rectangle (x = xMax - 10 in
          // constructVirtualDetectors) to alcove.xMax, and from yBottom
          // to alcove.yTop.
          const double VD136_alcoveXMax = c.getDouble("vd.STMDnStrPlane.alcove.xMax");
          const double VD136_alcoveYTop = c.getDouble("vd.STMDnStrPlane.alcove.yTop");
          if ( VD136_alcoveXMax <= VD136_xMax ||
               VD136_alcoveYTop <= VD136_yBottom || VD136_alcoveYTop > VD136_yTop ) {
            throw cet::exception("GEOM")
              << "VirtualDetectorMaker: vd.STMDnStrPlane.alcove needs xMax > "
              << VD136_xMax << " (the main xMax) and yBottom < yTop <= the main"
              << " yTop (" << VD136_yBottom << " .. " << VD136_yTop << "); got"
              << " xMax " << VD136_alcoveXMax << ", yTop " << VD136_alcoveYTop << ".\n";
          }
        }
        const double zOffset = stmDnStrEnvToSSCBack // Get to back of SSC
          - frontShieldingBackZ // Get to front of SSC
          - VD136_offset; // center of the VD
        CLHEP::Hep3Vector vdPositionWRTparent(0.5*(VD136_xMin + VD136_xMax) - stmDnStrEnvPositionInMu2e.x(),
                                              0.5*(VD136_yBottom + VD136_yTop) - stmDnStrEnvPositionInMu2e.y(),
                                              zOffset);
        vd->addVirtualDetector(VirtualDetectorId::STM_DnStrPlane, //ID
                               stmDnStrEnvPositionInMu2e, //reference position
                               0x0,                  //rotation
                               vdPositionWRTparent); //placement w.r.t. reference

        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_DnStrPlane) << endl;
          cout << "  at local=" << vd->getLocal(VirtualDetectorId::STM_DnStrPlane) << " global="<< vd->getGlobal(VirtualDetectorId::STM_DnStrPlane) <<endl;
        }
      }



      if ( c.getBool("vd.STMCollDnStr.build", false) ) { // VD88, just downstream of Spot Size Collimator
        double VD88_offset = 25.4; // Smaller overlap than usual to get most information - VD89 and VD90 shortly behind these two
        double zOffset = stmDnStrEnvToSSCBack // Get to back of SSC
          + VD88_offset // Avoid the overlap
          + vd->_halfLength;  // Position the VD
        CLHEP::Hep3Vector vdPositionWRTparent(0.0, 0.0, zOffset);
        vd->addVirtualDetector(VirtualDetectorId::STM_CollDnStr, //ID
                               stmDnStrEnvPositionInMu2e, //parentPositionInMu2e, //reference position
                               0x0,                  //rotation
                               vdPositionWRTparent); //placement w.r.t. reference


        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_CollDnStr) << endl;
          cout << " at local=" << vd->getLocal(VirtualDetectorId::STM_CollDnStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_CollDnStr) <<endl;
        }
      }

      if ( c.getBool("vd.STMDet1UpStr.build", false) ) { // VD89, just upstream of LaBr
        STM_SSC const & pSTM_SSCParams = *stmgh.getSTM_SSCPtr();
        LaBrDetector const & pLaBrDetectorParams = *stmgh.getLaBrDetectorPtr();
        double VD89_offset = 1.0;
        double xOffset = -c.getDouble("mu2e.solenoidOffset") + pSTM_SSCParams.offset_Spot() - stmDnStrEnvPositionInMu2e.x();
        double zOffset = stmDnStrEnvToSSCBack // Get to back of SSC
          + pLaBrDetectorParams.Z_LaBr() // Get to the front of the detector endcap
          - VD89_offset // Avoid the overlap
          + vd->_halfLength; // Position the VD
        CLHEP::Hep3Vector vdPositionWRTparent(xOffset, 0.0, zOffset);
        vd->addVirtualDetector(VirtualDetectorId::STM_Det1UpStr,   //ID
                               stmDnStrEnvPositionInMu2e, //parentPositionInMu2e, //reference position
                               0x0,                  //rotation
                               vdPositionWRTparent); //placement w.r.t. reference


        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_Det1UpStr) << endl;
          cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_Det1UpStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_Det1UpStr) <<endl;
        }
      }

      if ( c.getBool("vd.STMDet2UpStr.build", false) ) {//VD90, just upstream of HPGe
        STM_SSC const & pSTM_SSCParams = *stmgh.getSTM_SSCPtr();
        HPGeDetector const & pHPGeDetectorParams = *stmgh.getHPGeDetectorPtr();
        double VD90_offset = 1.0;
        double xOffset = -c.getDouble("mu2e.solenoidOffset") - pSTM_SSCParams.offset_Spot() - stmDnStrEnvPositionInMu2e.x();
        double zOffset = stmDnStrEnvToSSCBack // Get to back of SSC
          + pHPGeDetectorParams.Z_HPGe() // Get to the front of the detector endcap
          - ((sqrt(2)/2)*pHPGeDetectorParams.EndcapR()) // Get to the corner of the endcap. Sqrt(2)/2 is cos(45).
          - VD90_offset // Avoid the overlap
          - vd->_halfLength; // Position the VD
        CLHEP::Hep3Vector vdPositionWRTparent(xOffset, 0.0, zOffset);

        vd->addVirtualDetector(VirtualDetectorId::STM_Det2UpStr,   //ID
                               stmDnStrEnvPositionInMu2e, //parentPositionInMu2e, //reference position
                               0x0,                  //rotation
                               vdPositionWRTparent); //placement w.r.t. reference


        if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_Det2UpStr) << endl;
          cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_Det2UpStr) << " global="<< vd->getGlobal(VirtualDetectorId::STM_Det2UpStr) <<endl;
        }
      }

      if ( c.getBool("vd.STMFin.build", false) ) {
      const double mstmZAllowed =  c.getDouble("stm.z.allowed");
      STMCollimator const & pSTMSSCollimatorParams = *stmgh.getSTMSSCollimatorPtr();
      const double mstmCollHalfLength = pSTMSSCollimatorParams.halfLength();// c.getDouble("stm.SScollimator.halfLength");
      double vdxshift=c.getDouble("vd.STMFin.xshift",0.0);
      double vdyshift=c.getDouble("vd.STMFin.yshift",0.0);
      double vdzshift=c.getDouble("vd.STMFin.zshift",-2100.0);
      CLHEP::Hep3Vector mstmCollPositionInParent = mstmReferencePositionInParent + CLHEP::Hep3Vector(0.0,0.0,2.0*mstmMotherHalfLength) - CLHEP::Hep3Vector(0.0,0.0,mstmZAllowed) + CLHEP::Hep3Vector(0.0,0.0,mstmCollHalfLength);
      CLHEP::Hep3Vector vdPositionWRTparent     = mstmCollPositionInParent + CLHEP::Hep3Vector(vdxshift,vdyshift,-mstmCollHalfLength+vdzshift);//2.1m upstream of spot-size collimator
      vd->addVirtualDetector(VirtualDetectorId::STM_Final, //ID
                             parentPositionInMu2e, //reference positin
                             0x0,                  //rotation
                             vdPositionWRTparent); //placement w.r.t. reference
      if ( verbosityLevel > 0) {
          cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::STM_Final) << endl;
          cout << "               at local=" << vd->getLocal(VirtualDetectorId::STM_Final) << " global="<< vd->getGlobal(VirtualDetectorId::STM_Final) <<endl;
      }
      }
      }

      if ( c.getBool("pbar.coll1In.build", false) ) {

         GeomHandle<Beamline> bl;
         TransportSolenoid const& ts = bl->getTS();
         CollimatorTS1 const& coll1  = ts.getColl1() ;

         double pbarTS1InHalfLength = c.getDouble("pbar.coll1In.halfLength");
         double pbarTS1InOffset = c.getDouble("pbar.coll1In.offset", 1.0);

         CLHEP::Hep3Vector pbarTS1InPos = coll1.getLocal();
         if (verbosityLevel > 0){
         std::cout << "starting coll1 position " << pbarTS1InPos << std::endl;
         }
         CLHEP::Hep3Vector parentCenterInMu2e;
         //
         // make the VD 1 mm upstream of the window; the window is much thinner.  Just add a throw to make sure...
         double windowToVDOffset = 1.0 * CLHEP::mm;  //envisaging a day when this will be configurable
         if (windowToVDOffset < pbarTS1InHalfLength) throw cet::exception("GEOM") << __func__ << "window thicker than pbarTS1InHalfLength" << std::endl;
         CLHEP::Hep3Vector windowLocIn(0.,0.,0.);

         if (pbarTS1InOffset >= 0.0) {
           // use local when put in the TS1Vacuum
           pbarTS1InPos = coll1.getLocal();
           //
           // put these together before you change pbarTS1InPos.z()
           windowLocIn = pbarTS1InPos;
           windowLocIn.setZ( pbarTS1InPos.z()  + 2.*vdHL - windowToVDOffset + pbarTS1InOffset);

           pbarTS1InPos.setZ( pbarTS1InPos.z() - coll1.halfLength() + 2.*vdHL + pbarTS1InHalfLength + pbarTS1InOffset);
           parentCenterInMu2e = ts.getTSVacuum<StraightSection>(TransportSolenoid::TSRegion::TS1)->getGlobal();
         }
         else { // pbarTS1InOffset < 0.0
           // use global when put in the HallAir
           Tube const & psVacuumParams  = GeomHandle<PSVacuum>()->vacuum();
           pbarTS1InPos = ts.getTSVacuum<StraightSection>(TransportSolenoid::TSRegion::TS1)->getGlobal();
           //
           // put these together before you change pbarTS1InPos.z()
           windowLocIn = pbarTS1InPos;
           windowLocIn.setZ   ( pbarTS1InPos.z() - ts.getTSVacuum<StraightSection>(TransportSolenoid::TSRegion::TS1)->getHalfLength() - windowToVDOffset + pbarTS1InOffset );

           pbarTS1InPos.setZ( pbarTS1InPos.z() - ts.getTSVacuum<StraightSection>(TransportSolenoid::TSRegion::TS1)->getHalfLength() - pbarTS1InHalfLength + pbarTS1InOffset);
           if (verbosityLevel > 0){
             std::cout << pbarTS1InPos.z() << " " << ts.getTSVacuum<StraightSection>(TransportSolenoid::TSRegion::TS1)->getHalfLength() << " " << pbarTS1InHalfLength << " " <<  pbarTS1InOffset << std::endl;
           }

           StraightSection   const *strsec = ts.getTSVacuum<StraightSection>(TransportSolenoid::TSRegion::TS1);
           pbarTS1InPos = strsec->getGlobal();
           pbarTS1InPos.setZ( pbarTS1InPos.z() - strsec->getHalfLength() - pbarTS1InHalfLength + pbarTS1InOffset);

           GeomHandle<PSEnclosure> pse;
           Hep3Vector extraOffset(0.,0.,pse->getExtraOffset());
           double psVacuumZMin= pse->shellCone().originInMu2e().z()  + pse->shellCone().halfLength() + extraOffset.z();
           double psVacuumZMax = strsec->getGlobal().z()-strsec->getHalfLength();

           Hep3Vector psVacuumOriginInMu2e = psVacuumParams.originInMu2e();
           Hep3Vector psVacuumOrigin = psVacuumParams.originInMu2e();
           psVacuumOrigin.setZ((psVacuumZMin + psVacuumZMax) / 2.0);
           pbarTS1InPos = pbarTS1InPos - psVacuumOrigin;
           parentCenterInMu2e = psVacuumOrigin;
           windowLocIn = windowLocIn - psVacuumOrigin;
         }
         CLHEP::Hep3Vector posPSPbarIn = pbarTS1InPos;
         posPSPbarIn.setZ( pbarTS1InPos.z() - pbarTS1InHalfLength - vdHL );
         if (verbosityLevel > 0){
           cout << "posPSPbarIn, windowLocIn, and parent Center is psVacuumOrigin " << posPSPbarIn << " " << windowLocIn << " " << parentCenterInMu2e << endl;
         }
         vd->addVirtualDetector(VirtualDetectorId::PSPbarIn, parentCenterInMu2e, 0, windowLocIn);


         //
         //floating VD
         //      CLHEP::Hep3Vector posPSPbarOut = pbarTS1InPos;
         //         posPSPbarOut.setZ( pbarTS1InPos.z() + pbarTS1InHalfLength + vdHL );
         //      posPSPbarOut.setZ( pbarTS1InPos.z() + windowToVDOffset + vdHL );
         //         vd->addVirtualDetector(VirtualDetectorId::PSPbarOut, parentCenterInMu2e, 0, posPSPbarOut);

         CLHEP::Hep3Vector windowLocOut = windowLocIn;
         windowLocOut.setZ(windowLocOut.z() + 2.*windowToVDOffset);
         if (verbosityLevel > 0){
           std::cout << "windowLocOut = " << windowLocOut << std::endl;
         }
         vd->addVirtualDetector(VirtualDetectorId::PSPbarOut, parentCenterInMu2e, 0, windowLocOut);


         if ( verbosityLevel > 0 ) {
           cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::PSPbarIn) << endl;
           cout << "               at local=" << vd->getLocal(VirtualDetectorId::PSPbarIn) << " global="<< vd->getGlobal(VirtualDetectorId::PSPbarIn) <<endl;
           cout << " Constructing " << VirtualDetector::volumeName(VirtualDetectorId::PSPbarOut) << endl;
           cout << "               at local=" << vd->getLocal(VirtualDetectorId::PSPbarOut) << " global="<< vd->getGlobal(VirtualDetectorId::PSPbarOut) <<endl;
         }
      }

      if(c.getBool("vd.crv.build", false))
      {
        GeomHandle<CosmicRayShield> CRS;
        GeomHandle<Mu2eEnvelope> env;
        const CLHEP::Hep3Vector hallFormalCenterInMu2e(
                                                       (env->xmax() + env->xmin())/2.,
                                                       (env->ymax() + env->ymin())/2.,
                                                       (env->zmax() + env->zmin())/2.
                                                       );

        for(int vdId=VirtualDetectorId::CRV_R; vdId<=VirtualDetectorId::CRV_U; vdId++)
        {
          std::string vdName;
          vdName = VirtualDetector::volumeName(vdId).back();
          const std::vector<double> crvHalfLengths = CRS->getSectorHalfLengths(vdName);
          const CLHEP::Hep3Vector vdDirection = c.getHep3Vector("crs.vdDirection"+vdName);

          CLHEP::Hep3Vector vdPosInHall = CRS->getSectorPosition(vdName) - hallFormalCenterInMu2e;
          for(int i=0; i<3; i++) vdPosInHall[i] += vdDirection[i]*crvHalfLengths[i] + vdDirection[i]*vd->_halfLength;

          vd->addVirtualDetector(vdId, //ID
                                 hallFormalCenterInMu2e,  //reference position
                                 0x0,                     //rotation
                                 vdPosInHall);            //placement w.r.t. reference



          if(verbosityLevel > 0)
          {
            cout << " Constructing " << VirtualDetector::volumeName(vdId) << endl;
            cout << "               at local=" << vd->getLocal(vdId) << " global="<< vd->getGlobal(vdId) <<endl;
          }
        }
      }

      if ( c.getBool("hasPTM",false) ) {
        GeomHandle<PTM> ptMon;
        // Want these vd's to report a hit at position (0,0,0) when a particle hits the plane in the center
        // first wire chamber vd position within production target monitor.
        // There are different versions of this geometry, which are organized in different ways.
        if (ptMon->version() == 1) {
          // floating PWCs with no stand structure
          CLHEP::Hep3Vector pwcPos1 = ptMon->nearPWC()->originInParent();
          double groundInZ = ptMon->nearPWC()->upstreamWindowSurfaceZ();
          pwcPos1.setZ(pwcPos1.z()+groundInZ);
          vd->addVirtualDetector(VirtualDetectorId::PTM_1_In, ptMon->originInMu2e(), &(ptMon->rotationInMu2e()), pwcPos1);

          CLHEP::Hep3Vector pwcPos2 = ptMon->farPWC()->originInParent();
          groundInZ = ptMon->farPWC()->upstreamWindowSurfaceZ();
          pwcPos2.setZ(pwcPos2.z()+groundInZ);
          vd->addVirtualDetector(VirtualDetectorId::PTM_2_In, ptMon->originInMu2e(), &(ptMon->rotationInMu2e()), pwcPos2);
        } else if (ptMon->version() == 2) {
          // includes basic stand structure
          CLHEP::Hep3Vector pwcPos1 = ptMon->ptmHead()->nearPWC()->originInParent();
          double groundInZ = ptMon->ptmHead()->nearPWC()->upstreamWindowSurfaceZ();
          pwcPos1.setZ(pwcPos1.z()+groundInZ);
          vd->addVirtualDetector(VirtualDetectorId::PTM_1_In, ptMon->ptmHead()->originInMu2e(), &(ptMon->ptmHead()->rotationInMu2e()), pwcPos1);

          CLHEP::Hep3Vector pwcPos2 = ptMon->ptmHead()->farPWC()->originInParent();
          groundInZ = ptMon->ptmHead()->farPWC()->upstreamWindowSurfaceZ();
          pwcPos2.setZ(pwcPos2.z()+groundInZ);
          vd->addVirtualDetector(VirtualDetectorId::PTM_2_In, ptMon->ptmHead()->originInMu2e(), &(ptMon->ptmHead()->rotationInMu2e()), pwcPos2);
        } // if (version == )

      } // if ( c.getBool("hasPTM",false) )

    } // if(hasVirtualDetector)

    return vd;

  } // make()

} // namespace mu2e
