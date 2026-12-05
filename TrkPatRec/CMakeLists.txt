cet_make_library(INTERFACE INSTALLED_PATH_BASE Offline
    SOURCE
      #inc/KalFinalFit_types.hh
      inc/RobustHelixFinder_types.hh
      inc/RobustMultiHelixFinder_types.hh
      inc/TimeAndPhiClusterFinder_types.hh
      inc/TrkHitFilter.hh
    LIBRARIES INTERFACE
)

cet_build_plugin(JointHelixFinder art::module
    REG_SOURCE src/JointHelixFinder_module.cc
    LIBRARIES REG
      Offline::BFieldGeom
      Offline::CalorimeterGeom
      Offline::GeometryService
      Offline::Mu2eUtilities
      Offline::RecoDataProducts
      Offline::TrackerGeom
)

cet_build_plugin(MixedCaloJointFinder art::module
    REG_SOURCE src/MixedCaloJointFinder_module.cc
    LIBRARIES REG
      Offline::BFieldGeom
      Offline::CalorimeterGeom
      Offline::GeometryService
      Offline::Mu2eUtilities
      Offline::RecoDataProducts
      Offline::TrackerGeom
)

cet_build_plugin(MergeTimeClusterHits art::module
    REG_SOURCE src/MergeTimeClusterHits_module.cc
    LIBRARIES REG
      Offline::DataProducts
      Offline::RecoDataProducts
)

cet_build_plugin(RobustHelixFinder art::module
    REG_SOURCE src/RobustHelixFinder_module.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::boost_fix
      Offline::CalorimeterGeom
      Offline::ConfigTools
      Offline::DataProducts
      Offline::GeneralUtilities
      Offline::GeometryService
      Offline::Mu2eUtilities
      Offline::ProditionsService
      Offline::RecoDataProducts
      Offline::TrackerGeom
      Offline::TrkReco
)

cet_build_plugin(RobustMultiHelixFinder art::module
    REG_SOURCE src/RobustMultiHelixFinder_module.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::boost_fix
      Offline::CalorimeterGeom
      Offline::ConfigTools
      Offline::DataProducts
      Offline::GeneralUtilities
      Offline::GeometryService
      Offline::Mu2eUtilities
      Offline::ProditionsService
      Offline::RecoDataProducts
      Offline::TrackerGeom
      Offline::TrkReco
)

cet_build_plugin(TimeAndPhiClusterFinder art::module
    REG_SOURCE src/TimeAndPhiClusterFinder_module.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::Mu2eUtilities
      Offline::RecoDataProducts
)

cet_build_plugin(TimeClusterFinder art::module
    REG_SOURCE src/TimeClusterFinder_module.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::GeneralUtilities
      Offline::Mu2eUtilities
      Offline::RecoDataProducts
      Offline::TrkReco
)

cet_build_plugin(RobustHelixFinderDiag art::tool
    REG_SOURCE src/RobustHelixFinderDiag_tool.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::Mu2eUtilities
      Offline::TrkReco
)

cet_build_plugin(RobustMultiHelixFinderDiag art::tool
    REG_SOURCE src/RobustMultiHelixFinderDiag_tool.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::Mu2eUtilities
      Offline::TrkReco
)

cet_build_plugin(TimeAndPhiClusterFinderDiag art::tool
    REG_SOURCE src/TimeAndPhiClusterFinderDiag_tool.cc
    LIBRARIES REG
      Offline::TrkPatRec
      Offline::GeometryService
      Offline::MCDataProducts
      Offline::Mu2eUtilities
      Offline::RecoDataProducts
)

install(DIRECTORY data DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/Offline/TrkPatRec)

install_source(SUBDIRS src)
install_headers(USE_PROJECT_NAME SUBDIRS inc)
install_fhicl(SUBDIRS fcl SUBDIRNAME Offline/TrkPatRec/fcl)
