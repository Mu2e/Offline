cet_make_library(INTERFACE INSTALLED_PATH_BASE Offline
    SOURCE
      inc/CalCalibConfig.hh
      inc/CalDAQMapConfig.hh
      inc/CalLaserMapConfig.hh
      inc/CalSimParamsConfig.hh
      inc/AlignedCalConfig.hh
    LIBRARIES INTERFACE
      
)

install_headers(USE_PROJECT_NAME SUBDIRS inc)
