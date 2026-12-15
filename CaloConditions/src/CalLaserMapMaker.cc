#include "Offline/CaloConditions/inc/CalLaserMapMaker.hh"
#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "Offline/DataProducts/inc/CaloConst.hh"
#include "cetlib_except/exception.h"
#include <vector>
#include <fstream>

using namespace std;

namespace mu2e {

  CalLaserMap::ptr_t CalLaserMapMaker::fromFcl() {

    CalLaserMap::BundleArray cry2Bundle;
    CalLaserMap::PinArray cry2Pin1;
    CalLaserMap::PinArray cry2Pin2;

    if (_config.verbose()>0) {
      cout << "CalLaserMapMaker::fromFcl making nominal CalLaserMap\n";
    }

    ConfigFileLookupPolicy configFile;
    string fileSpec = configFile(_config.fileSpec());
    if (_config.verbose()>0) {
      cout << "CalLaserMapMaker::fromFcl reading from " << fileSpec << "\n";
    }

    ifstream ordFile(fileSpec);
    if (!ordFile.is_open()) {
      throw cet::exception("CALLASERMAP_OPEN_FAILED")
        << " failed to open file " << fileSpec << "\n";
    }

    uint16_t nRead(0);
    size_t lineNumber(0);
    std::string line;
    while (std::getline(ordFile, line)) {
      ++lineNumber;

      // Skip empty lines and comments
      auto first = line.find_first_not_of(" \t\r");
      if (first == std::string::npos || line[first] == '#') continue;

      uint16_t cid,bid,p1id,p2id;

      std::istringstream iss(line);
      if (!(iss >> cid >> bid >> p1id >> p2id)) {
        throw cet::exception("CALLASERMAPMAKER_RANGE")
        << "file format invalid on line "<<lineNumber<<"\n";
      }

      // Check that there is nothing left on the line
      float extra;
      if (iss >> extra) {
        throw cet::exception("CALLASERMAPMAKER_RANGE")
        << "file format invalid on line "<<lineNumber<<"\n";
      }

      if(cid >= CaloConst::_nCrystal) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker read invalid cryId" << cid << endl;
      }

      if (cid != nRead) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker read unsorted cryId" << cid << endl;
      }

      if(bid != CaloConst::_invalidBundle && bid >= CaloConst::_nLaserBundles) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker read invalid bundleId " << bid << endl;
      }

      if(p1id != CaloConst::_invalid && p1id >= CaloConst::_nChannel) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker read invalid pin1Id " << p1id << endl;
      }

      if(p2id != CaloConst::_invalid && p2id >= CaloConst::_nChannel) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker read invalid pin2Id " << p2id << endl;
      }

      cry2Bundle[cid] = bid;
      cry2Pin1[cid] = CaloSiPMId(p1id);
      cry2Pin2[cid] = CaloSiPMId(p2id);
      ++nRead;
    }

    if(nRead != CaloConst::_nCrystal) {
      throw cet::exception("CALLASERMAPMAKER_COUNT")
        << "CalLaserMapMaker read the wrong number of id's "
        << nRead << ", expected " << CaloConst::_nCrystal << endl;
    }

    auto ptr = make_shared<CalLaserMap>(cry2Bundle, cry2Pin1, cry2Pin2);

    return ptr;

  } // end fromFcl

  //***************************************************

  CalLaserMap::ptr_t CalLaserMapMaker::fromDb(CalLaserBundles::cptr_t clb_p) {

    if (_config.verbose()>0) {
      cout << "CalLaserMapMaker::fromDb making CalLaserMap\n";
    }

    CalLaserMap::BundleArray cry2Bundle;
    CalLaserMap::PinArray cry2Pin1;
    CalLaserMap::PinArray cry2Pin2;

    for (auto const& row : clb_p->rows()) {
      CrystalId cid = row.cryid();
      uint bid = row.bundleid();
      CaloSiPMId p1id = row.pin1id();
      CaloSiPMId p2id = row.pin2id();

      if(!cid.isValid()) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker found invalid cryId" << cid << endl;
      }

      if(bid != CaloConst::_invalidBundle && bid >= CaloConst::_nLaserBundles) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker found invalid bundleId " << bid << endl;
      }

      if(!(p1id.isValid() || p1id.id() == CaloConst::_invalid)) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker found invalid pin1Id " << p1id << endl;
      }

      if(!(p2id.isValid() || p2id.id() == CaloConst::_invalid)) {
        throw cet::exception("CALLASERMAPMAKER_RANGE") << "CalLaserMapMaker found invalid pin2Id " << p2id << endl;
      }

      cry2Bundle[cid.id()] = bid;
      cry2Pin1[cid.id()] = CaloSiPMId(p1id);
      cry2Pin2[cid.id()] = CaloSiPMId(p2id);
    } // end loop over table

    auto ptr = make_shared<CalLaserMap>(cry2Bundle, cry2Pin1, cry2Pin2);

    return ptr;

  } // end fromDb

}
