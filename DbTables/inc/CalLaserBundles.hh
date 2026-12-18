#ifndef DbTables_CalLaserBundles_hh
#define DbTables_CalLaserBundles_hh


#include <string>
#include <iomanip>
#include <sstream>
#include "Offline/DbTables/inc/DbTable.hh"
#include "Offline/DataProducts/inc/CaloConst.hh"
#include "Offline/DataProducts/inc/CrystalId.hh"
#include "Offline/DataProducts/inc/CaloSiPMId.hh"

namespace mu2e {

  class CalLaserBundles : public DbTable {
  public:
    typedef std::shared_ptr<CalLaserBundles> ptr_t;
    typedef std::shared_ptr<const CalLaserBundles> cptr_t;

    class Row {
    public:
      Row(CrystalId cryid, uint16_t bundleid, CaloSiPMId pin1id, CaloSiPMId pin2id):
        _cryid(cryid),
        _bundleid(bundleid),
        _pin1id(pin1id),
        _pin2id(pin2id){}
      CrystalId cryid() const { return _cryid;}
      uint16_t bundleid() const { return _bundleid;}
      CaloSiPMId pin1id() const { return _pin1id;}
      CaloSiPMId pin2id() const { return _pin2id;}

    private:
      CrystalId _cryid;
      uint16_t _bundleid;
      CaloSiPMId _pin1id;
      CaloSiPMId _pin2id;
    };

    constexpr static const char* cxname = "CalLaserBundles";

    CalLaserBundles():DbTable(cxname,"cal.laserbundles","cryid,bundleid,pin1id,pin2id"){}

    const Row& row(CrystalId  cryid) const {
                return _rows.at(cryid.id()); }
    std::vector<Row> const& rows() const {return _rows;}
    std::size_t nrow() const override { return _rows.size(); };
    size_t size() const override { return baseSize()  + nrow()*sizeof(Row); };
    virtual std::size_t nrowFix() const override { return CaloConst::_nCrystal; };
    const std::string orderBy() const { return std::string("cryid"); }
    void addRow(const std::vector<std::string>& columns) override {
      std::uint16_t index = std::stoul(columns[0]);
      // enforce order, so crystals can be looked up by index
      if (index >= CaloConst::_nCrystal || index != _rows.size()) {
        throw cet::exception("CALOLASERBUNDLES_BAD_INDEX")
        << "CalLaserBundles::addRow found index out of order: "
        <<index<< " != " << _rows.size() <<"\n";

      }
    _rows.emplace_back(CrystalId(index),
                       std::stoul(columns[1]),
                       CaloSiPMId(std::stoul(columns[2])),
                       CaloSiPMId(std::stoul(columns[3])));

  }

    void rowToCsv(std::ostringstream& sstream, std::size_t irow) const override {
      Row const& r = _rows.at(irow);
      sstream << r.cryid() <<",";
      sstream << r.bundleid() <<",";
      sstream << r.pin1id() <<",";
      sstream << r.pin2id() ;
    }

    virtual void clear() override { baseClear(); _rows.clear();}

  private:
    std::vector<Row> _rows;
  };
}
#endif
