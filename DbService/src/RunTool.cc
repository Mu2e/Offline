#include "Offline/DbService/inc/RunTool.hh"

#include "Offline/DbService/inc/DbIdList.hh"
#include "Offline/DbTables/inc/DbUtil.hh"
#include "Offline/GeneralUtilities/inc/TimeUtility.hh"
#include "Offline/GeneralUtilities/inc/splitString.hh"

#include "cetlib_except/exception.h"

#include <algorithm>
#include <iomanip>

#include "nlohmann/json.hpp"

using namespace mu2e;

namespace {

// RAII switch that takes the DbReader off the query engine's web cache for the
// duration of a call and restores caching afterwards, including when a query
// throws.
//
// Every table listRuns reads -- online.run, online.config,
// online.run_transition, online.subrun -- is still being written while a run is
// in progress.  For non-val tables DbReader::queryCore keys the cache purely on
// the request URL, with none of the lifetime parameter it adds for val tables,
// so a response fetched mid-run is served unchanged for the life of the entry.
// Run 126310 was read in the ~9 minute gap between its start transition and its
// config rows landing; every later read returned zero configs, which dpoms
// recorded as a permanent conditions failure.
class NoWebCache {
 public:
  explicit NoWebCache(DbReader& reader) : _reader(reader) {
    _reader.setUseCache(false);
  }
  ~NoWebCache() { _reader.setUseCache(true); }
  NoWebCache(NoWebCache const&) = delete;
  NoWebCache& operator=(NoWebCache const&) = delete;

 private:
  DbReader& _reader;
};

}  // namespace

//**************************************************

RunTool::RunTool() {
  DbIdList idList;  // read file of db connection details
  _reader.setDbId(idList.getDbId("run_info"));
  _reader.setVerbose(0);
}

//**************************************************
std::map<int, std::string> RunTool::flags(FlagType ftype) {
  // Memoized -- see the cache members' comment in RunTool.hh for why.
  if (ftype == FlagType::run && _runFlagsCached) {
    return _runFlagsCache;
  }
  if (ftype == FlagType::transition && _transitionFlagsCached) {
    return _transitionFlagsCache;
  }

  std::map<int, std::string> flags;
  // run query url, answer returned in csv
  int rc;
  std::string tcsv, select, table, order;
  StringVec where;

  select = "";
  if (ftype == FlagType::run) {
    table = "online.run_type";
  } else if (ftype == FlagType::transition) {
    table = "online.run_transition_type";
  }
  // where.push_back("name:eq:" + name);
  rc = _reader.query(tcsv, select, table, where, order);
  if (rc != 0 || tcsv.empty()) {
    throw cet::exception("RUNTOOL_BAD_FLAG_QUERY")
        << " RunTool::get failed to retrieve flags for " << table << "\n";
  }

  StringVec rows = splitString(tcsv, "\n", "\"", "\\", true, false);
  for (auto const& csv : rows) {
    StringVec sv = splitString(csv);
    // Table columns are: id, description, name
    // We want the "name" column (index 2) for transitions, not description
    // (index 1)
    if (sv.size() >= 3) {
      flags.insert({std::stoi(sv[0]), sv[2]});  // Use name column
    } else if (sv.size() >= 2) {
      flags.insert({std::stoi(sv[0]),
                    sv[1]});  // Fallback to description if name not available
    }
  }

  if (ftype == FlagType::run) {
    _runFlagsCache = flags;
    _runFlagsCached = true;
  } else if (ftype == FlagType::transition) {
    _transitionFlagsCache = flags;
    _transitionFlagsCached = true;
  }

  return flags;
}

//**************************************************
// Both flag types as one JSON object: {"run_flags": [{"id":.., "name":..}, ..],
// "transition_flags": [...]}. A single object, not an array -- this is a
// fixed pair of categories, not a list of independent records (compare
// runJson(), where an array is right because a run listing is a list).
std::string RunTool::flagsJson() {
  nlohmann::json out = nlohmann::json::object();

  nlohmann::json runFlags = nlohmann::json::array();
  for (auto const& pp : flags(FlagType::run)) {
    nlohmann::json f = nlohmann::json::object();
    f["id"] = pp.first;
    f["name"] = pp.second;
    runFlags.push_back(f);
  }
  out["run_flags"] = runFlags;

  nlohmann::json transitionFlags = nlohmann::json::array();
  for (auto const& pp : flags(FlagType::transition)) {
    nlohmann::json f = nlohmann::json::object();
    f["id"] = pp.first;
    f["name"] = pp.second;
    transitionFlags.push_back(f);
  }
  out["transition_flags"] = transitionFlags;

  return out.dump(1, ' ');
}

//**************************************************
RunInfo::RunVec RunTool::listRuns(const RunSelect& runsel,
                                  const ConfigSelect& configsel,
                                  bool transitions, bool subruns) {
  RunInfo::RunVec runv;
  std::string tcsv, select, table, order;
  StringVec where;

  // Bypass the web cache for every query below, not just the run list, so we
  // always get the latest runs and the latest content for each one.
  NoWebCache nocache(_reader);

  // fetch the list of all runs from the run table
  select = "run_number,comment,create_time,run_type_id";
  table = "online.run";
  order = "-run_number";
  int rc = _reader.query(tcsv, select, table, where, order);
  if (rc != 0 || tcsv.empty()) {
    throw cet::exception("RUNTOOL_BAD_RUN_QUERY")
        << " RunTool::listRuns failed to retrieve runs \n";
  }

  StringVec rows = DbUtil::splitCsvLines(tcsv);

  // apply the selection and fetch configs, transitions, and subruns if
  // requested

  // setup run cuts
  std::string rr = runsel.run();
  int rmin = 0;
  int rmax = 999999;
  StringVec rlims = splitString(rr, "-");
  if (rlims.size() > 0 && rlims[0].size() > 0) {
    rmin = std::stoi(rlims[0]);
  }
  if (rlims.size() > 1 && rlims[1].size() > 0) {
    rmax = std::stoi(rlims[1]);
  }
  if (rlims.size() == 1) {
    rmax = rmin;
  }

  // setup time cuts
  std::string tt = runsel.time();
  std::time_t tmin = 0;
  std::time_t tmax = 10000000000;
  StringVec tlims = splitString(tt, "/");
  if (tlims.size() > 0 && tlims[0].size() > 0) {
    rc = TimeUtility::parseTimeTZ(tlims[0], tmin);
    if (rc != 0) {
      throw cet::exception("RUNTOOL_BAD_TIME")
          << " RunTool::listRuns can't parse time" << tlims[0] << " \n";
    }
  }
  if (tlims.size() > 1 && tlims[1].size() > 0) {
    rc = TimeUtility::parseTimeTZ(tlims[1], tmax);
    if (rc != 0) {
      throw cet::exception("RUNTOOL_BAD_TIME")
          << " RunTool::listRuns can't parse time" << tlims[1] << " \n";
    }
  }

  // the list of acceptable run types
  std::string ty = runsel.type();
  StringVec tys = splitString(ty, ",");
  std::vector<int> itypes;
  for (auto t : tys) itypes.emplace_back(std::stoi(t));

  std::time_t dtime = 0;
  if (runsel.days() > 0) {
    dtime = std::time(0) - runsel.days() * 24 * 60 * 60;
  }

  // loop over all runs, starting with highest run number
  for (auto const& csv : rows) {
    // apply cuts on this run
    bool pass = true;

    // Parse the run table row: run_number,comment,create_time,run_type_id
    StringVec sv = DbUtil::splitCsv(csv);
    if (sv.size() != 4) {
      throw cet::exception("RUNTOOL_RUN_PARSE")
          << " RunTool::listRuns can't parse CSV line" << csv << " \n";
    }

    int run = std::stoi(sv[0]);
    std::string comment = sv[1];
    std::string create_time = sv[2];
    int run_type_id = std::stoi(sv[3]);

    // limit on the range
    if (run < rmin || run > rmax) pass = false;
    // limit on the number of runs
    if (runsel.last() > 0 && runv.size() >= size_t(runsel.last())) pass = false;

    std::time_t rtime;
    rc = TimeUtility::parseTimeTZ(create_time, rtime);
    if (rc != 0) {
      throw cet::exception("RUNTOOL_BAD_TIME")
          << " RunTool::listRuns can't parse time" << create_time << " \n";
    }
    // limit on time range
    if (rtime < tmin || rtime > tmax) pass = false;
    // limit on daysage
    if (rtime < dtime) pass = false;
    // limits on run types
    if (itypes.size() > 0) {
      if (std::find(itypes.begin(), itypes.end(), run_type_id) == itypes.end())
        pass = false;
    }

    if (pass) {
      RunInfo runInfo;

      // Set the main run record
      RunRecord runRecord;
      runRecord.setRunNumber(run);
      runRecord.setComment(comment);
      runRecord.setCreateTime(create_time);
      runRecord.setRunTypeId(run_type_id);
      runInfo.setRunRecord(runRecord);

      // Fetch config records if requested.  Only the columns and subsystems
      // the caller asked for -- see ConfigSelect for why that matters.
      if (configsel.fetch) {
        tcsv.clear();
        // Column order is fixed here and indexed by position below, so the
        // two forms differ only in whether settings is present.
        select = configsel.settings
                     ? "run_number,subsystem,settings,create_time,version"
                     : "run_number,subsystem,create_time,version";
        size_t const isettings = 2;
        size_t const itime = configsel.settings ? 3 : 2;
        size_t const iversion = configsel.settings ? 4 : 3;
        size_t const nfields = configsel.settings ? 5 : 4;

        table = "online.config";
        where.clear();
        std::string ww = std::string("run_number:eq:") + std::to_string(run);
        where.emplace_back(ww);
        if (!configsel.subsystem.empty()) {
          where.emplace_back("subsystem:eq:" + configsel.subsystem);
        }
        if (!configsel.notSubsystem.empty()) {
          where.emplace_back("subsystem:ne:" + configsel.notSubsystem);
        }
        order = "subsystem";
        rc = _reader.query(tcsv, select, table, where, order);
        if (rc != 0) {
          throw cet::exception("RUNTOOL_BAD_CONFIG_QUERY")
              << " RunTool::listRuns failed to retrieve configs for run " << run
              << "\n";
        }

        if (!tcsv.empty()) {
          StringVec crows = splitString(tcsv, "\n", "", "", true, false);
          for (auto const& crow : crows) {
            StringVec cfields = DbUtil::splitCsv(crow, true);
            if (cfields.size() != nfields) {
              throw cet::exception("RUNTOOL_CONFIG_PARSE")
                  << " RunTool::listRuns expected " << nfields
                  << " config fields, found " << cfields.size() << " for run "
                  << run << "\n";
            }
            RunConfig config;
            config.setRunNumber(std::stoi(cfields[0]));
            config.setSubsystem(cfields[1]);
            if (configsel.settings) {
              // binds RunConfig::setSettings(std::string&&), so the blob --
              // up to ~9 MB for a TRG config -- is moved in, not copied
              config.setSettings(DbUtil::simplfyQeString(cfields[isettings]));
            }
            config.setCreateTime(cfields[itime]);
            config.setVersion(std::stoi(cfields[iversion]));
            runInfo.addConfig(config);
          }
        }
      }  // end configs

      // Fetch transition records if requested
      if (transitions) {
        tcsv.clear();
        select = "run_number,type_id,cause_id,transition_time";
        table = "online.run_transition";
        where.clear();
        std::string ww = std::string("run_number:eq:") + std::to_string(run);
        where.emplace_back(ww);
        order = "transition_time";
        rc = _reader.query(tcsv, select, table, where, order);
        if (rc != 0) {
          throw cet::exception("RUNTOOL_BAD_TRANSITION_QUERY")
              << " RunTool::listRuns failed to retrieve transitions for run "
              << run << "\n";
        }

        if (!tcsv.empty()) {
          StringVec transRows =
              splitString(tcsv, "\n", "\"", "\\", true, false);
          for (auto const& transCsv : transRows) {
            StringVec transSv = splitString(transCsv);
            if (transSv.size() >= 3) {
              RunTransition trans;
              trans.setRunNumber(std::stoi(transSv[0]));
              trans.setTypeId(std::stoi(transSv[1]));
              trans.setCauseId((transSv.size() > 2 && transSv[2] != "None")
                                   ? std::stoi(transSv[2])
                                   : 0);
              if (transSv.size() > 3) trans.setTransitionTime(transSv[3]);
              runInfo.addTransition(trans);
            }
          }
        }
      }  // end transitions

      // Fetch subrun records if requested
      if (subruns) {
        tcsv.clear();
        select =
            "run_number,subrun_number,n_events,n_on_spill,n_off_spill,min_ewt,"
            "max_ewt,start_time_unix,stop_time_unix,event_mode_counts,created_"
            "at,n_null";
        table = "online.subrun";
        where.clear();
        std::string ww = std::string("run_number:eq:") + std::to_string(run);
        where.emplace_back(ww);
        order = "subrun_number";
        rc = _reader.query(tcsv, select, table, where, order);
        if (rc != 0) {
          throw cet::exception("RUNTOOL_BAD_SUBRUN_QUERY")
              << " RunTool::listRuns failed to retrieve subruns for run " << run
              << "\n";
        }

        if (!tcsv.empty()) {
          StringVec subrunRows =
              splitString(tcsv, "\n", "\"", "\\", true, false);
          for (auto const& subrunCsv : subrunRows) {
            StringVec subrunSv = splitString(subrunCsv);
            if (subrunSv.size() >= 2) {
              RunSubRun subrun;
              subrun.setRunNumber(std::stoi(subrunSv[0]));
              subrun.setSubrunNumber(std::stoi(subrunSv[1]));
              if (subrunSv.size() > 2 && subrunSv[2] != "None")
                subrun.setNEvents(std::stol(subrunSv[2]));
              if (subrunSv.size() > 3 && subrunSv[3] != "None")
                subrun.setNOnSpill(std::stol(subrunSv[3]));
              if (subrunSv.size() > 4 && subrunSv[4] != "None")
                subrun.setNOffSpill(std::stol(subrunSv[4]));
              if (subrunSv.size() > 5 && subrunSv[5] != "None")
                subrun.setMinEwt(std::stol(subrunSv[5]));
              if (subrunSv.size() > 6 && subrunSv[6] != "None")
                subrun.setMaxEwt(std::stol(subrunSv[6]));
              if (subrunSv.size() > 7 && subrunSv[7] != "None")
                subrun.setStartTimeUnix(std::stoi(subrunSv[7]));
              if (subrunSv.size() > 8 && subrunSv[8] != "None")
                subrun.setStopTimeUnix(std::stoi(subrunSv[8]));
              if (subrunSv.size() > 9) subrun.setEventModeCounts(subrunSv[9]);
              if (subrunSv.size() > 10) subrun.setCreatedAt(subrunSv[10]);
              if (subrunSv.size() > 11 && subrunSv[11] != "None")
                subrun.setNNull(std::stol(subrunSv[11]));
              runInfo.addSubrun(subrun);
            }
          }
        }
      }  // end subruns

      runv.emplace_back(runInfo);
    }  // end if pass
  }

  return runv;
}

//**************************************************
void RunTool::printRun(const RunInfo& info) {
  const RunRecord& runRecord = info.runRecord();
  std::string create_time = runRecord.createTime();
  if (create_time.size() > 19) {
    create_time = create_time.substr(0, 19);
  }

  // Print basic run info
  std::cout << runRecord.runNumber();
  std::cout << std::setw(5) << runRecord.runTypeId();
  std::cout << std::setw(23) << create_time;
  std::cout << "\n";

  // Print configs if present
  if (info.configs().size() > 0) {
    std::cout << "  configs (" << info.configs().size() << "):\n";
    for (const auto& config : info.configs()) {
      std::cout << std::setw(12) << config.subsystem() << std::setw(3)
                << config.version() << "   " << config.createTime() << "\n";
    }
  }

  // Print transitions if present with column headers
  if (info.transitions().size() > 0) {
    // Get transition type names
    std::map<int, std::string> transitionTypes = flags(FlagType::transition);

    std::cout << "  transitions (" << info.transitions().size() << "):\n";
    std::cout << "    " << std::setw(8) << "type_id" << std::setw(20)
              << "type_name"
              << "  transition_time\n";
    for (const auto& trans : info.transitions()) {
      std::string type_name = "";
      auto it = transitionTypes.find(trans.typeId());
      if (it != transitionTypes.end()) {
        type_name = it->second;
      }

      std::cout << "    " << std::setw(8) << trans.typeId() << std::setw(20)
                << type_name << "  " << trans.transitionTime() << "\n";
    }
  }

  // Print subruns if present with column headers
  if (info.subruns().size() > 0) {
    std::cout << "  subruns (" << info.subruns().size() << "):\n";
    std::cout << "    " << std::setw(8) << "subrun" << std::setw(12) << "events"
              << std::setw(15) << "min_ewt" << std::setw(15) << "max_ewt"
              << "  start_time                stop_time\n";

    // Save current TZ environment variable to restore later
    const char* old_tz = std::getenv("TZ");
    std::string saved_tz = old_tz ? old_tz : "";

    // Set timezone to Central US (America/Chicago) once before the loop
    setenv("TZ", "America/Chicago", 1);
    tzset();

    for (const auto& subrun : info.subruns()) {
      // Convert Unix timestamps to ISO8601 format in Central US time
      std::time_t start_t = subrun.startTimeUnix();
      std::time_t stop_t = subrun.stopTimeUnix();
      char start_buf[32], stop_buf[32];

      std::strftime(start_buf, sizeof(start_buf), "%Y-%m-%d %H:%M:%S",
                    std::localtime(&start_t));
      std::strftime(stop_buf, sizeof(stop_buf), "%Y-%m-%d %H:%M:%S",
                    std::localtime(&stop_t));

      std::cout << "    " << std::setw(8) << subrun.subrunNumber()
                << std::setw(12) << subrun.nEvents() << std::setw(15)
                << subrun.minEwt() << std::setw(15) << subrun.maxEwt() << "  "
                << start_buf << "  " << stop_buf << "\n";
    }

    // Restore original TZ environment variable
    if (!saved_tz.empty()) {
      setenv("TZ", saved_tz.c_str(), 1);
    } else {
      unsetenv("TZ");
    }
    tzset();
  }
}

//**************************************************
// Same content as printRun, as a serialized JSON object. configs/
// transitions/subruns are always present as arrays (empty if not fetched/
// not present) rather than omitted, so a consumer can rely on a fixed
// schema shape regardless of which of -c/-a/-s were passed -- unlike the
// text format, which only prints a section when it's non-empty.
//
// Unlike printRun's text format, this decodes run type_name in addition to
// transition type_name (printRun only decodes the latter) -- both are one
// flags() lookup away, and a JSON consumer benefits from not having to
// separately call -f and cross-reference run/transition type ids by hand.
//
// Subrun start/stop times are emitted as the raw Unix timestamps rather
// than the fixed America/Chicago-localized strings printRun renders --
// unambiguous for a machine reader, and avoids that function's global TZ
// environment-variable save/set/restore dance entirely.
std::string RunTool::runJson(const RunInfo& info) {
  const RunRecord& runRecord = info.runRecord();

  std::map<int, std::string> runTypes = flags(FlagType::run);
  std::map<int, std::string> transitionTypes = flags(FlagType::transition);

  nlohmann::json out = nlohmann::json::object();
  out["run"] = runRecord.runNumber();
  out["type_id"] = runRecord.runTypeId();
  auto rit = runTypes.find(runRecord.runTypeId());
  out["type_name"] = (rit != runTypes.end()) ? rit->second : "";
  out["create_time"] = runRecord.createTime();

  nlohmann::json configs = nlohmann::json::array();
  for (auto const& config : info.configs()) {
    nlohmann::json c = nlohmann::json::object();
    c["subsystem"] = config.subsystem();
    c["version"] = config.version();
    c["create_time"] = config.createTime();
    configs.push_back(c);
  }
  out["configs"] = configs;

  nlohmann::json transitions = nlohmann::json::array();
  for (auto const& trans : info.transitions()) {
    nlohmann::json t = nlohmann::json::object();
    t["type_id"] = trans.typeId();
    auto tit = transitionTypes.find(trans.typeId());
    t["type_name"] = (tit != transitionTypes.end()) ? tit->second : "";
    t["transition_time"] = trans.transitionTime();
    transitions.push_back(t);
  }
  out["transitions"] = transitions;

  nlohmann::json subruns = nlohmann::json::array();
  for (auto const& subrun : info.subruns()) {
    nlohmann::json s = nlohmann::json::object();
    s["subrun"] = subrun.subrunNumber();
    s["events"] = subrun.nEvents();
    s["min_ewt"] = subrun.minEwt();
    s["max_ewt"] = subrun.maxEwt();
    s["start_time_unix"] = subrun.startTimeUnix();
    s["stop_time_unix"] = subrun.stopTimeUnix();
    subruns.push_back(s);
  }
  out["subruns"] = subruns;

  return out.dump(1, ' ');
}
