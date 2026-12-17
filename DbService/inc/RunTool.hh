#ifndef DbService_RunTool_hh
#define DbService_RunTool_hh

// This class takes a user request, queries the run_info offline
// replica database and returns information about the run configuration

#include "Offline/DbService/inc/DbReader.hh"
#include "Offline/DbService/inc/RunInfo.hh"
#include "Offline/DbService/inc/RunSelect.hh"

#include <string>

namespace mu2e {

// Which online.config rows and columns listRuns should fetch for a run.
//
// The settings column is a jsonb blob of a few MB per subsystem -- one run's
// nine configs are 21 MB -- so fetching all of it when the caller will read
// one subsystem, or none of it, dominates the cost of the whole query.  Each
// field below maps onto something the query engine can actually do: a column
// list, "subsystem:eq:X", and "subsystem:ne:X".  (It has no "in" operator --
// an unsupported operator returns an empty result with HTTP 200 rather than
// an error, so only eq and ne are used here.)
//
// Server-side narrowing only ever removes rows a caller was going to skip
// anyway; the client-side subsystem checks in RunInfo::dbTables2/dbTables3/
// triggerMenu remain the authority on which configs contribute.
struct ConfigSelect {
  bool fetch = false;         // fetch online.config rows at all
  bool settings = true;       // include the (large) settings column
  std::string subsystem;      // non-empty: only this subsystem
  std::string notSubsystem;   // non-empty: every subsystem but this one

  ConfigSelect() = default;
  ConfigSelect(bool qfetch, bool qsettings) :
      fetch(qfetch), settings(qsettings) {}
};

class RunTool {
 public:
  enum class FlagType { run = 0, transition = 1 };

  RunTool();

  // fill argument with the names of all flag types
  std::map<int, std::string> flags(FlagType ftype);
  // Both flag types (run, transition) as a single JSON object -- string
  // return, same SWIG-compatibility reason as runJson(). Lives on the class
  // rather than in runTool_main.cc so it's reachable from the Python/SWIG
  // binding too, not just the CLI.
  std::string flagsJson();
  RunInfo::RunVec listRuns(const RunSelect& runsel,
                           const ConfigSelect& configsel,
                           bool transitions = false, bool subruns = false);
  // Overload keeping the original bool interface: configs=true means every
  // subsystem including the settings blob, which is what it has always done.
  // GrlTool and the SWIG binding call this form.
  RunInfo::RunVec listRuns(const RunSelect& runsel, bool configs = false,
                           bool transitions = false, bool subruns = false) {
    return listRuns(runsel, ConfigSelect(configs, true), transitions, subruns);
  }
  void printRun(const RunInfo& info);
  // Same content as printRun, as a JSON object (serialized text, not a
  // nlohmann::json return type -- this class is SWIG-wrapped and
  // nlohmann::json isn't a SWIG-recognized type, same reason
  // RunInfo::dbTables2/3() and RunConfig::dbTables2/3() return std::string).
  std::string runJson(const RunInfo& info);

 private:
  // read the database via query_engine
  DbReader _reader;

  // Memoized flags() results -- online.run_type/online.run_transition_type
  // are job-constant, so the first query's result is reused for the
  // lifetime of this RunTool instance rather than re-querying on every
  // call. Matters because flags() is called once or twice per run from
  // runJson() (and, with -a, from printRun()) -- unmemoized, that's two
  // extra database round-trips per run in the JSON run-listing path.
  std::map<int, std::string> _runFlagsCache;
  std::map<int, std::string> _transitionFlagsCache;
  bool _runFlagsCached = false;
  bool _transitionFlagsCached = false;
};

}  // namespace mu2e

#endif
