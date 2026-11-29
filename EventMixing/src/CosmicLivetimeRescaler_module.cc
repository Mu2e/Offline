//
// CosmicLivetimeRescaler: rewrite the stage-2 CosmicLivetime of a resampled
// CRY sample made before the Mu2eProductMixer fix (Mu2e/Offline#1940, in
// Offline v13_36_00).
//
// The old mixer stored, per stage-2 SubRun,
//   livetime  = L1 * floor(N/G)      primaries = P1 * floor(N/G)
// where L1, P1 are the stage-1 SubRun's livetime and primaries, N is the
// stage-2 draw count and G the stage-1 post-filter GenEventCount. The fixed
// mixer stores
//   livetime  = L1 * (N/G)           primaries = (unsigned long long)(P1 * N/G)
// This module recovers L1 and P1 from the stored product, takes N and G per
// (run, subrun) from a table built from the file catalog, and writes the
// fixed mixer's values. Events pass through untouched.
//
// Table format, one line per SubRun, '#' starts a comment:
//   run subrun N G
// A SubRun missing from the table, a stored product that is not an integer
// multiple of floor(N/G), or floor(N/G) == 0 (nothing left to rescale) throws.
//
// Run it with the module label of the original product ("CosmicResampler")
// and instance "mixed", read the original with its process name, and drop the
// original in the output, so that exactly one CosmicLivetime per SubRun
// remains (the standard printer sums every CosmicLivetime it finds):
//
//   physics.producers.CosmicResampler : {
//     module_type : CosmicLivetimeRescaler
//     input       : "CosmicResampler:mixed:CosmicS2"
//     table       : "path/to/table.txt"   # absolute, or on MU2E_SEARCH_PATH
//   }
//   outputs.Output.outputCommands : [ "keep *_*_*_*",
//     "drop mu2e::CosmicLivetime_CosmicResampler_mixed_CosmicS2" ]
//

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/SubRun.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Utilities/InputTag.h"
#include "cetlib_except/exception.h"
#include "fhiclcpp/types/Atom.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "Offline/MCDataProducts/inc/CosmicLivetime.hh"

#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>

namespace mu2e {

  class CosmicLivetimeRescaler : public art::EDProducer {
  public:
    struct Config {
      using Name = fhicl::Name;
      using Comment = fhicl::Comment;
      fhicl::Atom<art::InputTag> input{
          Name("input"),
          Comment("Stored CosmicLivetime with its process name, "
                  "e.g. CosmicResampler:mixed:CosmicS2")};
      fhicl::Atom<std::string> table{
          Name("table"),
          Comment("Table file, one 'run subrun N G' line per SubRun: an absolute path, or a path "
                  "found through MU2E_SEARCH_PATH")};
      fhicl::Atom<std::string> instance{Name("instance"), Comment("Output instance name"),
                                        "mixed"};
      fhicl::Atom<int> verbosity{Name("verbosity"), Comment("1: one line per SubRun"), 1};
    };
    using Parameters = art::EDProducer::Table<Config>;

    explicit CosmicLivetimeRescaler(Parameters const& conf);

    void produce(art::Event&) override {}
    void endSubRun(art::SubRun& sr) override;
    void endJob() override;

  private:
    art::InputTag input_;
    std::string instance_;
    int verbosity_;
    using RunSubRun = std::pair<unsigned, unsigned>;
    using DrawsAndGenerated = std::pair<unsigned long long, unsigned long long>; // N, G
    std::map<RunSubRun, DrawsAndGenerated> table_;
    unsigned nSubRuns_ = 0;
    double storedSum_ = 0.;
    double newSum_ = 0.;
  };

  CosmicLivetimeRescaler::CosmicLivetimeRescaler(Parameters const& conf) :
      art::EDProducer{conf}, input_(conf().input()), instance_(conf().instance()),
      verbosity_(conf().verbosity()) {
    consumes<CosmicLivetime, art::InSubRun>(input_);
    produces<CosmicLivetime, art::InSubRun>(instance_);

    // an absolute path is used as is; anything else is looked up on MU2E_SEARCH_PATH
    const std::string table = conf().table();
    const std::string path =
        (!table.empty() && table.front() == '/') ? table : ConfigFileLookupPolicy()(table);
    std::ifstream in(path);
    if (!in) {
      throw cet::exception("BADCONFIG")
          << "CosmicLivetimeRescaler: cannot open table " << path << "\n";
    }
    std::string line;
    unsigned lineNo = 0;
    while (std::getline(in, line)) {
      ++lineNo;
      const auto hash = line.find('#');
      if (hash != std::string::npos) line.erase(hash);
      std::istringstream ss(line);
      unsigned run, subrun;
      unsigned long long n, g;
      if (!(ss >> run)) continue; // blank or comment line
      if (!(ss >> subrun >> n >> g) || g == 0) {
        throw cet::exception("BADCONFIG") << "CosmicLivetimeRescaler: bad line " << lineNo << " in "
                                          << path << ": " << line << "\n";
      }
      const auto key = std::make_pair(run, subrun);
      if (table_.count(key)) {
        throw cet::exception("BADCONFIG") << "CosmicLivetimeRescaler: run " << run << " subrun "
                                          << subrun << " appears twice in " << path << "\n";
      }
      table_[key] = std::make_pair(n, g);
    }
    if (table_.empty()) {
      throw cet::exception("BADCONFIG")
          << "CosmicLivetimeRescaler: no entries in " << path << "\n";
    }
    mf::LogInfo("CosmicLivetimeRescaler") << "read " << table_.size() << " SubRuns from " << path;
  }

  void CosmicLivetimeRescaler::endSubRun(art::SubRun& sr) {
    const auto key = std::make_pair(sr.run(), sr.subRun());
    const auto it = table_.find(key);
    if (it == table_.end()) {
      throw cet::exception("BADINPUT") << "CosmicLivetimeRescaler: run " << sr.run() << " subrun "
                                       << sr.subRun() << " is not in the table\n";
    }
    const unsigned long long n = it->second.first;
    const unsigned long long g = it->second.second;
    const unsigned long long k = n / g; // what the old mixer applied
    if (k == 0) {
      throw cet::exception("BADINPUT")
          << "CosmicLivetimeRescaler: run " << sr.run() << " subrun " << sr.subRun()
          << ": floor(N/G) = 0, the stored livetime holds nothing to rescale\n";
    }

    const auto& old = *sr.getValidHandle<CosmicLivetime>(input_);
    if (old.primaries() % k != 0) {
      throw cet::exception("BADINPUT")
          << "CosmicLivetimeRescaler: run " << sr.run() << " subrun " << sr.subRun()
          << ": stored primaries " << old.primaries() << " are not a multiple of floor(N/G) = " << k
          << "; not an old-mixer product, or the table does not match\n";
    }
    const unsigned long long p1 = old.primaries() / k;
    const float l1 = old.liveTime() / static_cast<float>(k);

    // the fixed mixer's arithmetic (Mu2eProductMixer::endSubRun)
    const float scaling = static_cast<float>(n) / static_cast<float>(g);
    auto fixed = std::make_unique<CosmicLivetime>(p1 * scaling, old.area(), old.lowE(),
                                                  old.highE(), old.fluxConstant(), l1 * scaling);

    ++nSubRuns_;
    storedSum_ += old.liveTime();
    newSum_ += fixed->liveTime();
    if (verbosity_ > 0) {
      mf::LogInfo("CosmicLivetimeRescaler")
          << "run " << sr.run() << " subrun " << sr.subRun() << " N " << n << " G " << g
          << " k " << k
          << " stored " << old.liveTime() << " s, " << old.primaries() << " primaries -> "
          << fixed->liveTime() << " s, " << fixed->primaries() << " primaries";
    }
    sr.put(std::move(fixed), instance_, art::fullSubRun());
  }

  void CosmicLivetimeRescaler::endJob() {
    mf::LogInfo("CosmicLivetimeRescaler")
        << nSubRuns_ << " SubRuns rescaled: stored " << storedSum_ << " s -> " << newSum_
        << " s"
        << (storedSum_ > 0 ? " (x" + std::to_string(newSum_ / storedSum_) + ")" : std::string());
  }

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::CosmicLivetimeRescaler)
