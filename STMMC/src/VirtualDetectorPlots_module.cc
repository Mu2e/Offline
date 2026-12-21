// Histograms the StepPointMCs in one virtual detector directly from art files, with no
// intermediate tree. Raw step quantities only, no VDResampler transform.
//
// For each requested pdgId, in its own directory pdg<id> (a minus sign written as 'm'):
//   h_x, h_y [mm], h_t [ns], h_log10t, h_px, h_py, h_pz, h_pTot [MeV/c], h_Ek [MeV],
//   h2_y_vs_x
// z is not plotted: each species' z extent, and how many steps fall outside the expected
// [ZMin, ZMax], is reported in the endJob summary instead.
// and, for photons only, a focused kinetic-energy histogram around each PhotonLines entry:
//   h_Ek_<line>keV over [line - PhotonLineHalfWidth, line + PhotonLineHalfWidth] keV
// Ek is the kinetic energy, as in VirtualDetectorTree; for photons it is the photon energy.
// Hit times span many orders of magnitude - prompt hits at ns, the 844 keV line from 27Mg
// decay (half-life ~9.5 min) at ~1e11 ns - so h_t shows the prompt window on a linear axis
// (later hits in its overflow) and h_log10t shows log10(t/ns) over the full span; t <= 0
// goes to h_log10t's underflow.
//
// Steps in other virtual detectors are skipped. Steps of other species are counted in the
// endJob summary but not plotted.
//
// Original author: Yongyi Wu

// stdlib includes
#include <cmath>
#include <map>
#include <sstream>
#include <string>
#include <vector>

// art includes
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"

// exception handling
#include "cetlib_except/exception.h"

// fhicl includes
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"

// message handling
#include "messagefacility/MessageLogger/MessageLogger.h"

// Offline includes
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/StepPointMC.hh"

// ROOT includes
#include "TH1D.h"
#include "TH2D.h"

namespace mu2e {
  class VirtualDetectorPlots : public art::EDAnalyzer {
    public:
      using Name=fhicl::Name;
      using Comment=fhicl::Comment;
      struct Config {
        fhicl::Atom<art::InputTag> StepPointMCsTag{Name("StepPointMCsTag"), Comment("Tag identifying the StepPointMCs")};
        fhicl::Atom<art::InputTag> SimParticlemvTag{Name("SimParticlemvTag"), Comment("Tag identifying the SimParticlemv")};
        fhicl::Atom<unsigned long> VirtualDetectorId{Name("VirtualDetectorId"), Comment("Only steps in this virtual detector are plotted")};
        fhicl::Sequence<int> pdgIds{Name("pdgIds"), Comment("Species to plot, each in its own directory")};
        fhicl::Atom<double> XMin{Name("XMin"), Comment("x axis lower edge (mm)")};
        fhicl::Atom<double> XMax{Name("XMax"), Comment("x axis upper edge (mm), raised to a whole number of bins")};
        fhicl::Atom<double> YMin{Name("YMin"), Comment("y axis lower edge (mm)")};
        fhicl::Atom<double> YMax{Name("YMax"), Comment("y axis upper edge (mm), raised to a whole number of bins")};
        fhicl::Atom<double> XYBinWidth{Name("XYBinWidth"), Comment("x and y bin width (mm), for h_x, h_y and h2_y_vs_x")};
        fhicl::Atom<double> ZMin{Name("ZMin"), Comment("Expected lower bound of step z (mm); steps outside [ZMin, ZMax] are counted in the summary")};
        fhicl::Atom<double> ZMax{Name("ZMax"), Comment("Expected upper bound of step z (mm)")};
        fhicl::Sequence<double> PhotonLines{Name("PhotonLines"), Comment("Photon line energies (keV) to give a focused h_Ek_<line>keV")};
        fhicl::Atom<double> PhotonLineHalfWidth{Name("PhotonLineHalfWidth"), Comment("Half width of each focused window (keV)")};
        fhicl::Atom<double> PhotonLineBinWidth{Name("PhotonLineBinWidth"), Comment("Bin width of the focused windows (keV)")};
      };
      using Parameters = art::EDAnalyzer::Table<Config>;
      explicit VirtualDetectorPlots(const Parameters& conf);
      void analyze(const art::Event& event) override;
      void endJob() override;
    private:
      struct Hists {
        TH1D *x = nullptr, *y = nullptr, *t = nullptr, *log10t = nullptr;
        TH1D *px = nullptr, *py = nullptr, *pz = nullptr, *pTot = nullptr, *Ek = nullptr;
        TH2D *yx = nullptr;
        std::vector<TH1D*> lines; // photons only, one per PhotonLines entry
        long n = 0;
        long nOutsideZ = 0;       // steps with z outside [ZMin, ZMax]
        double zLo = 0., zHi = 0.; // the most extreme z seen
      };
      art::ProductToken<StepPointMCCollection> StepPointMCsToken;
      art::ProductToken<SimParticleCollection> SimParticlemvToken;
      unsigned long virtualDetectorId = 0;
      double zMin = 0., zMax = 0.;
      std::vector<double> photonLines;
      GlobalConstantsHandle<ParticleDataList> pdt;
      std::map<int, Hists> hists;        // pdgId -> its histograms
      std::map<int, long> otherPdgIds;   // pdgId -> count, species not plotted
      long nOtherVD = 0;
  };

  namespace {
    // Number of bins of width w covering [lo, hi], rounding up.
    int nBins(double lo, double hi, double w, const std::string& what) {
      if (!(w > 0.0) || !(hi > lo))
        throw cet::exception("VirtualDetectorPlots") << what << ": need max > min and a positive bin width, got ["
                                                     << lo << ", " << hi << "] with width " << w << ".";
      return static_cast<int>(std::ceil((hi - lo) / w - 1e-9));
    }
    // -10 -> "m10", 1808.65 -> "1808p65"
    std::string token(double v) {
      std::ostringstream os;
      os << v;
      std::string s = os.str();
      for (char& c : s) {
        if (c == '-') c = 'm';
        else if (c == '.') c = 'p';
      }
      return s;
    }
  }

  VirtualDetectorPlots::VirtualDetectorPlots(const Parameters& conf) :
    art::EDAnalyzer(conf),
    StepPointMCsToken(consumes<StepPointMCCollection>(conf().StepPointMCsTag())),
    SimParticlemvToken(consumes<SimParticleCollection>(conf().SimParticlemvTag())),
    virtualDetectorId(conf().VirtualDetectorId()),
    zMin(conf().ZMin()),
    zMax(conf().ZMax()),
    photonLines(conf().PhotonLines()) {
      if (!(zMax > zMin))
        throw cet::exception("VirtualDetectorPlots") << "ZMax must be above ZMin, got [" << zMin << ", " << zMax << "].";
      const double xyW = conf().XYBinWidth();
      const int nx = nBins(conf().XMin(), conf().XMax(), xyW, "x axis");
      const int ny = nBins(conf().YMin(), conf().YMax(), xyW, "y axis");
      const double xLo = conf().XMin(), xHi = xLo + nx * xyW;
      const double yLo = conf().YMin(), yHi = yLo + ny * xyW;
      const double lineHW = conf().PhotonLineHalfWidth(), lineW = conf().PhotonLineBinWidth();
      if (!(lineHW > 0.0))
        throw cet::exception("VirtualDetectorPlots") << "PhotonLineHalfWidth must be positive, got " << lineHW << " keV.";

      art::ServiceHandle<art::TFileService> tfs;
      for (int pdg : conf().pdgIds()) {
        if (hists.count(pdg))
          throw cet::exception("VirtualDetectorPlots") << "pdgId " << pdg << " is listed twice in pdgIds.";
        // Neutrons reach much higher momenta than photons and electrons.
        const bool neutron = (pdg == 2112); // PDGCode::n0
        const double pMax = neutron ? 500. : 8.;     // MeV/c
        const double ekMax = neutron ? 100. : 16.;   // MeV
        const int ekBins = neutron ? 10000 : 16000;  // 10 keV and 1 keV
        const double tMax = neutron ? 20000. : 5000.; // ns
        const int tBins = static_cast<int>(tMax / 10.); // 10 ns

        art::TFileDirectory dir = tfs->mkdir("pdg" + token(pdg));
        Hists& h = hists[pdg];
        h.x      = dir.make<TH1D>("h_x",      ";x [mm];steps", nx, xLo, xHi);
        h.y      = dir.make<TH1D>("h_y",      ";y [mm];steps", ny, yLo, yHi);
        // Every axis is fixed: automatic (xmin == xmax) axes came out empty with the ROOT
        // version in use.
        h.t      = dir.make<TH1D>("h_t",      ";t [ns];steps", tBins, 0., tMax);
        h.log10t = dir.make<TH1D>("h_log10t", ";log_{10}(t/ns);steps", 1500, -3., 12.); // 1 ps to ~17 min, 100 bins/decade
        h.px     = dir.make<TH1D>("h_px",     ";px [MeV/c];steps", 2000, -pMax, pMax);
        h.py     = dir.make<TH1D>("h_py",     ";py [MeV/c];steps", 2000, -pMax, pMax);
        h.pz     = dir.make<TH1D>("h_pz",     ";pz [MeV/c];steps", 2000, -pMax, pMax);
        h.pTot   = dir.make<TH1D>("h_pTot",   ";|p| [MeV/c];steps", 2000, 0., pMax);
        h.Ek     = dir.make<TH1D>("h_Ek",     ";E_{k} [MeV];steps", ekBins, 0., ekMax);
        h.yx     = dir.make<TH2D>("h2_y_vs_x", ";x [mm];y [mm]", nx, xLo, xHi, ny, yLo, yHi);
        if (pdg == 22) { // PDGCode::gamma
          for (double line : photonLines) {
            const double lo = line - lineHW;
            const int n = nBins(lo, line + lineHW, lineW, "photon line window");
            const std::string name = "h_Ek_" + token(line) + "keV";
            h.lines.push_back(dir.make<TH1D>(name.c_str(), ";E_{#gamma} [keV];steps", n, lo, lo + n * lineW));
          }
        }
      }
    };

  void VirtualDetectorPlots::analyze(const art::Event& event) {
    auto const& StepPointMCs = event.getProduct(StepPointMCsToken);
    if (StepPointMCs.empty())
      return;
    auto const& SimParticles = event.getProduct(SimParticlemvToken);

    for (const StepPointMC& step : StepPointMCs) {
      if (step.virtualDetectorId() != virtualDetectorId) {
        ++nOtherVD;
        continue;
      }
      const SimParticle& particle = SimParticles.at(step.trackId());
      const int pdgId = particle.pdgId();
      auto it = hists.find(pdgId);
      if (it == hists.end()) {
        ++otherPdgIds[pdgId];
        continue;
      }
      Hists& h = it->second;
      const CLHEP::Hep3Vector& pos = step.position();
      const CLHEP::Hep3Vector& mom = step.momentum();
      const double mass = pdt->particle(pdgId).mass();
      const double ek = std::sqrt(mom.mag2() + mass*mass) - mass; // MeV
      const double t = step.time();
      h.x->Fill(pos.x());
      h.y->Fill(pos.y());
      // 1e-6 mm of slack: steps sit on the VD faces, which the geometry computes as sums of
      // doubles, so a step on a face can differ from ZMin/ZMax by rounding.
      if (pos.z() < zMin - 1e-6 || pos.z() > zMax + 1e-6)
        ++h.nOutsideZ;
      if (h.n == 0 || pos.z() < h.zLo) h.zLo = pos.z();
      if (h.n == 0 || pos.z() > h.zHi) h.zHi = pos.z();
      h.t->Fill(t);
      h.log10t->Fill(t > 0. ? std::log10(t) : h.log10t->GetXaxis()->GetXmin() - 1.);
      h.px->Fill(mom.x());
      h.py->Fill(mom.y());
      h.pz->Fill(mom.z());
      h.pTot->Fill(mom.mag());
      h.Ek->Fill(ek);
      h.yx->Fill(pos.x(), pos.y());
      for (TH1D* l : h.lines)
        l->Fill(1000. * ek); // keV
      ++h.n;
    }
  };

  void VirtualDetectorPlots::endJob() {
    mf::LogInfo log("VirtualDetectorPlots");
    log << "========= VD" << virtualDetectorId << " summary =========\n";
    for (const auto& [pdg, h] : hists) {
      log << "PDGID " << pdg << ": " << h.n << " steps\n";
      if (h.n > 0)
        log << "  z from " << h.zLo << " to " << h.zHi << " mm; " << h.nOutsideZ
            << " outside the expected [" << zMin << ", " << zMax << "]\n";
      for (size_t i = 0; i < h.lines.size(); ++i) {
        const TH1D* l = h.lines[i];
        log << "  " << photonLines[i] << " keV window: "
            << static_cast<long>(l->Integral(1, l->GetNbinsX())) << " steps\n";
      }
    }
    for (const auto& [pdg, n] : otherPdgIds)
      log << "PDGID " << pdg << ": " << n << " steps, not plotted\n";
    log << "Steps in other virtual detectors, skipped: " << nOtherVD << "\n";
    log << "=====================================\n";
  };
}; // end namespace mu2e

DEFINE_ART_MODULE(mu2e::VirtualDetectorPlots)
