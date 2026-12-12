//
// A module to plot coincidence cluster time differences between different sector types
// to find the time offsets between sector types
//
//
// Original Author: Ralf Ehrlich

#include "Offline/RecoDataProducts/inc/CrvCoincidenceCluster.hh"

#include "canvas/Persistency/Common/Ptr.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "fhiclcpp/ParameterSet.h"

#include <string>

#include <TH1F.h>
#include <TCanvas.h>
#include <TVirtualPad.h>
#include <TText.h>
#include <TROOT.h>

#include <TError.h>

namespace
{
  ErrorHandlerFunc_t oldHandler = nullptr;

  void QuietPrintHandler(int level, Bool_t abort, const char* location, const char* msg)
  {
    // Suppress only TCanvas::Print informational messages.
    if (level == kInfo && strcmp(location, "TCanvas::Print") == 0) return;
    oldHandler(level, abort, location, msg);
  }
}

namespace mu2e
{
  class CrvSectorTimeOffsets : public art::EDAnalyzer
  {
    public:
    using Name=fhicl::Name;
    using Comment=fhicl::Comment;
    struct Config
    {
      fhicl::Atom<std::string> crvCoincidenceClusterModuleLabel{Name("crvCoincidenceClusterModuleLabel"), Comment("CrvCoincidenceCluster Label")};
      fhicl::Atom<std::string> pdfFileName{Name("pdfFileName"), Comment("name of the pdf file name with the time difference plots")};
      fhicl::Atom<double>      rangeAroundMedian{Name("rangeAroundMedian"), Comment("full range around median to be used to find the mean")};
      fhicl::Sequence<fhicl::Sequence<int,2u> >  sectorTypePairs{Name("sectorTypePairs"), Comment("sector type pairs that need their coincidence cluster times to match")};
    };

    using Parameters = art::EDAnalyzer::Table<Config>;
    explicit CrvSectorTimeOffsets(const Parameters& conf);
    ~CrvSectorTimeOffsets() override;
    void analyze(const art::Event& e) override;
    void beginJob() override;
    void endJob() override;

    private:
    std::string                         _crvCoincidenceClusterModuleLabel;
    std::string                         _pdfFileName;
    double                              _rangeAroundMedian;
    std::vector<std::pair<int,int>>     _sectorTypePairs;
    std::map<std::pair<int,int>,TH1F*>  _histTimeDiffs; //between sector types

    struct Plot
    {
      int   _pad;
      int   _sectorType1, _sectorType2;
      TH1F* _h;
      Plot(int pad, int sectorType1, int sectorType2, std::map<std::pair<int,int>,TH1F*> &histTimeDiffs) :
           _pad(pad), _sectorType1(sectorType1), _sectorType2(sectorType2)
      {
        std::pair<int,int> histIndex(sectorType1,sectorType2);
        art::ServiceHandle<art::TFileService> tfs;
        _h = tfs->make<TH1F>(Form("TimeDiffs__sectorTypes_%i_%i",sectorType1,sectorType2),
                             Form("sectorTypes %i and %i;time difference [ns];counts",sectorType1,sectorType2),
                             300,-150,150);
        histTimeDiffs[histIndex] = _h;
      }
      void FindMean(TVirtualPad *c, std::map<std::pair<int,int>,float> &measuredTimeDiffs, double rangeAroundMedian)
      {
        c->cd(_pad);
        _h->Draw();
        if(_h->Integral(1,_h->GetNbinsX())<25) //TODO: use a better cutoff
        {
          std::cerr<<"Not enough entries in the histogram "<<_h->GetName()<<"."<<std::endl;
          return;
        }

        //calculate the mean around median
        //a gauss fit won't work for modules with only one readout side,
        //since all their times are calculated as if their hits happened at the center,
        //which leads to a box-like structure instead of a gaussian peak
        double median=0, prob=0.5;
        _h->GetQuantiles(1,&median,&prob);  //to get the median
        _h->GetXaxis()->SetRangeUser(median-rangeAroundMedian/2.0,median+rangeAroundMedian/2.0);  //restricts the range for which the mean gets calculated

        std::pair<int,int> histIndex(_sectorType1,_sectorType2);
        measuredTimeDiffs[histIndex]=_h->GetMean();

        _h->GetXaxis()->SetRange(); //unzoom the x-axis, so that it gets drawn correctly.
      }
    };
    struct PlotPage
    {
      std::string       _name;
      std::vector<Plot> _plots;
      PlotPage(const std::string &name) : _name(name) {}
    };
    std::vector<PlotPage> _plotPages;
  };

  CrvSectorTimeOffsets::CrvSectorTimeOffsets(const Parameters& conf) :
    art::EDAnalyzer{conf},
    _crvCoincidenceClusterModuleLabel(conf().crvCoincidenceClusterModuleLabel()),
    _pdfFileName(conf().pdfFileName()),
    _rangeAroundMedian(conf().rangeAroundMedian())
  {
    const auto sectorTypePairsTmp = conf().sectorTypePairs();
    for(size_t i=0; i<sectorTypePairsTmp.size(); ++i)
    {
      _sectorTypePairs.emplace_back(sectorTypePairsTmp.at(i).at(0),sectorTypePairsTmp.at(i).at(1));

      //prepare plots
      std::string pageName(Form("sector types %i %i",_sectorTypePairs.back().first,_sectorTypePairs.back().second));
      _plotPages.emplace_back(pageName);
      _plotPages.back()._plots.emplace_back(1,_sectorTypePairs.back().first,_sectorTypePairs.back().second,_histTimeDiffs);
    }
  }

  CrvSectorTimeOffsets::~CrvSectorTimeOffsets()
  {
  }

  void CrvSectorTimeOffsets::beginJob()
  {
  }

  void CrvSectorTimeOffsets::endJob()
  {
    std::map<std::pair<int,int>,float> measuredTimeDiffs;

    oldHandler = SetErrorHandler(QuietPrintHandler);  //suppress the messages caused by TCanvas::Print()
    TCanvas c0;
    c0.Print(Form("%s[", _pdfFileName.c_str()), "pdf");

    //Find all time differences
    for(size_t i=0; i<_plotPages.size(); ++i)
    {
      TCanvas *c = new TCanvas(_plotPages.at(i)._name.c_str(),_plotPages.at(i)._name.c_str(),800,800);
      TText *t = new TText(.1,.8,_plotPages.at(i)._name.c_str());
      gROOT->Add(c);
      gROOT->Add(t);
      c->Divide(1,2);

      c->cd(1);
      t->SetTextSize(0.08);
      t->Draw();

      c->cd(2);
      TVirtualPad *pad=gPad;
      pad->Divide(_plotPages.at(i)._plots.size(),1);

      for(size_t j=0; j<_plotPages.at(i)._plots.size(); ++j)
      {
        _plotPages.at(i)._plots.at(j).FindMean(pad, measuredTimeDiffs, _rangeAroundMedian);
      }

      c->Print(_pdfFileName.c_str(),"pdf");
    }

    c0.Print(Form("%s]", _pdfFileName.c_str()), "pdf");
    SetErrorHandler(oldHandler);

    std::cout<<"The time offsets between the following sector types combinations."<<std::endl;
    for(const auto &[sectorTypePair,timeDiff] : measuredTimeDiffs)
    {
      std::cout<<"Sector types "<<sectorTypePair.first<<"/"<<sectorTypePair.second<<": "<<timeDiff<<" ns"<<std::endl;
    }
    std::cout<<"Adjust the specialTimeOffsets variables in the timeOffset fcl for the second sector type of each line above."<<std::endl;
    std::cout<<"A positive number above means increasing the corresponding fcl value."<<std::endl;
    std::cout<<"Afterwards rerun the timeOffset fcl to get the final timeOffset calibration DB table."<<std::endl;
  } //endJob

  void CrvSectorTimeOffsets::analyze(const art::Event& event)
  {
    art::Handle<CrvCoincidenceClusterCollection> coincidences;
    if(!event.getByLabel(_crvCoincidenceClusterModuleLabel,"",coincidences)) return;

    int nCoincidences = coincidences->size();

    for(const auto& [histIndex, hist] : _histTimeDiffs)
    {
      int sectorType1=histIndex.first;
      int sectorType2=histIndex.second;
      for(int j1=0; j1<nCoincidences; ++j1)
      for(int j2=0; j2<nCoincidences; ++j2)
      {
        if(coincidences->at(j1).GetCrvSectorType()!=sectorType1) continue;
        if(coincidences->at(j2).GetCrvSectorType()!=sectorType2) continue;

//can't check this, because some modules have readouts only one side.
//TODO: check the geometry to check it at least for modules with two readouts
//        if(!coincidences->at(j1).HitPosAndTimeCalculated()) continue;
//        if(!coincidences->at(j2).HitPosAndTimeCalculated()) continue;

        float t1 = coincidences->at(j1).GetAvgHitTime();
        float t2 = coincidences->at(j2).GetAvgHitTime();

        hist->Fill(t1-t2);
      }
    }

  } // end analyze

} // end namespace mu2e

using mu2e::CrvSectorTimeOffsets;
DEFINE_ART_MODULE(CrvSectorTimeOffsets)
