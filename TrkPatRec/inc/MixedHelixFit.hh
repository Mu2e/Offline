#pragma once
#include <map>
#include "Offline/TrkPatRec/inc/JointHelixFit.hh"

namespace mu2e::jointHelix {
  struct MixedAssignment {
    std::array<std::vector<Hit>,2> owners;
    double cost = 0;
  };

  inline double mixedResidual(Hit const& h, Model const& m, Config const& cfg) {
    auto b = detail::basis(h,m.q,m.z0,0);
    if (cfg.propagateZ) b=detail::projectedBasis(h,b,b,m,0,false);
    return detail::residual(h,b,m);
  }

  // Each measured straw votes once. A noise or outlier pulse costs at most the
  // ordinary native outlier penalty; sharing one measurement cannot lower the score.
  inline MixedAssignment assignMixed(std::vector<Hit> const& hits,
                                     std::vector<std::vector<size_t>> const& straws,
                                     std::vector<double> const& left, std::vector<double> const& right,
                                     Config const& cfg, double supportCut) {
    MixedAssignment out;
    for (auto const& str : straws) {
      double score=cfg.nativeCap; size_t pulse=0,owner=0;
      for (auto i : str) {
        if (left[i]<score){score=left[i];pulse=i;owner=0;}
        if (right[i]<score){score=right[i];pulse=i;owner=1;}
      }
      out.cost += score;
      if (score<supportCut) out.owners[owner].push_back(hits[pulse]);
    }
    return out;
  }

  struct MixedFit {
    std::array<Model,2> models;
    MixedAssignment support;
  };

  inline std::optional<MixedFit> fitMixed(std::vector<Hit> const& hits,
                                          std::vector<Model> const& starts,
                                          Config const& cfg, std::array<size_t,5>& stats) {
    ++stats[0];
    if (starts.size()<2 || hits.size()<2*cfg.minInliers) return std::nullopt;
    std::map<uint64_t,std::vector<size_t>> index;
    for (size_t i=0; i<hits.size(); ++i) index[hits[i].strawId].push_back(i);
    std::vector<std::vector<size_t>> straws;
    for(auto& [id,group]:index) straws.push_back(std::move(group));
    if (straws.size()<2*cfg.minInliers) return std::nullopt;
    auto scores=[&](Model const& m) {
      std::vector<double> q; q.reserve(hits.size());
      for (auto const& h : hits) q.push_back(mixedResidual(h,m,cfg));
      return q;
    };
    std::vector<std::vector<double>> residuals;
    for(auto const& start:starts) residuals.push_back(scores(start));
    std::vector<MixedFit> shortlist;
    for(size_t i=0; i<starts.size(); ++i) {
      for(size_t j=i+1; j<starts.size(); ++j) {
        auto a=assignMixed(hits,straws,residuals[i],residuals[j],cfg,cfg.nativeCap);
        if(a.owners[0].size()<cfg.minInliers || a.owners[1].size()<cfg.minInliers) continue;
        if(shortlist.size()<cfg.perFrequency || a.cost<shortlist.back().support.cost){
          shortlist.push_back(MixedFit{{starts[i],starts[j]},std::move(a)});
          std::stable_sort(shortlist.begin(),shortlist.end(),[](auto const& x,auto const& y){return x.support.cost<y.support.cost;});
          if(shortlist.size()>cfg.perFrequency) shortlist.pop_back();
        }
      }
    }
    if (shortlist.empty()) return std::nullopt;
    ++stats[1];
    const double step=(cfg.qMax-cfg.qMin)/(cfg.frequenciesPerSign-1);
    std::optional<MixedFit> best;
    Seeder refitter(cfg);
    for(auto& proposal : shortlist) {
      // The first pass lets straws within the native fit's outlier cap pull
      // either trajectory. Output still requires the ordinary tighter inlier cut.
      for(size_t k=0; k<cfg.refineLevels; ++k) {
        auto models=proposal.models;
        for(size_t j=0;j<2;++j)
          models[j]=refitter.refitOwned(models[j],proposal.support.owners[j],cfg.trustStepFraction*step);
        if (!detail::physical(models[0],cfg) || !detail::physical(models[1],cfg)) break;
        auto a=assignMixed(hits,straws,scores(models[0]),scores(models[1]),cfg,cfg.nativeCap);
        if(a.owners[0].size()<cfg.minInliers || a.owners[1].size()<cfg.minInliers ||
           !(a.cost<proposal.support.cost)) break;
        ++stats[2];
        proposal=MixedFit{models,std::move(a)};
      }
      auto a=assignMixed(hits,straws,scores(proposal.models[0]),scores(proposal.models[1]),cfg,cfg.inlierQ);
      if(a.owners[0].size()>=cfg.minInliers && a.owners[1].size()>=cfg.minInliers &&
         (!best || a.cost<best->support.cost)) best=MixedFit{proposal.models,std::move(a)};
    }
    if(best) ++stats[3];
    return best;
  }
}
