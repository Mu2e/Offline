// FamilySplitSummary: per-SubRun counts of a cosmic stage-2 job made with Geant4 secondary splitting, written by
// FamilySplitCounter before the stage-2 event selection: nEvents events, nKept kept by the muon-decay rule, and
// sumWeights, the sum of the weights of their forced families. FamilySplitSource weights its stripped events with
// 1 - sumWeights / nKept. It also records the counter's muon-decay rule (FamilySplitRules), which the source checks.
#ifndef MCDataProducts_inc_FamilySplitSummary_hh
#define MCDataProducts_inc_FamilySplitSummary_hh

namespace mu2e {

  class FamilySplitSummary {
  public:
    FamilySplitSummary() = default;
    FamilySplitSummary(unsigned long nEvents, unsigned long nKept, double sumWeights)
      : nEvents_(nEvents), nKept_(nKept), sumWeights_(sumWeights) {}
    FamilySplitSummary(double muonDecayWindow, bool forcedDecayStream)   // no counts yet
      : muonDecayWindow_(muonDecayWindow), forcedDecayStream_(forcedDecayStream) {}

    unsigned long nEvents() const { return nEvents_; }
    unsigned long nKept() const { return nKept_; }
    double sumWeights() const { return sumWeights_; }
    double muonDecayWindow() const { return muonDecayWindow_; }
    bool forcedDecayStream() const { return forcedDecayStream_; }

    // adds the counts (art calls this when it combines the same SubRun from several fragments)
    void aggregate(FamilySplitSummary const& other) {
      nEvents_ += other.nEvents_;
      nKept_ += other.nKept_;
      sumWeights_ += other.sumWeights_;
    }

  private:
    unsigned long nEvents_ = 0;
    unsigned long nKept_ = 0;
    double sumWeights_ = 0.;
    double muonDecayWindow_ = 0.;
    bool forcedDecayStream_ = false;
  };

} // namespace mu2e

#endif /* MCDataProducts_inc_FamilySplitSummary_hh */
