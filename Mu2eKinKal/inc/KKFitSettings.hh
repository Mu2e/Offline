#ifndef Mu2eKinKal_KKFitSettings_hh
#define Mu2eKinKal_KKFitSettings_hh
//
// Structs for configuring the Mu2e KinKal fit
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/OptionalAtom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/OptionalSequence.h"
#include "fhiclcpp/types/Tuple.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/OptionalTable.h"
#include "KinKal/Fit/Config.hh"
#include "canvas/Utilities/InputTag.h"
#include "KinKal/Fit/MetaIterConfig.hh"
#include "Offline/DataProducts/inc/PDGCode.hh"
// updaters
#include "Offline/Mu2eKinKal/inc/CADSHU.hh"
#include "Offline/Mu2eKinKal/inc/DriftANNSHU.hh"
#include "Offline/Mu2eKinKal/inc/BkgANNSHU.hh"
#include "Offline/Mu2eKinKal/inc/Chi2SHU.hh"
#include "Offline/Mu2eKinKal/inc/PanelDiagSHU.hh"
#include "Offline/Mu2eKinKal/inc/StrawXingUpdater.hh"
#include "Offline/Mu2eKinKal/inc/StrawMaterialConfig.hh"
namespace mu2e {
  namespace Mu2eKinKal{
    using fhicl::Name;
    using fhicl::Comment;
    // struct for defining the KinKal Config object and updaters
    struct KinKalConfig {
      fhicl::Atom<int> printLevel { Name("PrintLevel"), Comment("Diagnostic printout Level") };
      fhicl::Atom<int> minndof { Name("MinNDOF"), Comment("Minimum number of Degrees of Freedom to conitnue fitting") };
      fhicl::Atom<int> maxniter { Name("MaxNIter"), Comment("Maximum number of algebraic iteration steps in each fit meta-iteration") };
      fhicl::Atom<float> dwt { Name("Deweight"), Comment("Deweighting factor when initializing the track end parameters") };
      fhicl::Atom<float> convdchisq { Name("ConvergenceDeltaChisq"), Comment("Maximum Chisq/DOF change between iterations to define convergence") };
      fhicl::Atom<float> divdchisq { Name("DivergenceDeltaChisq"), Comment("Minimum Chisq/DOF change between iterations to define divergence") };
      fhicl::Atom<float> dparams { Name("DivergenceDeltaParams"), Comment("Parameter difference chisquared to define divergence threshold") };
      fhicl::Atom<float> dgap { Name("DivergenceGap"), Comment("Average trajectory gap to define divergence (mm)") };
      fhicl::Atom<bool> bfieldCorr { Name("BFieldCorrection"), Comment("Apply correction for BField inhomogeneity") };
      fhicl::Atom<bool> ends { Name("ProcessEnds"), Comment("Process purely passive sites at the time range ends") };
      fhicl::Atom<float> btol { Name("BCorrTolerance"), Comment("Tolerance on BField correction momentum fractional accuracy (dimensionless)") };
      fhicl::Atom<double> minDomainTimeStep { Name("MinDomainTimeStep"), Comment("Minimum BField domain time step (ns); 0 leaves it unbounded"), 0.0 };
      fhicl::OptionalAtom<double> domainMargin { Name("DomainMargin"), Comment("Maximum time a BField domain may extend beyond the active range (ns, >= 0); absent leaves domains unconfined") };
      // Updater settings
      using MetaIterationSettings = fhicl::Sequence<fhicl::Tuple<float,std::string>>;
      MetaIterationSettings miConfig { Name("MetaIterationSettings"), Comment("Temperature (dimensionless), StrawHitUpdater algorithms and StrawMaterialUpdater, separated by ':'") };
      fhicl::OptionalSequence<std::string> hitRefPiece { Name("HitReferencePiece"), Comment("Per meta-iteration reference piece strategy for hits, DOCA or TOCA; one entry per MetaIterationSettings entry, absent = all DOCA") };
      fhicl::OptionalSequence<std::string> xingRefPiece { Name("XingReferencePiece"), Comment("Per meta-iteration reference piece strategy for material crossings, DOCA or TOCA; one entry per MetaIterationSettings entry, absent = all DOCA") };
      using CADSHUSettings = fhicl::OptionalSequence<fhicl::Tuple<float,float,float,float,std::string,std::string,std::string,int>>;
      CADSHUSettings cadshuConfig{ Name("CADSHUSettings"), Comment(CADSHU::configDescription()) };
      using DriftANNSHUSettings = fhicl::OptionalSequence<fhicl::Tuple<std::string,float,std::string,float,float,std::string,std::string,int>>;
      DriftANNSHUSettings annshuConfig{ Name("DriftANNSHUSettings"), Comment(DriftANNSHU::configDescription()) };
      using BkgANNSHUSettings = fhicl::OptionalSequence<fhicl::Tuple<std::string,float,std::string,int>>;
      BkgANNSHUSettings bkgshuConfig{ Name("BkgANNSHUSettings"), Comment(BkgANNSHU::configDescription()) };
      using Chi2SHUSettings = fhicl::OptionalSequence<fhicl::Tuple<unsigned,float,float,float,std::string,std::string,std::string,std::string,int>>;
      Chi2SHUSettings combishuConfig{ Name("Chi2SHUSettings"), Comment(Chi2SHU::configDescription()) };
      using PanelDiagSHUSettings = fhicl::OptionalSequence<fhicl::Tuple<fhicl::Sequence<fhicl::Tuple<std::string,std::string>>,int>>;
      PanelDiagSHUSettings paneldiagshuConfig{ Name("PanelDiagSHUSettings"), Comment(PanelDiagSHU::configDescription()) };
      using StrawXingUpdaterSettings = fhicl::Sequence<fhicl::Tuple<float,float,bool,int>>;
      StrawXingUpdaterSettings sxuConfig{ Name("StrawXingUpdaterSettings"), Comment(StrawXingUpdater::configDescription()) };
      using StrawMaterialUpdaterSettings = fhicl::OptionalSequence<fhicl::Tuple<float,float,unsigned,int>>;
      StrawMaterialUpdaterSettings smuConfig{ Name("StrawMaterialUpdaterSettings"), Comment("Track-level straw material corrections, one entry per 'StrawMaterialUpdater' in MetaIterationSettings: " + StrawMaterialConfig::configDescription()) };
    };
    // function to convert fhicl configuration to KinKal Config object
    KinKal::Config makeConfig(KinKalConfig const& fconfig);

    // struct for final fit configuration. This just changes convergence parameters
    struct KKFinalConfig {
      fhicl::Atom<int> maxniter { Name("MaxNIter"), Comment("Maximum number of algebraic iteration steps in each fit meta-iteration") };
      fhicl::Atom<float> convdchisq { Name("ConvergenceDeltaChisq"), Comment("Maximum Chisq/DOF change between iterations to define convergence") };
    };

    // struct for configuring KKFit object
    struct KKFitConfig {
      fhicl::Atom<int> printLevel { Name("PrintLevel"), Comment("Diagnostic printout Level") };
      fhicl::Atom<float> tpocaPrec { Name("TPOCAPrecision"), Comment("TPOCA calculation precision (ns)") };
      fhicl::Atom<bool> matCorr { Name("MaterialCorrection"), Comment("Correct the fit fo material effects") };
      fhicl::Atom<bool> addHits { Name("AddHits"), Comment("Add hits to the fit") };
      fhicl::Atom<bool> addMaterial { Name("AddMaterial"), Comment("Add materials to the fit") };
      fhicl::Atom<bool> useCaloCluster { Name("UseCaloCluster"), Comment("Use CaloCluster in the fit") };
      fhicl::Atom<bool> addCaloMaterial { Name("AddCaloMaterial"), Comment("Add the calorimeter front panel material crossed within the fit range"), false };
      fhicl::Atom<unsigned> minNStrawHits { Name("MinNStrawHits"), Comment("Minimum number of straw hits to attempt a fit") };
      fhicl::Atom<size_t> strawHitClusterDeltaStraw { Name("StrawHitClusterDeltaStraw"), Comment("Maximum straw index difference between StrawHits in StrawHitClusters") };
      fhicl::Atom<float> strawHitClusterDeltaT { Name("StrawHitClusterDeltaT"), Comment("Maximum time difference between StrawHits in StrawHitClusters") };
      fhicl::Atom<std::string> strawHitClusterLevel { Name("StrawHitClusterLevel"), Comment("Level for selecting StrawHitClusters (see StrawIdMask for details") };
      fhicl::Atom<float> caloDt{ Name("CaloTrackerTimeOffset"), Comment("Time offset of CaloCluster WRT KKTrack extrapolated to the average shower position (ns)") }; // this is an algorithmic constant
      fhicl::Atom<float> caloPosRes{ Name("CaloPositionResolution"), Comment("Transverse resolution of CaloCluster position (mm)") }; // this should come from the CaloCluster FIXME!
      fhicl::Atom<float> caloTimeRes{ Name("CaloTimeResolution"), Comment("Effective resolution of CaloCluster time (ns)") }; // this should come from the CaloCluster FIXME!
      fhicl::Atom<float> caloPropSpeed{ Name("CaloPropagationSpeed"), Comment("Axial speed of light in a crystal (mm/ns)") }; // see doc 25320.  this should come from the CaloCluster FIXME!
      fhicl::Atom<float> minCaloEnergy{ Name("MinCaloClusterEnergy"), Comment("Minimum CaloCluster energy to use as a KKCaloHit (MeV)") };
      fhicl::Atom<float> maxCaloDt{ Name("MaxCaloClusterDt"), Comment("Maximum CaloCluster time - track extrapolation time (ns)") };
      fhicl::Atom<float> maxCaloDoca { Name("MaxCaloClusterDOCA"), Comment("Max DOCA to add a CaloCluster (mm)") };
      fhicl::Sequence<std::string> addHitSelect { Name("AddHitSelect"), Comment("Flags required to be present to add a hit") };
      fhicl::Sequence<std::string> addHitReject { Name("AddHitReject"), Comment("Flags required not to be present to add a hit") };
      fhicl::Atom<float> maxStrawHitDOCA { Name("MaxStrawHitDOCA"), Comment("Max DOCA to add a hit (mm)") };
      fhicl::Atom<float> maxStrawHitDt { Name("MaxStrawHitDt"), Comment("Max Detla time to add a hit (ns)") };
      fhicl::Atom<float> maxSeedStrawHitDt { Name("MaxSeedStrawHitDt"), Comment("Max |seed particle TOCA - hit time| for a straw hit to enter the initial fit (ns); 0 keeps every hit"), 0.0 };
      fhicl::Atom<int> maxDStraw { Name("MaxDStraw"), Comment("Maximum (integer) straw separation when adding straw hits") };
      fhicl::Atom<bool> skipStrawCheck { Name("SkipStrawCheck"), Comment("Skip rho and panel longitudinal checks when adding straws") };
      fhicl::Atom<float> addStrawMinDz { Name("AddStrawMinDz"), Comment("For tracks more vertical than this add all straws") };
      fhicl::Atom<int> strawNBuffer { Name("StrawNBuffer"), Comment("Project track N straws to calculate v span when adding straws") };
      fhicl::Atom<float> maxStrawDOCA { Name("MaxStrawDOCA"), Comment("Max DOCA to add straw material (mm)") };
      fhicl::Atom<float> maxStrawDOCAConsistency { Name("MaxStrawDOCAConsistency"), Comment("Max DOCA chi-consistency to add straw material") };
      fhicl::Atom<float> maxStrawUposBuff { Name("MaxStrawUposBuffer"), Comment("Max Upos beyond strawlength to add straw material (mm)") };
      fhicl::Atom<bool> saveHitCalib { Name("SaveHitCalibInfo"), Comment("Save hit calib info in KalSeed") };
      // extension and sampling
      fhicl::Atom<std::string> saveTraj { Name("SaveTrajectory"), Comment("How to save the trajectory in the KalSeed: None, Full, Detector, or T0 (1 segment containing t0)") };
      fhicl::Atom<bool> saveDomains { Name("SaveDomains"), Comment("Save the Bfield domain walls in the KalSeed: this will follow the range specified by SaveTrajectory") };
      fhicl::Sequence<std::string> sampleSurfaces { Name("SampleSurfaces"), Comment("Sample the final fit at these surfaces") };
      fhicl::Atom<float> interTol { Name("IntersectionTolerance"), Comment("Tolerance for surface intersections (mm)") };
      fhicl::Atom<bool> sampleInRange { Name("SampleInRange"), Comment("Require sample times to be inside the fit trajectory time range") };
      fhicl::Atom<bool> sampleInBounds { Name("SampleInBounds"), Comment("Require sample intersection point be inside surface bounds (within tolerance)") };
      fhicl::Atom<bool> saveMatXings { Name("SaveMaterialXings"), Comment("Save generic passive material Xings (filled during extrapolation) in the KalSeed intersections"), false };
    };
    // struct for configuring a KinKal fit module
    struct KKModuleConfig {
      fhicl::Atom<int> fitParticle {  Name("FitParticle"), Comment("Particle type to fit: e-, e+, mu-, ...")};
      fhicl::Atom<art::InputTag>     comboHitCollection     {Name("ComboHitCollection"),     Comment("Single Straw ComboHit collection ") };
      fhicl::Atom<art::InputTag>     caloClusterCollection     {Name("CaloClusterCollection"),     Comment("CaloCluster collection ") };
      fhicl::Sequence<std::string> seedFlags { Name("SeedFlags"), Comment("Flags required to be present to convert a seed to a KinKal track") };
      fhicl::Atom<int> printLevel { Name("PrintLevel"), Comment("Diagnostic printout Level"), 0 };
      fhicl::Sequence<float> seederrors { Name("SeedErrors"), Comment("Initial value of seed parameter errors (rms, various units)") };
      fhicl::Atom<bool> saveAll { Name("SaveAllFits"), Comment("Save all fits, whether they suceed or not"),false };
    };
  // Extrapolation configuration
    struct KKExtrapConfig {
      fhicl::Atom<int> Debug { Name("Debug"), Comment("Debug level"), 0 };
      fhicl::Atom<float> btol { Name("BCorrTolerance"), Comment("Tolerance on BField correction momentum fractional accuracy (dimensionless)") };
      fhicl::Atom<float> interTol { Name("IntersectionTolerance"), Comment("Tolerance for surface intersections (mm)") };
      fhicl::Atom<float> MaxDt { Name("MaxDt"), Comment("Maximum time to extrapolate a fit (ns)") };
      fhicl::Atom<float> MaxDtStep { Name("MaxDtStep"), Comment("Maximum time step when extrapolating a fit (ns)") };
      fhicl::Atom<float> MinV { Name("MinV"), Comment("Minimum velocity perp to the surface extrapolate a straight track fit") };
      fhicl::Atom<bool> BackToTracker { Name("BackToTracker"), Comment("Extrapolate reflecting tracks back to the tracker") };
      fhicl::Atom<bool> ToTrackerPerimeter { Name("ToTrackerPerimeter"), Comment("Extrapolate tracks to the tracker perimeter (z-ends and outer wall)") };
      fhicl::Atom<bool> Upstream { Name("Upstream"), Comment("Extrapolate tracks upstream") };
      fhicl::Atom<bool> ToOPA { Name("ToOPA"), Comment("Test tracks for intersection with the OPA") };
      fhicl::Atom<bool> ToCRV { Name("ToCRV"), Comment("Extrapolate tracks to the CRV modules") };
      fhicl::Atom<bool> ToTrackerSupport { Name("ToTrackerSupport"), Comment("Add the passive tracker support (rings, plates, electronics, beams) between the straws and the tracker outer surface as material when extrapolating, in both directions"), false };
      fhicl::Atom<bool> ToCaloD0 { Name("ToCaloD0"), Comment("Extrapolate tracks to the calorimeter disk0 surfaces") };
      fhicl::Atom<bool> ToCaloD1 { Name("ToCaloD1"), Comment("Extrapolate tracks to the calorimeter disk1 surfaces") };
      fhicl::Atom<bool> ToCaloMaterial { Name("ToCaloMaterial"), Comment("Add material effects from the calorimeter front panels when extrapolating to the calorimeter disks"), false };
      fhicl::Atom<float> NearMissFraction { Name("NearMissFraction"), Comment("Record out-of-bounds material crossings (as inactive material) when at least this fraction of the projected position covariance is in bounds; 0 to disable"), 0.0 };
      fhicl::Atom<float> CRVNearMissFraction { Name("CRVNearMissFraction"), Comment("NearMissFraction for the CRV sectors"), 0.0 };
      fhicl::Atom<float> STCovMinCos { Name("STCovMinCos"), Comment("Minimum |cos| between an ST foil normal and the track direction to project the position covariance onto the foil (near misses and the in-bounds fraction); steeper crossings are recorded only in bounds, without that projection"), 0.0 };
      fhicl::Atom<bool> LocalReference { Name("LocalReference"), Comment("In the upstream extrapolation, define the t0 and phi0 parameters of each extrapolated LoopHelix piece at that piece's own z instead of z=0. This avoids ill-conditioned covariances far from z=0 and near magnetic-mirror reflections. The fit and the downstream extrapolation always use z=0. Ignored for other trajectory types"), false };
    };
  }
}
#endif
