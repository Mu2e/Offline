#ifndef TrkPatRec_JointHelixFit_hh
#define TrkPatRec_JointHelixFit_hh

#include <algorithm>

// The coarse winding search scores the same sampled straws for many trial helices.
// On x86-64, AVX2 can evaluate four straw residuals at once. This guard tests the
// compiler target; vectorAvailable() checks the worker CPU before using AVX2.
#if defined(__x86_64__)
#include <immintrin.h>
#endif

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mu2e {

  namespace jointHelix {

    constexpr double pi = 3.141592653589793238462643383279502884;
    constexpr double defaultMergePhase = pi / 2.; // rad across the fitted z span
    constexpr double defaultMinPitch = 140.;      // mm/rad
    constexpr double defaultMaxPitch = 300.;      // mm/rad
    // At fixed q = d(phi)/dz, x and y are linear in the circle center and two
    // sinusoid coefficients. Solve for these four parameters before varying q.
    // Positions are in mm and q is in rad/mm.
    constexpr double relativePivotTolerance = 1e-11;
    constexpr double phaseConvergence = 1e-7;    // rad across the fitted z span
    constexpr double positionConvergence = 1e-3; // mm
    constexpr double minimumWindingStep = 1e-7;  // rad/mm
    constexpr double minimumZScale = 100.;       // mm, for conditioning the joint normal matrix

    // One measured position in tracker coordinates, with its Cartesian error covariance.
    // The finder builds these from ComboHits and optionally supplies one calorimeter point.
    struct Hit {
      // For a tracker hit, id is the input collection index used to recover the pulse.
      std::uint64_t id = 0;

      // x, y, z are in mm. cxx, cyy and zVar are the x, y and z variances (mm^2);

      // cxy, cxz and cyz are the covariances between coordinates (also mm^2).
      double x = 0, y = 0, z = 0, cxx = 1, cxy = 0, cyy = 1, zVar = 0;
      double cxz = 0, cyz = 0;

      // Physical straw identifier. Several pulses on one straw count once when scoring.
      std::uint64_t strawId = std::numeric_limits<std::uint64_t>::max();
    };

    // Momentum in MeV/c for unit charge, radius in mm and magnetic field in tesla.
    constexpr double momentumPerMmTesla = .299792458;

    // The trigger reports geometric momentum using its historical nominal-field convention.
    constexpr double nominalMomentumPerMm = .3;

    // Search settings. JointHelixFinder supplies the configured values and field-dependent
    // momentum conversion. See TrkPatRec/fcl/jointHelixSeed.fcl for the Run 1A settings.
    struct Config {
      // Transverse momentum bounds (MeV/c) and minimum straw-hit extent along z (mm).
      double minPt = 20;
      double maxPt = 140;
      double minClusterSpan = 100;

      // Initial proposals may lie outside the final radius bounds by these factors.
      // looseCenterScale limits the distance of the circle center from the tracker axis.
      double looseMinRadiusScale = .3;
      double looseMaxRadiusScale = 1.5;
      // Each bit enables one winding trial. The fixed-grid finder starts with every trial enabled.
      unsigned trialMask = ~0u;
      double looseCenterScale = 3;

      // Two trial helices can represent one solution if their transverse separation
      // (mm RMS) and accumulated phase difference (rad) are small enough.
      double mergeDistance = 10;
      double mergePhase = defaultMergePhase;

      // Shrink the winding grid by refineStepDivisor at each level. coarseSigmaDivisor
      // converts the grid spacing into transverse smearing; trustStepFraction limits a fit step.
      double refineStepDivisor = 4;
      double coarseSigmaDivisor = 4;
      double trustStepFraction = .75;

      // Search bounds for alternate |dphi/dz| (rad/mm). aliasSigma is the initial
      // transverse smearing (mm). Offset and step fractions are relative to the trial rate.
      double aliasQMin = .00075;
      double aliasQMax = .025;
      double aliasSigma = 15;
      double aliasOffsetFraction = .04;
      double aliasCoarseStep = .06;
      double aliasNativeStep = .025;
      unsigned aliasCoarseIterations = 3;
      unsigned aliasNativeIterations = 4;

      // Use the fast probe score when each sampled straw has a single pulse.
      // skipImpossibleSupport permits an early exit when too few distinct straws remain.
      bool singletonProbeFast = false;
      bool skipImpossibleSupport = false;

      // Main search bounds in |dphi/dz| (rad/mm) and circle radius (mm).
      // bfieldConversion converts a geometric momentum in mm to MeV/c at the event field.
      double qMin = .003, qMax = .008, minRadius = minPt / momentumPerMmTesla,
             maxRadius = maxPt / momentumPerMmTesla;
      double minMomentum = 30, maxMomentum = 400, bfieldConversion = momentumPerMmTesla;

      // Trial rates per winding sign, maximum sampled pulses, and numbers of tracker
      // quadruplets and tracker pairs with a calorimeter point used to propose circles.
      std::size_t frequenciesPerSign = 32, maxHits = 128, quadSubsets = 16, caloPairSubsets = 20;

      // First score up to probeHits straws. Keep perFrequency proposals per rate
      // and up to modeBank distinct solutions across rates. refineLevels counts grid
      // refinements; irlsIterations limits reweighted fit steps at each coarse level.
      std::size_t probeHits = 20, perFrequency = 2, modeBank = 8, refineLevels = 3,
                  irlsIterations = 3;

      // Minimum compatible straws, maximum refinement steps at measured hit errors,
      // and maximum trial step lengths per fit step.
      std::size_t minInliers = 8, nativeIterations = 4, maxLineSearch = 3;

      // Upper limits on a single score contribution at coarse and final resolution.
      // inlierQ is a cut on a hit's squared residual in error units (dimensionless).
      double coarseCap = 9, nativeCap = 25, inlierQ = 9;

      // Project z uncertainty into the transverse residual. targetFrequencyBank separates
      // competing winding rates; targetKinematicBank also uses momentum and impact parameter.
      // auditInBandAliases includes alternate rates inside the target pitch range.
      bool propagateZ = true;
      bool targetFrequencyBank = true;
      bool targetKinematicBank = false;
      bool auditInBandAliases = false;

      // Minimum momentum by winding sign (MeV/c) and signed impact parameter bounds (mm).
      double targetMinPositiveMomentum = 70, targetMinNegativeMomentum = 65, targetD0Min = -150,
             targetD0Max = 300;

      // Target |dphi/dz| bounds from inverse pitch (rad/mm), and the maximum number
      // of distinct competing solutions retained.
      double eligibleQMin = 1. / defaultMaxPitch, eligibleQMax = 1. / defaultMinPitch;
      std::size_t challengerBank = 2;

      // Refit leading modes at q times each aliasFactor. aliasMinMomentum (MeV/c)
      // and aliasCheckModes limit which modes are tested. A veto requires a sufficient
      // score improvement and shared fraction of the original mode's inlier pulse IDs.
      bool aliasCheck = true;
      std::vector<double> aliasFactors{2., .5, -2., -.5};
      double aliasMinMomentum = 0;
      std::size_t aliasCheckModes = 3;
      double aliasMinDeltaCost = 9, aliasMinSharedFraction = .5;

      // Initial state for reproducible selection of small hit subsets.
      std::uint64_t randomSeed = 0x1537aabb9ULL;
    };

    // One candidate helix. At the reference plane z0 (midpoint of the sampled z range),
    // the offset from the circle center is (a, -b). Winding rotates this offset as z changes.
    struct Model {
      // cx, cy are the transverse center (mm); a and b are offsets (mm).
      // q is signed dphi/dz (rad/mm), the inverse of RobustHelix::lambda(); z0 is in mm.
      double cx = 0, cy = 0, a = 0, b = 0, q = 0, z0 = 0;

      // Ranking score (smaller is better). At measured resolution, nativeTrackerCost
      // and nativeCaloCost give the straw and calorimeter contributions.
      double cost = std::numeric_limits<double>::infinity(), nativeTrackerCost = 0,
             nativeCaloCost = 0;

      // Number of compatible straws. inlierIds records their selected pulse indices
      // when checking for shared measurements between winding hypotheses.
      std::size_t inliers = 0;
      std::vector<std::uint64_t> inlierIds;

      // Cached (x,y) in mm at the low, middle and high z planes for comparing candidates.
      std::array<double, 6> signature{};
      bool signatureValid = false;

      // Set when a competing winding satisfies the veto. The diagnostics record the
      // best qualifying score improvement, its q, and the fraction of source inliers shared.
      bool aliasDominated = false;
      double aliasDeltaCost = 0, aliasBestQ = 0, aliasSharedFraction = 0;

      double radius() const { return std::hypot(a, b); }

      std::array<double, 2> position(double z) const {
        const double c = std::cos(q * (z - z0)), s = std::sin(q * (z - z0));
        return {cx + a * c + b * s, cy + a * s - b * c};
      }
    };

    // Results for one search. modes are the ranked proposals for output; challengers
    // are alternative solutions kept for comparison. usedInputIds identifies the sampled
    // pulses. zSpan is their longitudinal extent (mm); inputTruncated records subsampling.
    // physicalStraws counts distinct straws and duplicatePulses counts extra pulses on them.
    struct Result {
      bool skippedImpossibleSupport = false;
      std::vector<Model> modes, challengers;
      std::vector<std::uint64_t> usedInputIds;
      double zSpan = 0;
      bool inputTruncated = false;
      std::size_t physicalStraws = 0, duplicatePulses = 0;
    };

    namespace detail {

      using Normal = std::array<double, 14>; // ten symmetric matrix entries, four RHS entries

      // Per-hit quantities at a trial winding rate: c and s are cos and sin of
      // q*(z-z0); wxx, wxy and wyy are inverse transverse covariance entries (1/mm^2).
      // logDetRatio corrects the score for projecting the z error. normal holds this
      // hit's contribution to the four-parameter weighted fit.
      struct Basis {
        double c = 0, s = 0, wxx = 0, wxy = 0, wyy = 0, logDetRatio = 0;
        Normal normal{};
      };

      inline std::size_t index(std::size_t i, std::size_t j) {
        if (i > j)
          std::swap(i, j);
        return i * 4 - i * (i - 1) / 2 + (j - i);
      }

      inline bool inverse(const Hit& h, double sigma2, double& xx, double& xy, double& yy) {
        const double a = h.cxx + sigma2, b = h.cxy, d = h.cyy + sigma2, det = a * d - b * b;
        if (!(a > 0 && d > 0 && det > 0) || !std::isfinite(det))
          return false;
        xx = d / det;
        xy = -b / det;
        yy = a / det;
        return true;
      }

      inline void assemble(const Hit& h, Basis& b) {
        const std::array<double, 4> hx{1, 0, b.c, b.s}, hy{0, 1, b.s, -b.c};
        for (std::size_t i = 0; i < 4; ++i) {
          b.normal[10 + i] =
              hx[i] * (b.wxx * h.x + b.wxy * h.y) + hy[i] * (b.wxy * h.x + b.wyy * h.y);
          for (std::size_t j = i; j < 4; ++j)
            b.normal[index(i, j)] = b.wxx * hx[i] * hx[j] +
                                    b.wxy * (hx[i] * hy[j] + hy[i] * hx[j]) + b.wyy * hy[i] * hy[j];
        }
      }

      inline Basis basis(const Hit& h, double q, double z0, double sigma2) {
        Basis b;
        b.c = std::cos(q * (h.z - z0));
        b.s = std::sin(q * (h.z - z0));
        if (!inverse(h, sigma2, b.wxx, b.wxy, b.wyy))
          return b;
        assemble(h, b);
        return b;
      }

      // A shift in measured z moves the predicted (x,y) along the helix tangent.
      // Project that uncertainty into the transverse residual. The log determinant
      // term in the score accounts for the width of this projected error ellipse.
      inline Basis projectedBasis(const Hit& h, const Basis& design, const Basis& tangent,
                                  const Model& m, double sigma2, bool buildNormal) {
        Basis b = design;
        const double tx = m.q * (-m.a * tangent.s + m.b * tangent.c);
        const double ty = m.q * (m.a * tangent.c + m.b * tangent.s);
        Hit effective = h;
        effective.cxx = h.cxx + tx * tx * h.zVar - 2 * tx * h.cxz;
        effective.cxy = h.cxy + tx * ty * h.zVar - tx * h.cyz - ty * h.cxz;
        effective.cyy = h.cyy + ty * ty * h.zVar - 2 * ty * h.cyz;
        if (!inverse(effective, sigma2, b.wxx, b.wxy, b.wyy)) {
          b.wxx = b.wyy = b.wxy = 0;
          b.logDetRatio = std::numeric_limits<double>::infinity();
          return b;
        }

        const double det = effective.cxx * effective.cyy - effective.cxy * effective.cxy;
        const double base = h.cxx * h.cyy - h.cxy * h.cxy;
        b.logDetRatio = std::log(det / base);
        if (buildNormal)
          assemble(h, b);
        return b;
      }

      inline void add(Normal& n, const Basis& b, double weight = 1) {
        for (std::size_t i = 0; i < 14; ++i)
          n[i] += weight * b.normal[i];
      }

      inline bool solve(Normal n, Model& m) {
        double a[4][5]{};
        double scale = 0;
        for (std::size_t i = 0; i < 4; ++i) {
          for (std::size_t j = 0; j < 4; ++j)
            a[i][j] = n[index(i, j)];
          a[i][4] = n[10 + i];
          scale = std::max(scale, std::abs(a[i][i]));
        }

        if (!(scale > 0) || !std::isfinite(scale)) {
          return false;
        }

        for (std::size_t j = 0; j < 4; ++j) {
          std::size_t p = j;
          for (std::size_t k = j + 1; k < 4; ++k)
            if (std::abs(a[k][j]) > std::abs(a[p][j]))
              p = k;
          if (!(std::abs(a[p][j]) > relativePivotTolerance * scale)) {
            return false;
          }
          if (p != j)
            for (std::size_t k = j; k < 5; ++k)
              std::swap(a[p][k], a[j][k]);
          const double pivot = a[j][j];
          for (std::size_t k = j; k < 5; ++k)
            a[j][k] /= pivot;
          for (std::size_t i = 0; i < 4; ++i)
            if (i != j) {
              const double t = a[i][j];
              for (std::size_t k = j; k < 5; ++k)
                a[i][k] -= t * a[j][k];
            }
        }

        for (std::size_t j = 0; j < 4; ++j)
          if (!std::isfinite(a[j][4])) {
            return false;
          }
        m.cx = a[0][4];
        m.cy = a[1][4];
        m.a = a[2][4];
        m.b = a[3][4];
        return true;
      }

      inline double residual(const Hit& h, const Basis& b, const Model& m) {
        if (!(b.wxx > 0 && b.wyy > 0))
          return std::numeric_limits<double>::infinity();
        const double dx = m.cx + m.a * b.c + m.b * b.s - h.x,
                     dy = m.cy + m.a * b.s - m.b * b.c - h.y;
        const double q = b.wxx * dx * dx + 2 * b.wxy * dx * dy + b.wyy * dy * dy;
        return std::isfinite(q) ? std::max(0., q) : std::numeric_limits<double>::infinity();
      }

      inline std::uint64_t next(std::uint64_t& state) {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        return state * 2685821657736338717ULL;
      }

      inline bool loosePhysical(const Model& m, const Config& c) {
        return std::isfinite(m.radius()) && m.radius() > c.looseMinRadiusScale * c.minRadius &&
               m.radius() < c.looseMaxRadiusScale * c.maxRadius &&
               std::hypot(m.cx, m.cy) < c.looseCenterScale * c.maxRadius;
      }

      inline bool physical(const Model& m, const Config& c) {
        const double r = m.radius(), p = c.bfieldConversion * std::sqrt(r * r + 1 / (m.q * m.q));
        return r >= c.minRadius && r <= c.maxRadius && p >= c.minMomentum && p <= c.maxMomentum;
      }

      // Two seeds of the same winding sign can agree at the middle of the cluster
      // and separate at its ends. Compare their accumulated phase and their RMS
      // transverse separation at the first, middle and last z of the fitted span.
      inline bool equivalent(const Model& a, const Model& b, double span, double tolerance,
                             double maxPhase = defaultMergePhase) {
        if (a.q * b.q < 0)
          return false;
        if (std::abs(a.q - b.q) * span > maxPhase)
          return false;
        double dist = 0;
        if (a.signatureValid && b.signatureValid) {
          for (std::size_t i = 0; i < 6; ++i)
            dist += (a.signature[i] - b.signature[i]) * (a.signature[i] - b.signature[i]);
        } else
          for (double offset : {-.5, 0., .5}) {
            const auto x = a.position(a.z0 + span * offset), y = b.position(a.z0 + span * offset);
            dist += (x[0] - y[0]) * (x[0] - y[0]) + (x[1] - y[1]) * (x[1] - y[1]);
          }
        return dist < 3 * tolerance * tolerance;
      }

      inline void bankInsert(std::vector<Model>& bank, const Model& m, std::size_t capacity,
                             double span, double tolerance, double maxPhase = defaultMergePhase) {
        Model candidate = m;
        for (std::size_t j = 0; j < 3; ++j) {
          const auto p = m.position(m.z0 + (.5 * j - .5) * span);
          candidate.signature[2 * j] = p[0];
          candidate.signature[2 * j + 1] = p[1];
        }

        candidate.signatureValid = true;
        for (auto& old : bank)
          if (equivalent(old, candidate, span, tolerance, maxPhase)) {
            if (candidate.cost < old.cost)
              old = candidate;
            std::sort(bank.begin(), bank.end(),
                      [](const Model& a, const Model& b) { return a.cost < b.cost; });
            return;
          }
        bank.push_back(candidate);
        std::sort(bank.begin(), bank.end(),
                  [](const Model& a, const Model& b) { return a.cost < b.cost; });
        if (bank.size() > capacity)
          bank.resize(capacity);
      }

    } // namespace detail

    class Seeder {
      friend class DualSeeder;
      Config cfg_;
      std::vector<Hit> hits_;
      std::vector<std::vector<std::size_t>> groups_;
      std::optional<Hit> calo_;
      double z0_ = 0, span_ = 0;
      using Bases = std::vector<detail::Basis>;

      Bases prepare(double q, double sigma2, bool normal = true) {
        Bases v;
        v.reserve(hits_.size());
        for (const auto& h : hits_) {
          detail::Basis b;
          b.c = std::cos(q * (h.z - z0_));
          b.s = std::sin(q * (h.z - z0_));
          detail::inverse(h, sigma2, b.wxx, b.wxy, b.wyy);
          if (normal)
            detail::assemble(h, b);
          v.push_back(b);
        }
        return v;
      }

      // Optional vectorized preliminary score: count valid rows of hit coordinates,
      // phase cosines/sines and inverse covariance entries in separate arrays.
      struct ProbeRows {
        bool valid = false;
        std::size_t count = 0;
        std::array<double, 128> x, y, c, s, xx, xy, yy;
      } probe_;

      // The finder opts in with EXACT_VECTOR_PROBE. Without it or CPU support,
      // prepareProbe leaves valid false and scoring calls detail::residual per hit.
      static bool vectorAvailable() {
#if defined(EXACT_VECTOR_PROBE) && defined(__x86_64__)
        static const bool available = __builtin_cpu_supports("avx2");
        return available;
#else
        return false;
#endif
      }

      void prepareProbe(Bases const& bases) {
        probe_.valid = false;
        if (!vectorAvailable())
          return;
        auto n = std::min(cfg_.probeHits, groups_.size());
        if (n > probe_.x.size())
          return;
        for (std::size_t k = 0; k < n; ++k) {
          auto g = k * (groups_.size() - 1) / (n - 1);
          if (groups_[g].size() != 1)
            return;
          auto i = groups_[g].front();
          auto const& h = hits_[i];
          auto const& b = bases[i];
          if (!(b.wxx > 0 && b.wyy > 0 && std::isfinite(b.wxx) && std::isfinite(b.wxy) &&
                std::isfinite(b.wyy) && std::isfinite(b.c) && std::isfinite(b.s)))
            return;
          probe_.x[k] = h.x;
          probe_.y[k] = h.y;
          probe_.c[k] = b.c;
          probe_.s[k] = b.s;
          probe_.xx[k] = b.wxx;
          probe_.xy[k] = b.wxy;
          probe_.yy[k] = b.wyy;
        }
        for (std::size_t k = n; k < ((n + 3) / 4) * 4; ++k) {
          probe_.x[k] = probe_.y[k] = probe_.c[k] = probe_.s[k] = probe_.xx[k] = probe_.xy[k] =
              probe_.yy[k] = 0;
        }
        probe_.count = n;
        probe_.valid = true;
      }

      // For each trial helix, we check how closely it passes the measured straw hits.
      // AVX2 instructions do that arithmetic for four hits at once. The compiler defines
      // __x86_64__ when building for a 64-bit x86 processor, so this #if keeps those
      // instructions out of builds for other processors. They score one hit at a time.
      // Even on x86-64, vectorAvailable() checks that the CPU running the job supports AVX2.
#if defined(__x86_64__)
      __attribute__((target("avx2,no-fma"))) static void
      probeFour(ProbeRows const& p, Model const& m, std::size_t k, double* result) {
        const auto c = _mm256_loadu_pd(p.c.data() + k), s = _mm256_loadu_pd(p.s.data() + k);
        const auto a = _mm256_set1_pd(m.a), b = _mm256_set1_pd(m.b);
        // A fused multiply-add rounds once. Keep the two operations separate here
        // to match the rounding in the one-hit calculation.
        const auto dx =
            _mm256_sub_pd(_mm256_add_pd(_mm256_add_pd(_mm256_set1_pd(m.cx), _mm256_mul_pd(a, c)),
                                        _mm256_mul_pd(b, s)),
                          _mm256_loadu_pd(p.x.data() + k));
        const auto dy =
            _mm256_sub_pd(_mm256_sub_pd(_mm256_add_pd(_mm256_set1_pd(m.cy), _mm256_mul_pd(a, s)),
                                        _mm256_mul_pd(b, c)),
                          _mm256_loadu_pd(p.y.data() + k));
        const auto left = _mm256_mul_pd(_mm256_mul_pd(_mm256_loadu_pd(p.xx.data() + k), dx), dx);
        const auto middle = _mm256_mul_pd(
            _mm256_mul_pd(_mm256_mul_pd(_mm256_set1_pd(2.), _mm256_loadu_pd(p.xy.data() + k)), dx),
            dy);
        const auto right = _mm256_mul_pd(_mm256_mul_pd(_mm256_loadu_pd(p.yy.data() + k), dy), dy);
        _mm256_storeu_pd(result, _mm256_add_pd(_mm256_add_pd(left, middle), right));
      }
#endif

      void evaluateProbeFour(Model const& m, std::size_t k, double* result) const {
#if defined(__x86_64__)
        probeFour(probe_, m, k, result);
#else
        (void)m;
        (void)k;
        (void)result;
#endif
        for (std::size_t j = 0; j < 4; ++j)
          result[j] = std::isfinite(result[j]) ? std::max(0., result[j])
                                               : std::numeric_limits<double>::infinity();
      }

      bool eligible(const Model& m) const {
        return std::abs(m.q) >= cfg_.eligibleQMin && std::abs(m.q) <= cfg_.eligibleQMax;
      }

      bool targetCompatible(const Model& m) const {
        if (!eligible(m))
          return false;
        const double r = m.radius(), p = nominalMomentumPerMm * std::hypot(r, 1 / m.q),
                     d0 = std::hypot(m.cx, m.cy) - r;
        return p >= (m.q > 0 ? cfg_.targetMinPositiveMomentum : cfg_.targetMinNegativeMomentum) &&
               d0 >= cfg_.targetD0Min && d0 <= cfg_.targetD0Max;
      }

      template <bool Probe>
      double coarseScore(Model& m, Bases const& bases, detail::Basis const* cb, double cap,
                         double cutoff) {
        double cost = 0;
        m.inliers = 0;
        m.nativeTrackerCost = 0;
        m.nativeCaloCost = 0;
        const auto n = Probe ? std::min(cfg_.probeHits, groups_.size()) : groups_.size();
        const bool fastProbe = Probe && probe_.valid;
        double vectorQ[4]{};

        // Each sampled straw has one pulse here. Add its score in the usual straw order
        // so a poor helix crosses the rejection threshold at the same hit.
        if constexpr (Probe) {
          if (cfg_.singletonProbeFast && probe_.valid && probe_.count == n) {
            for (std::size_t k = 0; k < n; ++k) {
              if (k % 4 == 0)
                evaluateProbeFour(m, k, vectorQ);
              const double best = vectorQ[k % 4];
              cost += std::min(cap, best);
              if (best < cfg_.inlierQ)
                ++m.inliers;
              if (cost > cutoff) {
                m.cost = cost;
                return cost;
              }
            }
            if (cb) {
              cost += std::min(cap, detail::residual(*calo_, *cb, m));
            }
            m.cost = cost;
            return cost;
          }
        }
        for (std::size_t k = 0; k < n; ++k) {
          auto g = Probe ? k * (groups_.size() - 1) / (n - 1) : k;
          if (fastProbe && k % 4 == 0)
            evaluateProbeFour(m, k, vectorQ);
          double best = std::numeric_limits<double>::infinity();
          for (auto i : groups_[g]) {
            const double q = fastProbe ? vectorQ[k % 4] : detail::residual(hits_[i], bases[i], m);
            if (q < best)
              best = q;
          }
          cost += std::min(cap, best);
          if (best < cfg_.inlierQ)
            ++m.inliers;
          if (cost > cutoff) {
            m.cost = cost;
            return cost;
          }
        }
        if (cb) {
          cost += std::min(cap, detail::residual(*calo_, *cb, m));
        }
        m.cost = cost;
        return cost;
      }

      // Give each physical straw one vote. When a straw has several pulses, use
      // the lowest-cost pulse. Cap its contribution so an unrelated straw hit
      // cannot dominate the ranking. A calo cluster adds a separate position term.
      double score(Model& m, const Bases& bases, const detail::Basis* cb, double cap, bool probe,
                   bool native, double cutoff = std::numeric_limits<double>::infinity()) {
        if (!native)
          return probe ? coarseScore<true>(m, bases, cb, cap, cutoff)
                       : coarseScore<false>(m, bases, cb, cap, cutoff);
        double cost = 0;
        m.inliers = 0;
        m.nativeTrackerCost = 0;
        m.nativeCaloCost = 0;
        const std::size_t n = probe ? std::min(cfg_.probeHits, groups_.size()) : groups_.size();
        for (std::size_t k = 0; k < n; ++k) {
          const std::size_t g = probe ? k * (groups_.size() - 1) / (n - 1) : k;
          double best = std::numeric_limits<double>::infinity(), bestQ = best;
          for (auto i : groups_[g]) {
            const auto b = cfg_.propagateZ
                               ? detail::projectedBasis(hits_[i], bases[i], bases[i], m, 0, false)
                               : bases[i];
            const double q = detail::residual(hits_[i], b, m),
                         term = q + (cfg_.propagateZ ? b.logDetRatio : 0);
            if (term < best) {
              best = term;
              bestQ = q;
            }
          }
          cost += std::min(cap, best);
          if (bestQ < cfg_.inlierQ)
            ++m.inliers;
        }
        m.nativeTrackerCost = cost;
        if (cb) {
          const auto b =
              cfg_.propagateZ ? detail::projectedBasis(*calo_, *cb, *cb, m, 0, false) : *cb;
          const double q = detail::residual(*calo_, b, m);
          const double term = std::min(cap, q + (cfg_.propagateZ ? b.logDetRatio : 0));
          cost += term;
          m.nativeCaloCost = term;
        }
        m.cost = cost;
        return cost;
      }

      // Five-parameter local profile step: four linear coefficients plus scaled q.
      // Equilibrating the small normal matrix avoids the q-column unit disparity.
      bool jointStep(Model& m, const Bases& bases, const detail::Basis* cb, double sigma2,
                     double trustQ, std::array<double, 5>& delta) {
        double a[5][5]{}, rhs[5]{};
        std::size_t supported = 0;
        const double scaleZ = std::max(minimumZScale, .5 * span_);
        const double cap = sigma2 > 0 ? cfg_.coarseCap : cfg_.nativeCap;
        auto add = [&](const Hit& h, const detail::Basis& b, double qhit) {
          const double weight = qhit < cap ? std::pow(1 - qhit / cap, 2) : 0;
          if (!(weight > 0))
            return;
          // Changing the winding rotates a hit prediction by (z-z0) times the
          // change in q. Hits far apart in z therefore constrain the winding.
          // The last column carries this rotation into the same fit as the circle.
          const double zz = (h.z - z0_) / scaleZ;
          const double jx[5] = {1, 0, b.c, b.s, zz * (-m.a * b.s + m.b * b.c)};
          const double jy[5] = {0, 1, b.s, -b.c, zz * (m.a * b.c + m.b * b.s)};
          const double rx = m.cx + m.a * b.c + m.b * b.s - h.x,
                       ry = m.cy + m.a * b.s - m.b * b.c - h.y;
          for (std::size_t i = 0; i < 5; ++i) {
            rhs[i] -=
                weight * (jx[i] * (b.wxx * rx + b.wxy * ry) + jy[i] * (b.wxy * rx + b.wyy * ry));
            for (std::size_t j = i; j < 5; ++j)
              a[i][j] += weight * (b.wxx * jx[i] * jx[j] + b.wxy * (jx[i] * jy[j] + jy[i] * jx[j]) +
                                   b.wyy * jy[i] * jy[j]);
          }
        };
        for (const auto& group : groups_) {
          double best = std::numeric_limits<double>::infinity(), bestQ = best;
          std::size_t chosen = group.front();
          detail::Basis chosenBasis;
          for (auto i : group) {
            const auto b = (sigma2 == 0 && cfg_.propagateZ)
                               ? detail::projectedBasis(hits_[i], bases[i], bases[i], m, 0, false)
                               : bases[i];
            const double q = detail::residual(hits_[i], b, m),
                         term = q + ((sigma2 == 0 && cfg_.propagateZ) ? b.logDetRatio : 0);
            if (term < best) {
              best = term;
              bestQ = q;
              chosen = i;
              chosenBasis = b;
            }
          }
          if (bestQ < cap) {
            add(hits_[chosen], chosenBasis, bestQ);
            ++supported;
          }
        }
        if (cb) {
          const auto b = (sigma2 == 0 && cfg_.propagateZ)
                             ? detail::projectedBasis(*calo_, *cb, *cb, m, 0, false)
                             : *cb;
          const double q = detail::residual(*calo_, b, m);
          add(*calo_, b, q);
        }
        if (supported < 4)
          return false;
        double norm[5], system[5][6]{};
        for (std::size_t i = 0; i < 5; ++i) {
          if (!(a[i][i] > 0)) {
            return false;
          }
          norm[i] = std::sqrt(a[i][i]);
        }
        for (std::size_t i = 0; i < 5; ++i) {
          for (std::size_t j = 0; j < 5; ++j)
            system[i][j] = (i <= j ? a[i][j] : a[j][i]) / (norm[i] * norm[j]);
          system[i][5] = rhs[i] / norm[i];
        }
        for (std::size_t j = 0; j < 5; ++j) {
          std::size_t pivot = j;
          for (std::size_t i = j + 1; i < 5; ++i)
            if (std::abs(system[i][j]) > std::abs(system[pivot][j]))
              pivot = i;
          if (!(std::abs(system[pivot][j]) > relativePivotTolerance)) {
            return false;
          }
          if (pivot != j)
            for (std::size_t k = j; k < 6; ++k)
              std::swap(system[j][k], system[pivot][k]);
          const double d = system[j][j];
          for (std::size_t k = j; k < 6; ++k)
            system[j][k] /= d;
          for (std::size_t i = 0; i < 5; ++i)
            if (i != j) {
              const double v = system[i][j];
              for (std::size_t k = j; k < 6; ++k)
                system[i][k] -= v * system[j][k];
            }
        }
        for (std::size_t i = 0; i < 5; ++i) {
          delta[i] = system[i][5] / norm[i];
          if (!std::isfinite(delta[i]))
            return false;
        }
        delta[4] /= scaleZ;
        const double fraction = std::abs(delta[4]) > trustQ ? trustQ / std::abs(delta[4]) : 1.;
        for (auto& d : delta)
          d *= fraction;
        return true;
      }

      // Refine the transverse circle and signed winding rate together against the same hits.
      Model jointRefine(Model model, double extraVariance, double windingStepLimit,
                        std::size_t iterations) {
        auto hitBases = prepare(model.q, extraVariance, false);
        std::optional<detail::Basis> caloBasis;
        if (calo_)
          caloBasis = detail::basis(*calo_, model.q, z0_, extraVariance);
        const double cap = extraVariance > 0 ? cfg_.coarseCap : cfg_.nativeCap;
        score(model, hitBases, caloBasis ? &*caloBasis : nullptr, cap, false, extraVariance == 0);
        for (std::size_t iteration = 0; iteration < iterations; ++iteration) {
          std::array<double, 5> delta{};
          if (!jointStep(model, hitBases, caloBasis ? &*caloBasis : nullptr, extraVariance,
                         windingStepLimit, delta))
            break;
          bool accepted = false;

          // Try the full step first, then halve it until the helix passes the physical checks and the
          // fit cost does not increase.
          for (std::size_t halving = 0; halving < cfg_.maxLineSearch; ++halving) {
            const double stepScale = std::ldexp(1., -static_cast<int>(halving));
            Model candidate = model;
            candidate.cx += stepScale * delta[0];
            candidate.cy += stepScale * delta[1];
            candidate.a += stepScale * delta[2];
            candidate.b += stepScale * delta[3];
            candidate.q += stepScale * delta[4];
            candidate.signatureValid = false;
            if (candidate.q * model.q <= 0 || std::abs(candidate.q) < cfg_.qMin ||
                std::abs(candidate.q) > cfg_.qMax || !detail::loosePhysical(candidate, cfg_))
              continue;
            auto trialHitBases = prepare(candidate.q, extraVariance, false);
            std::optional<detail::Basis> trialCaloBasis;
            if (calo_)
              trialCaloBasis = detail::basis(*calo_, candidate.q, z0_, extraVariance);
            score(candidate, trialHitBases, trialCaloBasis ? &*trialCaloBasis : nullptr, cap, false,
                  extraVariance == 0);
            if (candidate.cost <= model.cost) {
              model = std::move(candidate);
              hitBases = std::move(trialHitBases);
              caloBasis = trialCaloBasis;
              accepted = true;
              break;
            }
          }
          if (!accepted) {
            break;
          }
          if (std::abs(delta[4]) * span_ < phaseConvergence &&
              std::hypot(delta[0], delta[1]) + std::hypot(delta[2], delta[3]) < positionConvergence)
            break;
        }
        return model;
      }

      // For the winding comparison, choose the lowest-cost pulse in each straw and
      // then test its residual. Its hit ID determines overlap with the competing helix.
      void attachInlierIds(Model& m, const std::vector<Hit>& input,
                           const std::vector<std::size_t>& order) {
        for (std::size_t first = 0; first < order.size();) {
          const auto straw = input[order[first]].strawId;
          double best = std::numeric_limits<double>::infinity(), bestQ = best;
          std::uint64_t id = 0;
          std::size_t end = first;
          while (end < order.size() && input[order[end]].strawId == straw) {
            const auto& h = input[order[end++]];
            detail::Basis base;
            base.c = std::cos(m.q * (h.z - m.z0));
            base.s = std::sin(m.q * (h.z - m.z0));
            detail::inverse(h, 0, base.wxx, base.wxy, base.wyy);
            const auto b =
                cfg_.propagateZ ? detail::projectedBasis(h, base, base, m, 0, false) : base;
            const double q = detail::residual(h, b, m),
                         term = q + (cfg_.propagateZ ? b.logDetRatio : 0);
            if (term < best) {
              best = term;
              bestQ = q;
              id = h.id;
            }
          }
          if (bestQ < cfg_.inlierQ)
            m.inlierIds.push_back(id);
          first = end;
        }
      }

      // A gap between tracker hits can hide a full turn. Start a second helix near
      // a multiple of the fitted winding rate and let its circle and winding move.
      // The caller tests whether it explains the same hits better.
      std::vector<Model> findAliases(const Model& source) {
        std::vector<Model> alternatives;
        const double savedMin = cfg_.qMin, savedMax = cfg_.qMax;
        cfg_.qMin = cfg_.aliasQMin;
        cfg_.qMax = cfg_.aliasQMax;
        // Test harmonic competitors on the SAME whole-cluster likelihood. Core-only
        // fitting below supplies an initialization, never the comparison population.
        for (double factor : cfg_.aliasFactors) {
          const double target = factor * source.q;
          if (std::abs(target) < cfg_.qMin || std::abs(target) > cfg_.qMax)
            continue;
          const bool inOldEligibleBand =
              std::abs(target) >= cfg_.eligibleQMin && std::abs(target) <= cfg_.eligibleQMax;
          if (inOldEligibleBand && !cfg_.auditInBandAliases)
            continue;
          Model best;
          best.cost = std::numeric_limits<double>::infinity();
          const double sigma = cfg_.aliasSigma;
          for (double shift : {-cfg_.aliasOffsetFraction, 0., cfg_.aliasOffsetFraction}) {
            const double q = target * (1 + shift);
            auto bases = prepare(q, sigma * sigma);
            std::optional<detail::Basis> cb;
            if (calo_)
              cb = detail::basis(*calo_, q, z0_, sigma * sigma);
            detail::Normal all{}, core{};
            std::size_t ncore = 0;
            for (std::size_t i = 0; i < hits_.size(); ++i) {
              detail::add(all, bases[i]);
              if (std::find(source.inlierIds.begin(), source.inlierIds.end(), hits_[i].id) !=
                  source.inlierIds.end()) {
                detail::add(core, bases[i]);
                ++ncore;
              }
            }
            if (cb) {
              detail::add(all, *cb);
              detail::add(core, *cb);
            }
            for (int useCore : {0, 1}) {
              if (useCore && ncore < 4)
                continue;
              Model m;
              m.q = q;
              m.z0 = z0_;
              if (!detail::solve(useCore ? core : all, m) || !detail::loosePhysical(m, cfg_))
                continue;
              m = jointRefine(m, sigma * sigma, std::abs(target) * cfg_.aliasCoarseStep,
                              cfg_.aliasCoarseIterations);
              m = jointRefine(m, 0, std::abs(target) * cfg_.aliasNativeStep,
                              cfg_.aliasNativeIterations);
              if (!detail::physical(m, cfg_) || m.inliers < cfg_.minInliers)
                continue;
              // New opt-in audit domain only: an in-band harmonic rival can
              // veto a protected target mode only if the rival is outside target
              // kinematic space. Old out-of-frequency alias logic is unchanged.
              if (inOldEligibleBand && targetCompatible(m))
                continue;
              if (m.cost < best.cost)
                best = std::move(m);
            }
          }
          if (std::isfinite(best.cost))
            alternatives.push_back(std::move(best));
        }
        cfg_.qMin = savedMin;
        cfg_.qMax = savedMax;
        return alternatives;
      }

    public:
      // Refit a proposed owner using the normal native joint fit. Each input pulse
      // has already won the two-track assignment, at most one pulse per straw.
      Model refitOwned(Model model, std::vector<Hit> const& owned, double trust) {
        hits_ = owned;
        groups_.clear();
        calo_.reset();
        z0_ = model.z0;
        auto bounds = std::minmax_element(hits_.begin(), hits_.end(),
                                         [](auto const& a, auto const& b){ return a.z < b.z; });
        span_ = bounds.second->z - bounds.first->z;
        for (size_t i=0; i<hits_.size(); ++i) groups_.push_back({i});
        return jointRefine(model, 0, trust, cfg_.nativeIterations);
      }

      explicit Seeder(Config c = Config{}) : cfg_(c) {
        if (c.maxHits < 4 || c.probeHits < 2 || c.frequenciesPerSign < 2 || c.qMin <= 0 ||
            c.qMax <= c.qMin || c.modeBank < 1 || c.perFrequency < 1)
          throw std::invalid_argument("invalid variable-projection search bounds");
      }

      Result seed(std::vector<Hit> input, std::optional<Hit> calo = std::nullopt) {
        hits_.clear();
        groups_.clear();
        calo_ = calo;
        Result result;

        // Use the pulse index as a separate straw when the input has no straw identifier.
        for (auto& h : input)
          if (h.strawId == std::numeric_limits<std::uint64_t>::max())
            h.strawId = h.id;
        input.erase(std::remove_if(input.begin(), input.end(),
                                   [](const Hit& h) {
                                     double a, b, c;
                                     return !std::isfinite(h.x) || !std::isfinite(h.y) ||
                                            !std::isfinite(h.z) || !detail::inverse(h, 0, a, b, c);
                                   }),
                    input.end());
        std::sort(input.begin(), input.end(),
                  [](const Hit& a, const Hit& b) { return a.id < b.id; });
        input.erase(std::unique(input.begin(), input.end(),
                                [](const Hit& a, const Hit& b) { return a.id == b.id; }),
                    input.end());
        std::sort(input.begin(), input.end(), [](const Hit& a, const Hit& b) {
          return a.z < b.z || (a.z == b.z && a.id < b.id);
        });
        if (input.size() < 4)
          return result;

        // Sample in z order so the fit keeps both ends of the cluster when the hit limit is reached.
        const std::size_t n = std::min(input.size(), cfg_.maxHits);
        result.inputTruncated = input.size() > n;
        for (std::size_t i = 0; i < n; ++i) {
          const auto& h = input[i * (input.size() - 1) / (n - 1)];
          hits_.push_back(h);
          result.usedInputIds.push_back(h.id);
        }

        // Keep pulses from the same straw together so that straw gets one vote in the score.
        for (std::size_t i = 0; i < hits_.size(); ++i) {
          std::size_t g = 0;
          while (g < groups_.size() && hits_[groups_[g].front()].strawId != hits_[i].strawId)
            ++g;
          if (g == groups_.size())
            groups_.push_back({});
          groups_[g].push_back(i);
        }
        result.physicalStraws = groups_.size();
        result.duplicatePulses = hits_.size() - groups_.size();
        if (groups_.size() < 4)
          return result;

        z0_ = .5 * (hits_.front().z + hits_.back().z);
        span_ = hits_.back().z - hits_.front().z;
        result.zSpan = span_;
        if (span_ < cfg_.minClusterSpan || cfg_.frequenciesPerSign < 2)
          return result;

        if (calo_) {
          double a, b, c;
          if (!detail::inverse(*calo_, 0, a, b, c))
            calo_.reset();
        }
        if (cfg_.skipImpossibleSupport && groups_.size() < cfg_.minInliers) {
          result.skippedImpossibleSupport = true;
          return result;
        }

        // Draw four-straw subsets once and reuse them at every trial winding rate.
        std::uint64_t random = cfg_.randomSeed;
        std::vector<std::array<std::size_t, 4>> quads;
        for (std::size_t k = 0; k < cfg_.quadSubsets; ++k) {
          std::array<std::size_t, 4> a{}, group{};
          for (std::size_t j = 0; j < 4; ++j) {
            group[j] = detail::next(random) % groups_.size();
            for (std::size_t retry = 0; retry <= j; ++retry) {
              bool duplicate = false;
              for (std::size_t h = 0; h < j; ++h)
                if (group[h] == group[j])
                  duplicate = true;
              if (!duplicate)
                break;
              group[j] = (group[j] + 1) % groups_.size();
            }
            const auto& g = groups_[group[j]];
            a[j] = g[detail::next(random) % g.size()];
          }
          quads.push_back(a);
        }

        // With a calorimeter position, two straws can also supply a starting circle.
        std::vector<std::array<std::size_t, 2>> pairs;
        if (calo_)
          for (std::size_t k = 0; k < cfg_.caloPairSubsets; ++k) {
            const std::size_t a = detail::next(random) % groups_.size();
            std::size_t b = detail::next(random) % groups_.size();
            if (a == b)
              b = (b + 1) % groups_.size();
            const auto& ga = groups_[a];
            const auto& gb = groups_[b];
            pairs.push_back(
                {ga[detail::next(random) % ga.size()], gb[detail::next(random) % gb.size()]});
          }

        double step = (cfg_.qMax - cfg_.qMin) / (cfg_.frequenciesPerSign - 1);
        const double initialSigma = cfg_.maxRadius * step * span_ / cfg_.coarseSigmaDivisor;
        std::vector<Model> bank, challengers;
        bank.reserve(cfg_.modeBank + 1);
        challengers.reserve(cfg_.challengerBank + 1);

        // Precompute the phase change at each hit for one step in winding rate.
        std::vector<std::array<double, 2>> rotations;
        rotations.reserve(hits_.size());
        for (const auto& h : hits_) {
          rotations.push_back({std::cos(step * (h.z - z0_)), std::sin(step * (h.z - z0_))});
        }

        for (int sign : {-1, 1}) {
          auto bases = prepare(sign * cfg_.qMin, initialSigma * initialSigma);
          std::optional<detail::Basis> cb;
          if (calo_)
            cb = detail::basis(*calo_, sign * cfg_.qMin, z0_, initialSigma * initialSigma);
          const double cc = calo_ ? std::cos(step * (calo_->z - z0_)) : 1.,
                       cs = calo_ ? std::sin(step * (calo_->z - z0_)) : 0.;
          for (std::size_t f = 0; f < cfg_.frequenciesPerSign; ++f) {
            const double q = sign * (cfg_.qMin + step * f);
            if (f) {
              for (std::size_t i = 0; i < bases.size(); ++i) {
                auto& b = bases[i];
                const double c = b.c * rotations[i][0] - sign * b.s * rotations[i][1],
                             ss = sign * b.c * rotations[i][1] + b.s * rotations[i][0];
                b.c = c;
                b.s = ss;
                detail::assemble(hits_[i], b);
              }
              if (cb) {
                const double c = cb->c * cc - sign * cb->s * cs,
                             ss = sign * cb->c * cs + cb->s * cc;
                cb->c = c;
                cb->s = ss;
                detail::assemble(*calo_, *cb);
              }
            }

            if (f < 32 && !(cfg_.trialMask & (1u << f))) continue;
            // Use a sample of straws to rank the circle proposals at this winding rate.
            std::vector<Model> shortlist, backgroundShortlist;
            shortlist.reserve(cfg_.perFrequency + 1);
            backgroundShortlist.reserve(cfg_.perFrequency + 1);
            auto propose = [&](const detail::Normal& normal) {
              Model m;
              m.q = q;
              m.z0 = z0_;
              if (!detail::solve(normal, m) || !detail::loosePhysical(m, cfg_))
                return;
              auto& proposalBank = (cfg_.targetKinematicBank && !targetCompatible(m))
                                       ? backgroundShortlist
                                       : shortlist;
              const double cutoff = proposalBank.size() == cfg_.perFrequency
                                        ? proposalBank.back().cost
                                        : std::numeric_limits<double>::infinity();
              if (score(m, bases, cb ? &*cb : nullptr, cfg_.coarseCap, true, false, cutoff) >
                  cutoff)
                return;
              proposalBank.push_back(m);
              std::sort(proposalBank.begin(), proposalBank.end(),
                        [](const Model& a, const Model& b) { return a.cost < b.cost; });
              if (proposalBank.size() > cfg_.perFrequency)
                proposalBank.resize(cfg_.perFrequency);
            };

            // Try the whole cluster first, then the straw subsets drawn above.
            detail::Normal all{};
            for (const auto& g : groups_) {
              detail::add(all, bases[g.front()]);
            }
            if (cb) {
              detail::add(all, *cb);
            }
            propose(all);
            for (const auto& a : quads) {
              detail::Normal normal{};
              for (auto i : a) {
                detail::add(normal, bases[i]);
              }
              propose(normal);
            }
            for (const auto& a : pairs) {
              detail::Normal normal{};
              for (auto i : a) {
                detail::add(normal, bases[i]);
              }
              detail::add(normal, *cb);
              propose(normal);
            }

            // Score the surviving proposals on all sampled straws before comparing winding rates.
            for (int proposalClass : {0, 1})
              for (auto& m : (proposalClass ? backgroundShortlist : shortlist)) {
                const bool challenge =
                    cfg_.targetFrequencyBank &&
                    !(cfg_.targetKinematicBank ? targetCompatible(m) : eligible(m));
                auto& destination = challenge ? challengers : bank;
                const auto capacity = challenge ? cfg_.challengerBank : cfg_.modeBank;
                if (capacity == 0)
                  continue;
                const double cutoff = destination.size() == capacity
                                          ? destination.back().cost
                                          : std::numeric_limits<double>::infinity();
                if (score(m, bases, cb ? &*cb : nullptr, cfg_.coarseCap, false, false, cutoff) <=
                    cutoff)
                  detail::bankInsert(destination, m, capacity, span_, initialSigma,
                                     cfg_.mergePhase);
              }
          }
        }

        return finishSeeds(input, std::move(bank), std::move(challengers), step, std::move(result));
      }

    private:
      // Refine each bank, then test the best candidates against alternate windings.
      Result finishSeeds(std::vector<Hit> const& input, std::vector<Model> bank,
                         std::vector<Model> challengers, double step, Result result) {
        for (std::size_t level = 0; level < cfg_.refineLevels; ++level) {
          const double trust = cfg_.trustStepFraction * step;
          step /= cfg_.refineStepDivisor;
          const double sigma = cfg_.maxRadius * step * span_ / cfg_.coarseSigmaDivisor;
          std::vector<Model> nextBank, nextChallenges;
          nextBank.reserve(cfg_.modeBank + 1);
          nextChallenges.reserve(cfg_.challengerBank + 1);
          auto refineOne = [&](const Model& start) {
            const auto m = jointRefine(start, sigma * sigma, trust, cfg_.irlsIterations);
            const bool challenge = cfg_.targetFrequencyBank &&
                                   !(cfg_.targetKinematicBank ? targetCompatible(m) : eligible(m));
            auto& destination = challenge ? nextChallenges : nextBank;
            const auto capacity = challenge ? cfg_.challengerBank : cfg_.modeBank;
            if (capacity)
              detail::bankInsert(destination, m, capacity, span_,
                                 std::max(cfg_.mergeDistance, sigma), cfg_.mergePhase);
          };
          for (const auto& start : bank)
            refineOne(start);
          for (const auto& start : challengers)
            refineOne(start);
          bank = std::move(nextBank);
          challengers = std::move(nextChallenges);
        }
        std::vector<Model> final, finalChallenges;
        auto finalOne = [&](const Model& start) {
          const auto m =
              jointRefine(start, 0, std::max(step, minimumWindingStep), cfg_.nativeIterations);
          if (!detail::physical(m, cfg_) || m.inliers < cfg_.minInliers)
            return;
          const bool challenge = cfg_.targetFrequencyBank &&
                                 !(cfg_.targetKinematicBank ? targetCompatible(m) : eligible(m));
          auto& destination = challenge ? finalChallenges : final;
          const auto capacity = challenge ? cfg_.challengerBank : cfg_.modeBank;
          if (capacity)
            detail::bankInsert(destination, m, capacity, span_, cfg_.mergeDistance,
                               cfg_.mergePhase);
        };
        for (const auto& start : bank)
          finalOne(start);
        for (const auto& start : challengers)
          finalOne(start);
        std::vector<std::size_t> order(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
          order[i] = i;
        std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
          return input[a].strawId < input[b].strawId;
        });
        for (auto& m : final)
          attachInlierIds(m, input, order);
        for (auto& m : finalChallenges)
          attachInlierIds(m, input, order);
        if (cfg_.aliasCheck)
          for (std::size_t i = 0; i < std::min(cfg_.aliasCheckModes, final.size()); ++i) {
            auto& m = final[i];
            if (cfg_.bfieldConversion * std::hypot(m.radius(), 1 / m.q) < cfg_.aliasMinMomentum)
              continue;
            auto aliases = findAliases(m);
            for (auto& a : aliases) {
              attachInlierIds(a, input, order);
              std::size_t shared = 0;
              for (auto id : m.inlierIds)
                if (std::find(a.inlierIds.begin(), a.inlierIds.end(), id) != a.inlierIds.end())
                  ++shared;
              // Measure overlap relative to the original seed. Veto it only when
              // the alternate fit wins by the configured cost margin, shares enough
              // of its hits, and has at least as many accepted hits itself.
              const double fraction =
                  m.inlierIds.empty() ? 0. : double(shared) / m.inlierIds.size();
              const double delta = m.cost - a.cost;
              if (fraction >= cfg_.aliasMinSharedFraction && delta > m.aliasDeltaCost) {
                m.aliasDeltaCost = delta;
                m.aliasBestQ = a.q;
                m.aliasSharedFraction = fraction;
              }
              if (fraction >= cfg_.aliasMinSharedFraction && delta > cfg_.aliasMinDeltaCost &&
                  a.inlierIds.size() >= m.inlierIds.size())
                m.aliasDominated = true;
              finalChallenges.push_back(std::move(a));
            }
          }
        result.challengers = std::move(finalChallenges);
        result.modes = std::move(final);
        return result;
      }
    };

    enum class SeedRoute { accepted, aliasRejected, outputRejected };

    class OutputSlotPolicy {
      std::size_t capacity_, consumed_ = 0;
      bool viableOnly_;

    public:
      OutputSlotPolicy(std::size_t capacity, bool viableOnly) :
          capacity_(capacity), viableOnly_(viableOnly) {}

      bool full() const { return consumed_ >= capacity_; }

      // The default policy counts every candidate examined against the slot limit.
      // With viableOnly, a candidate consumes a slot only after it passes these checks.
      SeedRoute record(bool aliasDominated, bool necessaryQuality = true) {
        if (!viableOnly_) {
          ++consumed_;
          return aliasDominated ? SeedRoute::aliasRejected : SeedRoute::accepted;
        }
        if (aliasDominated)
          return SeedRoute::aliasRejected;
        if (!necessaryQuality)
          return SeedRoute::outputRejected;
        ++consumed_;
        return SeedRoute::accepted;
      }

      std::size_t consumed() const { return consumed_; }
    };

    // legacy is the default joint search and protectedBank is the additional search
    // with target kinematic cuts. Record whether it was requested, whether the calo
    // requirement allowed it to run, and whether the straw-count precheck was enabled.
    struct DualResult {
      Result legacy, protectedBank;
      bool protectedEnabled = false, protectedRequested = false, requireCalo = false,
           usableCalo = false, supportPrecheckEnabled = false;
    };

    class DualSeeder {
      Config legacyConfig_;
      bool enabled_, protectedAudit_, useSharedScan_;

    public:
      explicit DualSeeder(Config c = Config{}, bool enabled = false, bool protectedAudit = true,
                          bool useSharedScan = false) :
          legacyConfig_(std::move(c)), enabled_(enabled), protectedAudit_(protectedAudit),
          useSharedScan_(useSharedScan) {
        if (legacyConfig_.targetKinematicBank)
          throw std::invalid_argument("DualSeeder legacy policy must be mode0");
      }

      DualResult seed(std::vector<Hit> input, std::optional<Hit> calo = std::nullopt) {
        // Run only the default bank when the protected search is disabled.
        if (!enabled_ && !useSharedScan_) {
          DualResult output;
          output.legacy = Seeder(legacyConfig_).seed(std::move(input), calo);
          return output;
        }

        // The protected search applies target momentum and impact-parameter cuts to the same proposals.
        Config targetConfig = legacyConfig_;
        targetConfig.targetKinematicBank = true;
        targetConfig.auditInBandAliases = protectedAudit_;
        Seeder legacy(legacyConfig_), target(targetConfig);
        DualResult output;
        output.protectedEnabled = enabled_;

        legacy.hits_.clear();
        legacy.groups_.clear();
        legacy.calo_ = calo;
        Result prepared;

        // Prepare one ordered pulse list for both searches.
        for (auto& h : input)
          if (h.strawId == std::numeric_limits<std::uint64_t>::max())
            h.strawId = h.id;
        input.erase(std::remove_if(input.begin(), input.end(),
                                   [](const Hit& h) {
                                     double a, b, c;
                                     return !std::isfinite(h.x) || !std::isfinite(h.y) ||
                                            !std::isfinite(h.z) || !detail::inverse(h, 0, a, b, c);
                                   }),
                    input.end());
        std::sort(input.begin(), input.end(),
                  [](const Hit& a, const Hit& b) { return a.id < b.id; });
        input.erase(std::unique(input.begin(), input.end(),
                                [](const Hit& a, const Hit& b) { return a.id == b.id; }),
                    input.end());
        std::sort(input.begin(), input.end(), [](const Hit& a, const Hit& b) {
          return a.z < b.z || (a.z == b.z && a.id < b.id);
        });

        auto empty = [&]() {
          output.legacy = prepared;
          if (enabled_)
            output.protectedBank = prepared;
          return output;
        };
        if (input.size() < 4)
          return empty();

        // Keep both ends of the cluster when sampling hits in z order.
        auto const& cfg = legacyConfig_;
        const std::size_t n = std::min(input.size(), cfg.maxHits);
        prepared.inputTruncated = input.size() > n;
        for (std::size_t i = 0; i < n; ++i) {
          const auto& h = input[i * (input.size() - 1) / (n - 1)];
          legacy.hits_.push_back(h);
          prepared.usedInputIds.push_back(h.id);
        }

        // Group pulses by physical straw before testing how much independent support the cluster has.
        for (std::size_t i = 0; i < legacy.hits_.size(); ++i) {
          std::size_t g = 0;
          while (g < legacy.groups_.size() &&
                 legacy.hits_[legacy.groups_[g].front()].strawId != legacy.hits_[i].strawId)
            ++g;
          if (g == legacy.groups_.size())
            legacy.groups_.push_back({});
          legacy.groups_[g].push_back(i);
        }
        prepared.physicalStraws = legacy.groups_.size();
        prepared.duplicatePulses = legacy.hits_.size() - legacy.groups_.size();
        if (legacy.groups_.size() < 4)
          return empty();

        legacy.z0_ = .5 * (legacy.hits_.front().z + legacy.hits_.back().z);
        legacy.span_ = legacy.hits_.back().z - legacy.hits_.front().z;
        prepared.zSpan = legacy.span_;
        if (legacy.span_ < cfg.minClusterSpan || cfg.frequenciesPerSign < 2)
          return empty();

        if (legacy.calo_) {
          double a, b, c;
          if (!detail::inverse(*legacy.calo_, 0, a, b, c))
            legacy.calo_.reset();
        }
        if (cfg.skipImpossibleSupport && legacy.groups_.size() < cfg.minInliers) {
          prepared.skippedImpossibleSupport = true;
          return empty();
        }

        if (enabled_) {
          target.hits_ = legacy.hits_;
          target.groups_ = legacy.groups_;
          target.calo_ = legacy.calo_;
          target.z0_ = legacy.z0_;
          target.span_ = legacy.span_;
        }

        // Reuse the same straw subsets at every trial winding. The four-straw
        // proposals and the two-straw-plus-calo proposals give the fit starting
        // points even when unrelated hits spoil the whole-cluster estimate.
        std::uint64_t random = cfg.randomSeed;
        std::vector<std::array<std::size_t, 4>> quads;
        for (std::size_t k = 0; k < cfg.quadSubsets; ++k) {
          std::array<std::size_t, 4> a{}, group{};
          for (std::size_t j = 0; j < 4; ++j) {
            group[j] = detail::next(random) % legacy.groups_.size();
            for (std::size_t retry = 0; retry <= j; ++retry) {
              bool duplicate = false;
              for (std::size_t h = 0; h < j; ++h)
                if (group[h] == group[j])
                  duplicate = true;
              if (!duplicate)
                break;
              group[j] = (group[j] + 1) % legacy.groups_.size();
            }
            const auto& g = legacy.groups_[group[j]];
            a[j] = g[detail::next(random) % g.size()];
          }
          quads.push_back(a);
        }

        std::vector<std::array<std::size_t, 2>> pairs;
        if (legacy.calo_)
          for (std::size_t k = 0; k < cfg.caloPairSubsets; ++k) {
            const std::size_t a = detail::next(random) % legacy.groups_.size();
            std::size_t b = detail::next(random) % legacy.groups_.size();
            if (a == b)
              b = (b + 1) % legacy.groups_.size();
            const auto& ga = legacy.groups_[a];
            const auto& gb = legacy.groups_[b];
            pairs.push_back(
                {ga[detail::next(random) % ga.size()], gb[detail::next(random) % gb.size()]});
          }

        const double step = (cfg.qMax - cfg.qMin) / (cfg.frequenciesPerSign - 1),
                     initialSigma = cfg.maxRadius * step * legacy.span_ / cfg.coarseSigmaDivisor;
        std::vector<Model> legacyBank, legacyChallenges, targetBank, targetChallenges;
        legacyBank.reserve(cfg.modeBank + 1);
        legacyChallenges.reserve(cfg.challengerBank + 1);
        if (enabled_) {
          targetBank.reserve(cfg.modeBank + 1);
          targetChallenges.reserve(cfg.challengerBank + 1);
        }

        // Cache the phase increment at each hit so both searches can use the same winding scan.
        std::vector<std::array<double, 2>> rotations;
        rotations.reserve(legacy.hits_.size());
        for (auto const& h : legacy.hits_) {
          rotations.push_back(
              {std::cos(step * (h.z - legacy.z0_)), std::sin(step * (h.z - legacy.z0_))});
        }

        auto prepareShared = [&](double q) {
          Seeder::Bases v;
          v.reserve(legacy.hits_.size());
          for (auto const& h : legacy.hits_) {
            detail::Basis b;
            b.c = std::cos(q * (h.z - legacy.z0_));
            b.s = std::sin(q * (h.z - legacy.z0_));
            detail::inverse(h, initialSigma * initialSigma, b.wxx, b.wxy, b.wyy);
            detail::assemble(h, b);
            v.push_back(b);
          }
          return v;
        };

        for (int sign : {-1, 1}) {
          auto bases = prepareShared(sign * cfg.qMin);
          std::optional<detail::Basis> cb;
          if (legacy.calo_)
            cb = detail::basis(*legacy.calo_, sign * cfg.qMin, legacy.z0_,
                               initialSigma * initialSigma);
          const double cc = legacy.calo_ ? std::cos(step * (legacy.calo_->z - legacy.z0_)) : 1.,
                       cs = legacy.calo_ ? std::sin(step * (legacy.calo_->z - legacy.z0_)) : 0.;
          for (std::size_t f = 0; f < cfg.frequenciesPerSign; ++f) {
            const double q = sign * (cfg.qMin + step * f);
            if (f) {
              for (std::size_t i = 0; i < bases.size(); ++i) {
                auto& b = bases[i];
                const double c = b.c * rotations[i][0] - sign * b.s * rotations[i][1],
                             ss = sign * b.c * rotations[i][1] + b.s * rotations[i][0];
                b.c = c;
                b.s = ss;
                detail::assemble(legacy.hits_[i], b);
              }
              if (cb) {
                const double c = cb->c * cc - sign * cb->s * cs,
                             ss = sign * cb->c * cs + cb->s * cc;
                cb->c = c;
                cb->s = ss;
                detail::assemble(*legacy.calo_, *cb);
              }
            }

            legacy.prepareProbe(bases);
            if (f < 32 && !(cfg.trialMask & (1u << f))) continue;
            std::vector<Model> legacyShort, legacyBackground, targetShort, targetBackground;
            for (auto* v : {&legacyShort, &legacyBackground})
              v->reserve(cfg.perFrequency + 1);
            if (enabled_)
              for (auto* v : {&targetShort, &targetBackground})
                v->reserve(cfg.perFrequency + 1);

            // Each bank can reject a proposal at a different cost. Share the residual
            // calculation until both banks reach their cutoffs or use all probe hits.
            auto scoreProbePair = [&](Model& left, Model& right, double leftCutoff,
                                      double rightCutoff) {
              if (leftCutoff == rightCutoff) {
                legacy.score(left, bases, cb ? &*cb : nullptr, cfg.coarseCap, true, false,
                             leftCutoff);
                right.inliers = left.inliers;
                right.cost = left.cost;
                right.nativeTrackerCost = left.nativeTrackerCost;
                right.nativeCaloCost = left.nativeCaloCost;
                return;
              }

              left.inliers = right.inliers = 0;
              left.nativeTrackerCost = right.nativeTrackerCost = 0;
              left.nativeCaloCost = right.nativeCaloCost = 0;
              double leftCost = 0, rightCost = 0;
              bool leftActive = true, rightActive = true;
              const std::size_t count = std::min(cfg.probeHits, legacy.groups_.size());
              const bool fastProbe = legacy.probe_.valid;
              double vectorQ[4]{};
              for (std::size_t k = 0; k < count && (leftActive || rightActive); ++k) {
                const std::size_t g = k * (legacy.groups_.size() - 1) / (count - 1);
                if (fastProbe && k % 4 == 0)
                  legacy.evaluateProbeFour(left, k, vectorQ);
                double best = std::numeric_limits<double>::infinity(), bestQ = best;
                for (auto i : legacy.groups_[g]) {
                  const double value = fastProbe
                                           ? vectorQ[k % 4]
                                           : detail::residual(legacy.hits_[i], bases[i], left);
                  if (value < best) {
                    best = value;
                    bestQ = value;
                  }
                }
                const double term = std::min(cfg.coarseCap, best);
                auto advance = [&](Model& m, double& cost, bool& active, double cutoff) {
                  if (!active)
                    return;
                  cost += term;
                  if (bestQ < cfg.inlierQ)
                    ++m.inliers;
                  if (cost > cutoff) {
                    m.cost = cost;
                    active = false;
                  }
                };
                advance(left, leftCost, leftActive, leftCutoff);
                advance(right, rightCost, rightActive, rightCutoff);
              }
              if (cb && (leftActive || rightActive)) {
                const double value = detail::residual(*legacy.calo_, *cb, left);
                const double term = std::min(cfg.coarseCap, value);
                if (leftActive) {
                  leftCost += term;
                }
                if (rightActive) {
                  rightCost += term;
                }
              }
              if (leftActive)
                left.cost = leftCost;
              if (rightActive)
                right.cost = rightCost;
            };

            auto keepProposal = [&](Model const& m, double cutoff,
                                    std::vector<Model>& destination) {
              if (m.cost > cutoff)
                return;
              destination.push_back(m);
              std::sort(destination.begin(), destination.end(),
                        [](Model const& a, Model const& b) { return a.cost < b.cost; });
              if (destination.size() > cfg.perFrequency)
                destination.resize(cfg.perFrequency);
            };

            // Solve for the circle once. Each bank ranks it against its own surviving proposals.
            auto propose = [&](detail::Normal const& normal) {
              Model m;
              m.q = q;
              m.z0 = legacy.z0_;
              if (!detail::solve(normal, m) || !detail::loosePhysical(m, cfg))
                return;
              Model left = m;
              auto& leftDestination =
                  (legacy.cfg_.targetKinematicBank && !legacy.targetCompatible(m))
                      ? legacyBackground
                      : legacyShort;
              const double leftCutoff = leftDestination.size() == cfg.perFrequency
                                            ? leftDestination.back().cost
                                            : std::numeric_limits<double>::infinity();
              if (enabled_) {
                Model right = m;
                auto& rightDestination =
                    (target.cfg_.targetKinematicBank && !target.targetCompatible(m))
                        ? targetBackground
                        : targetShort;
                const double rightCutoff = rightDestination.size() == cfg.perFrequency
                                               ? rightDestination.back().cost
                                               : std::numeric_limits<double>::infinity();
                scoreProbePair(left, right, leftCutoff, rightCutoff);
                keepProposal(left, leftCutoff, leftDestination);
                keepProposal(right, rightCutoff, rightDestination);
              } else {
                legacy.score(left, bases, cb ? &*cb : nullptr, cfg.coarseCap, true, false,
                             leftCutoff);
                keepProposal(left, leftCutoff, leftDestination);
              }
            };

            // Try a whole-cluster fit and the same subset fits in both banks.
            detail::Normal all{};
            for (auto const& g : legacy.groups_) {
              detail::add(all, bases[g.front()]);
            }
            if (cb) {
              detail::add(all, *cb);
            }
            propose(all);
            for (auto const& subset : quads) {
              detail::Normal normal{};
              for (auto i : subset)
                detail::add(normal, bases[i]);
              propose(normal);
            }
            for (auto const& subset : pairs) {
              detail::Normal normal{};
              for (auto i : subset)
                detail::add(normal, bases[i]);
              detail::add(normal, *cb);
              propose(normal);
            }

            // Rescore each bank's shortlist on all sampled straws before advancing the winding rate.
            auto completeFrequency = [&](Seeder& state, std::vector<Model>& shortlist,
                                         std::vector<Model>& background, std::vector<Model>& bank,
                                         std::vector<Model>& challengers) {
              for (int proposalClass : {0, 1})
                for (auto& m : (proposalClass ? background : shortlist)) {
                  const bool challenge =
                      cfg.targetFrequencyBank &&
                      !(state.cfg_.targetKinematicBank ? state.targetCompatible(m)
                                                       : state.eligible(m));
                  auto& destination = challenge ? challengers : bank;
                  const auto capacity = challenge ? cfg.challengerBank : cfg.modeBank;
                  if (capacity == 0)
                    continue;
                  const double cutoff = destination.size() == capacity
                                            ? destination.back().cost
                                            : std::numeric_limits<double>::infinity();
                  if (state.score(m, bases, cb ? &*cb : nullptr, cfg.coarseCap, false, false,
                                  cutoff) <= cutoff)
                    detail::bankInsert(destination, m, capacity, legacy.span_, initialSigma,
                                       cfg.mergePhase);
                }
            };

            completeFrequency(legacy, legacyShort, legacyBackground, legacyBank, legacyChallenges);
            if (enabled_)
              completeFrequency(target, targetShort, targetBackground, targetBank,
                                targetChallenges);
          }
        }

        // The two searches share the initial circle proposals. Refine their
        // shortlists separately: the protected search reserves places for seeds
        // in the target momentum, pitch and impact-parameter ranges.
        output.legacy = legacy.finishSeeds(input, std::move(legacyBank),
                                           std::move(legacyChallenges), step, prepared);
        if (enabled_)
          output.protectedBank = target.finishSeeds(input, std::move(targetBank),
                                                    std::move(targetChallenges), step, prepared);
        return output;
      }
    };

    // Optionally require a usable calorimeter cluster for the protected bank.
    class CaloGuardSeeder {
      Config config_;
      bool requested_, audit_, skip_, require_;

    public:
      explicit CaloGuardSeeder(Config c = Config{}, bool protectedEnabled = false,
                               bool protectedAudit = true, bool skipImpossibleHitSupport = false,
                               bool protectedRequireCalo = false) :
          config_(std::move(c)), requested_(protectedEnabled), audit_(protectedAudit),
          skip_(skipImpossibleHitSupport), require_(protectedRequireCalo) {}

      DualResult seed(std::vector<Hit> input, std::optional<Hit> calo = std::nullopt) {
        // A calorimeter position can constrain the fit only if its transverse covariance is invertible.
        bool usable = calo.has_value();
        if (usable) {
          double a, b, c;
          usable = detail::inverse(*calo, 0, a, b, c);
        }

        const bool enabled = requested_ && (!require_ || usable);
        // Keep the shared coarse scan when only the calorimeter requirement disables
        // the protected bank. In that case only the default bank is scored and refined.
        const bool useSharedScan = requested_ && require_ && !usable;

        auto config = config_;
        config.skipImpossibleSupport = skip_;
        auto result =
            DualSeeder(config, enabled, audit_, useSharedScan).seed(std::move(input), calo);

        result.protectedRequested = requested_;
        result.requireCalo = require_;
        result.usableCalo = usable;
        result.supportPrecheckEnabled = skip_;
        return result;
      }
    };

  } // namespace jointHelix

} // namespace mu2e

#endif
