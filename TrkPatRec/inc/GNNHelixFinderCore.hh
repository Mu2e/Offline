#ifndef TrkPatRec_GNNHelixFinderCore_hh
#define TrkPatRec_GNNHelixFinderCore_hh
///////////////////////////////////////////////////////////////////////////////
// GNNHelixFinderCore: art-independent core of the machine-learning helix finder (see GNNHelixFinder_module.cc).
//   buildGraph       : per-time-cluster graph (node / edge features, edge cuts)
//   forward          : interaction-network forward pass (Linear + LayerNorm + ReLU, scatter-add)
//   buildCandidates  : edge-score threshold + union-find
//   fitHelix         : circle fit (Kasa + Gauss-Newton) and phi-z fit with 2pi resolution, optional target refit
//   mergeCandidates / growCandidates : fragment merging and far-fragment recovery with seed fits
// The network weights, graph configuration and default thresholds are read from a text file
// (loadNetwork, format documented in GNNHelixFinder_module.cc). No external ML library is needed;
// arrays are contiguous floats and scratch buffers are reused between calls (Workspace).
///////////////////////////////////////////////////////////////////////////////
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "cetlib_except/exception.h"

// Run-time AVX2 dispatch of the hot loops where the compiler supports it (GCC on x86-64). The clones use the same
// IEEE arithmetic (no FMA contraction is enabled), so results do not depend on the CPU the job lands on.
#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__) && defined(__linux__)
#define GNN_TARGET_CLONES __attribute__((target_clones("avx2", "default")))
#else
#define GNN_TARGET_CLONES
#endif

namespace mu2e {
namespace gnnhelix {

#define GNN_INL inline __attribute__((always_inline))

  // ------------------------------------------------------------------ configuration
  struct GraphConfig {
    int max_dplane = 3;
    double tau = 30., phimax = 1.2;
    int bkg_bit = 6;
    double pos_scale = 700., z_scale = 1500., t_scale = 30., edep_scale = 0.004, ures_scale = 20., vres_scale = 3.;
    double dz_scale = 300., dr_scale = 300., kappa_scale = 300., dz_clamp = 20.;
  };
  static constexpr int NNODEF = 14, NEDGEF = 7;

  struct FitConfig {
    int min_hits = 6;
    double target_sigma = 0.;  // <= 0: no (0,0) pseudo-point
    int n_gn = 3;
    double zphi_sigma_cut = 3., min_sigma = 1., outlier_pull = 4., max_slope = 0.02;
    // target refit: if the seed fit fails or |d0| > target_refit_d0 the helix is refitted with a (0,0) pseudo-point of
    // sigma target_refit_sigma; the refit is kept if both chi2/ndf are below target_refit_chi2 and it uses at least
    // (seed-fit hits - target_refit_max_loss) combo hits. d0 <= 0: off
    double target_refit_d0 = 0., target_refit_sigma = 30., target_refit_chi2 = 3.;
    int target_refit_max_loss = 0;
  };

  struct TrackConfig {
    double thr = 0.5, node_thr = -1.;  // edge score threshold; node score threshold (< 0: off)
    int min_hits = 6, min_frag = 3;
    double merge_chi2 = 12., merge_min_used_frac = 0.85, merge_target_sigma = 100.;
    FitConfig fit;
    // Optional second pass behind the merge (far-fragment recovery). Every baseline candidate and every
    // fragment of >= seed_min hits is fitted (target pseudo-point sigma_target), all cluster hits with circle pull < kc, phi-z pull < kz and
    // |t - median seed t| < tw are attached, up to iters times; the grown candidate is accepted if it has >= min_hits hits and the fit passes
    // chi_xy / chi_zp / used_frac. A grown candidate sharing >= overlap of its hits with a larger one is dropped and supersedes the baseline
    // candidates it contains. All cuts of the pass are in this struct.
    struct Grow {
      bool on = false;
      int seed_min = 3, min_hits = 6, iters = 2;
      double kc = 3., kz = 3., tw = 40., chi_xy = 5., chi_zp = 5., used_frac = 0.8, overlap = 0.5, sigma_target = 100.;
      int new_min_hits = 0;                  // stricter cuts for grown candidates that contain no baseline candidate (<= 0: as min_hits / chi_xy / chi_zp)
      double new_chi_xy = 0., new_chi_zp = 0.;
    } grow;
  };

  // ------------------------------------------------------------------ inputs / graph
  struct HitIn {  // one combo hit
    float x, y, z, t, edep, ures, vres, ux, uy;
    int nsh, plane, face;
    bool bkg;
  };

  struct Graph {
    int n = 0, ne = 0;
    std::vector<float> x;                  // n * NNODEF
    std::vector<int> ei, ej;               // edge endpoints (oriented low -> high (plane, face))
    std::vector<float> ea;                 // ne * NEDGEF
    // raw node arrays used by the fits (float32)
    std::vector<float> rx, ry, rz, rux, ruy, rures, rvres, rt;
  };

  inline double wrap(double a) {
    double m = std::fmod(a + M_PI, 2. * M_PI);
    if (m != 0. && m < 0.) m += 2. * M_PI;
    return m - M_PI;
  }

  inline void buildGraph(const HitIn* h, int n, double t0, const GraphConfig& c, Graph& g) {
    g.n = n; g.ne = 0;
    g.x.assign((size_t)n * NNODEF, 0.f);
    g.ei.clear(); g.ej.clear(); g.ea.clear();
    g.rt.resize(n); g.rx.resize(n); g.ry.resize(n); g.rz.resize(n); g.rux.resize(n); g.ruy.resize(n); g.rures.resize(n); g.rvres.resize(n);
    std::vector<double> phi(n), rr(n);
    for (int i = 0; i < n; ++i) {
      const double x = h[i].x, y = h[i].y, z = h[i].z;
      const double r = std::hypot(x, y), p = std::atan2(y, x);
      phi[i] = p; rr[i] = r;
      float* f = &g.x[(size_t)i * NNODEF];
      f[0] = x / c.pos_scale; f[1] = y / c.pos_scale; f[2] = z / c.z_scale; f[3] = r / c.pos_scale;
      f[4] = std::cos(p); f[5] = std::sin(p);
      f[6] = ((double)h[i].t - t0) / c.t_scale;
      f[7] = h[i].edep / c.edep_scale; f[8] = h[i].nsh / 2.;
      f[9] = h[i].ures / c.ures_scale; f[10] = h[i].vres / c.vres_scale;
      f[11] = h[i].ux; f[12] = h[i].uy; f[13] = (c.bkg_bit >= 0 && h[i].bkg) ? 1.f : 0.f;
      g.rt[i] = h[i].t; g.rx[i] = h[i].x; g.ry[i] = h[i].y; g.rz[i] = h[i].z; g.rux[i] = h[i].ux; g.ruy[i] = h[i].uy;
      g.rures[i] = h[i].ures; g.rvres[i] = h[i].vres;
    }
    for (int a = 0; a < n; ++a) {
      for (int b = a + 1; b < n; ++b) {
        const int dpl = std::abs(h[b].plane - h[a].plane);
        const bool m = (dpl > 0 && dpl <= c.max_dplane) || (dpl == 0 && h[a].face != h[b].face);
        if (!m) continue;
        int i = a, j = b;
        if (h[i].plane * 2 + h[i].face > h[j].plane * 2 + h[j].face) std::swap(i, j);
        const double dt = (double)h[j].t - (double)h[i].t;
        const double dphi = wrap(phi[j] - phi[i]);
        if (!(std::fabs(dt) < c.tau && std::fabs(dphi) < c.phimax)) continue;
        const double dz = (double)(h[j].z - h[i].z);  // float32 subtraction
        const double dr = rr[j] - rr[i];
        const double dzc = std::fabs(dz) < c.dz_clamp ? (dz >= 0 ? c.dz_clamp : -c.dz_clamp) : dz;
        const double x1 = h[i].x, y1 = h[i].y, x2 = h[j].x, y2 = h[j].y;
        const double cross = x1 * y2 - x2 * y1;
        const double d01 = std::hypot(x1, y1), d02 = std::hypot(x2, y2), d12 = std::hypot(x2 - x1, y2 - y1);
        const double den = d01 * d02 * d12;
        const double kappa = den > 1e-6 ? 2. * cross / std::max(den, 1e-6) : 0.;
        const double dphic = 2. * std::asin(std::min(1., std::max(-1., 0.5 * kappa * d12)));
        auto clip = [](double v) { return std::min(5., std::max(-5., v)); };
        g.ei.push_back(i); g.ej.push_back(j);
        g.ea.push_back(dz / c.dz_scale); g.ea.push_back(dphi / c.phimax); g.ea.push_back(dr / c.dr_scale);
        g.ea.push_back(dt / c.tau); g.ea.push_back(clip(dphi / dzc * 200.));
        g.ea.push_back(clip(kappa * c.kappa_scale)); g.ea.push_back(clip(dphic / dzc * 200.));
      }
    }
    g.ne = (int)g.ei.size();
  }

  // ------------------------------------------------------------------ network
  struct Layer {
    int in = 0, out = 0;
    std::vector<float> W, b;     // W [out][in]
    std::vector<float> WT;       // transposed [in][out]: vectorisable accumulation over the outputs
    bool ln = false, relu = false;
    std::vector<float> g, be;    // LayerNorm weight / bias
  };
  using Mlp = std::vector<Layer>;

  struct Network {
    int hidden = 0, n_iter = 0;
    Mlp node_enc, edge_enc, node_head, edge_head;
    std::vector<Mlp> edge_up, node_up;
    GraphConfig gc;
    TrackConfig tc;
  };

  struct Workspace {
    std::vector<float> h, e, ps, pd, asrc, adst, tmp, tmp2, tmp3, es, ns;
    bool nodeScores = true;   // compute the node scores ns (only needed when the node threshold is on)
  };

  inline void layerPost(const Layer& L, float* v) {
    const int n = L.out;
    if (L.ln) {
      double m = 0, s = 0;
      for (int k = 0; k < n; ++k) m += v[k];
      m /= n;
      for (int k = 0; k < n; ++k) s += (v[k] - m) * (v[k] - m);
      const double inv = 1. / std::sqrt(s / n + 1e-5);
      for (int k = 0; k < n; ++k) v[k] = (float)((v[k] - m) * inv) * L.g[k] + L.be[k];
    }
    if (L.relu) for (int k = 0; k < n; ++k) v[k] = v[k] > 0.f ? v[k] : 0.f;
  }
  inline void linear(const Layer& L, const float* in, float* out) {
    const int no = L.out;
    for (int o = 0; o < no; ++o) out[o] = L.b[o];
    for (int k = 0; k < L.in; ++k) {
      const float a = in[k];
      const float* w = &L.WT[(size_t)k * no];
      for (int o = 0; o < no; ++o) out[o] += a * w[o];
    }
  }
  // full MLP on one row; out must not alias in; tmp needs >= max width
  inline void applyMlp(const Mlp& m, const float* in, float* out, float* tmp) {
    const float* cur = in;
    for (size_t l = 0; l < m.size(); ++l) {
      float* dst = (l + 1 == m.size()) ? out : (l % 2 == 0 ? tmp : out);
      linear(m[l], cur, dst);
      layerPost(m[l], dst);
      cur = dst;
    }
  }

  // forward: edge scores (sigmoid) and node scores (sigmoid)
  inline void forwardRef(const Network& net, const Graph& g, Workspace& w) {
    const int H = net.hidden, N = g.n, E = g.ne;
    w.h.assign((size_t)N * H, 0.f); w.e.assign((size_t)E * H, 0.f);
    w.ps.resize((size_t)N * H); w.pd.resize((size_t)N * H);
    w.asrc.resize((size_t)N * H); w.adst.resize((size_t)N * H);
    w.tmp.resize(4 * H); w.tmp2.resize(4 * H); w.tmp3.resize(4 * H);
    w.es.resize(E); w.ns.resize(N);
    float* t1 = w.tmp.data(); float* t2 = w.tmp2.data(); float* t3 = w.tmp3.data();
    for (int i = 0; i < N; ++i) applyMlp(net.node_enc, &g.x[(size_t)i * NNODEF], &w.h[(size_t)i * H], t1);
    for (int k = 0; k < E; ++k) applyMlp(net.edge_enc, &g.ea[(size_t)k * NEDGEF], &w.e[(size_t)k * H], t1);
    // first layer of a (3H -> H) edge MLP on cat[h_src, h_dst, e] = Ws h_src + Wd h_dst + We e + b
    auto proj = [&](const Layer& L) {
      for (int i = 0; i < N; ++i) {
        const float* hi = &w.h[(size_t)i * H];
        float* pa = &w.ps[(size_t)i * H]; float* pb = &w.pd[(size_t)i * H];
        for (int o = 0; o < L.out; ++o) { pa[o] = 0.f; pb[o] = 0.f; }
        for (int k = 0; k < H; ++k) {
          const float a = hi[k];
          const float* wa = &L.WT[(size_t)k * L.out]; const float* wb = &L.WT[(size_t)(H + k) * L.out];
          for (int o = 0; o < L.out; ++o) { pa[o] += a * wa[o]; pb[o] += a * wb[o]; }
        }
      }
    };
    auto edgeFirst = [&](const Layer& L, int k, float* out) {  // out[H] = layer-0 pre-activation, post-processed
      const float* ek = &w.e[(size_t)k * H];
      const float* ps = &w.ps[(size_t)g.ei[k] * H];
      const float* pd = &w.pd[(size_t)g.ej[k] * H];
      for (int o = 0; o < L.out; ++o) out[o] = L.b[o] + ps[o] + pd[o];
      for (int q = 0; q < H; ++q) {
        const float a = ek[q];
        const float* wr = &L.WT[(size_t)(2 * H + q) * L.out];
        for (int o = 0; o < L.out; ++o) out[o] += a * wr[o];
      }
      layerPost(L, out);
    };
    // remaining layers (index 1..) of an MLP on a H vector in `cur` -> `out`
    auto rest = [&](const Mlp& m, float* cur, float* out, float* tmp) {
      const float* c = cur;
      for (size_t l = 1; l < m.size(); ++l) {
        float* dst = (l + 1 == m.size()) ? out : tmp;
        linear(m[l], c, dst); layerPost(m[l], dst); c = dst;
      }
    };
    for (int it = 0; it < net.n_iter; ++it) {
      proj(net.edge_up[it][0]);
      for (int k = 0; k < E; ++k) {
        edgeFirst(net.edge_up[it][0], k, t1);
        rest(net.edge_up[it], t1, t2, t3);
        float* ek = &w.e[(size_t)k * H];
        for (int q = 0; q < H; ++q) ek[q] += t2[q];
      }
      std::fill(w.asrc.begin(), w.asrc.end(), 0.f); std::fill(w.adst.begin(), w.adst.end(), 0.f);
      for (int k = 0; k < E; ++k) {
        const float* ek = &w.e[(size_t)k * H];
        float* as = &w.asrc[(size_t)g.ei[k] * H]; float* ad = &w.adst[(size_t)g.ej[k] * H];
        for (int q = 0; q < H; ++q) { as[q] += ek[q]; ad[q] += ek[q]; }
      }
      std::vector<float> catv(3 * H), outv(H), tmpv(H);
      for (int i = 0; i < N; ++i) {
        std::copy_n(&w.h[(size_t)i * H], H, catv.begin());
        std::copy_n(&w.asrc[(size_t)i * H], H, catv.begin() + H);
        std::copy_n(&w.adst[(size_t)i * H], H, catv.begin() + 2 * H);
        applyMlp(net.node_up[it], catv.data(), outv.data(), tmpv.data());
        float* hi = &w.h[(size_t)i * H];
        for (int q = 0; q < H; ++q) hi[q] += outv[q];
      }
    }
    proj(net.edge_head[0]);
    for (int k = 0; k < E; ++k) {
      edgeFirst(net.edge_head[0], k, t1);
      float lo;
      linear(net.edge_head[1], t1, &lo);
      w.es[k] = 1.f / (1.f + std::exp(-lo));
    }
    for (int i = 0; i < N; ++i) {
      applyMlp(net.node_head, &w.h[(size_t)i * H], t2, t1);
      w.ns[i] = 1.f / (1.f + std::exp(-t2[0]));
    }
  }

  // ---- fast path for compile-time hidden width H. Same arithmetic and accumulation order per output element as forwardRef,
  // organised for speed (whole-graph layers, two rows per weight pass, vector register accumulators).
  namespace fwd_plain {
  // ---- fast path for compile-time hidden width H. Same arithmetic and accumulation order per output element as forwardRef
  // (so bit-identical with it), but organised for speed: whole-graph (batched) layers, two rows per weight
  // pass (8 independent accumulator chains instead of 4), fixed-size register accumulators, no per-row allocation.
  template <int H>
  GNN_INL void layerPostT(const Layer& L, float* v) {
    if (L.ln) {
      // mean and variance in double with 4 interleaved partial sums (the sequential sum is a latency chain); differs from the
      // strictly sequential double sum at the 1e-16 level, i.e. only a float rounding flip with probability ~1e-9 per element
      double m4[4] = {0, 0, 0, 0}, s4[4] = {0, 0, 0, 0};
      for (int k = 0; k < H; k += 4) for (int j = 0; j < 4; ++j) m4[j] += v[k + j];
      const double m = ((m4[0] + m4[1]) + (m4[2] + m4[3])) / H;
      for (int k = 0; k < H; k += 4) for (int j = 0; j < 4; ++j) s4[j] += (v[k + j] - m) * (v[k + j] - m);
      const double s = (s4[0] + s4[1]) + (s4[2] + s4[3]);
      const double inv = 1. / std::sqrt(s / H + 1e-5);
      for (int k = 0; k < H; ++k) v[k] = (float)((v[k] - m) * inv) * L.g[k] + L.be[k];
    }
    if (L.relu) for (int k = 0; k < H; ++k) v[k] = v[k] > 0.f ? v[k] : 0.f;
  }
  // out[r][o] += sum_k in[r*ldin + k] * WT[k*H + o] for r < R (k ascending); out is R x H and holds the initial values.
  // Accumulators are explicit 8-float vectors (GCC keeps arrays of vector types in registers; plain float arrays spill).
  typedef float v8f __attribute__((vector_size(32), aligned(4)));
  template <int H>
  GNN_INL void mulAdd(const v8f& a, const v8f& b, v8f& acc) {  // acc += a * b
    acc = a * b + acc;
  }
  template <int H>
  GNN_INL void accumBatch(const float* WT, const float* in, int ldin, int K, int R, float* out) {
    static_assert(H % 8 == 0);
    constexpr int NV = H / 8;
    int r = 0;
    for (; r + 2 <= R; r += 2) {
      v8f a0[NV], a1[NV];
      for (int v = 0; v < NV; ++v) { a0[v] = *reinterpret_cast<const v8f*>(out + (size_t)r * H + 8 * v); a1[v] = *reinterpret_cast<const v8f*>(out + (size_t)(r + 1) * H + 8 * v); }
      const float* x0 = in + (size_t)r * ldin; const float* x1 = x0 + ldin;
      for (int k = 0; k < K; ++k) {
        const float c0s = x0[k], c1s = x1[k];
        const v8f c0 = {c0s, c0s, c0s, c0s, c0s, c0s, c0s, c0s}, c1 = {c1s, c1s, c1s, c1s, c1s, c1s, c1s, c1s};
        const float* w = WT + (size_t)k * H;
#pragma GCC unroll 8
        for (int v = 0; v < NV; ++v) {
          const v8f wv = *reinterpret_cast<const v8f*>(w + 8 * v);
          mulAdd<H>(c0, wv, a0[v]); mulAdd<H>(c1, wv, a1[v]);
        }
      }
      for (int v = 0; v < NV; ++v) { *reinterpret_cast<v8f*>(out + (size_t)r * H + 8 * v) = a0[v]; *reinterpret_cast<v8f*>(out + (size_t)(r + 1) * H + 8 * v) = a1[v]; }
    }
    for (; r < R; ++r) {
      v8f a0[NV];
      for (int v = 0; v < NV; ++v) a0[v] = *reinterpret_cast<const v8f*>(out + (size_t)r * H + 8 * v);
      const float* x0 = in + (size_t)r * ldin;
      for (int k = 0; k < K; ++k) {
        const float c0s = x0[k];
        const v8f c0 = {c0s, c0s, c0s, c0s, c0s, c0s, c0s, c0s};
        const float* w = WT + (size_t)k * H;
#pragma GCC unroll 8
        for (int v = 0; v < NV; ++v) { const v8f wv = *reinterpret_cast<const v8f*>(w + 8 * v); mulAdd<H>(c0, wv, a0[v]); }
      }
      for (int v = 0; v < NV; ++v) *reinterpret_cast<v8f*>(out + (size_t)r * H + 8 * v) = a0[v];
    }
  }
  template <int H>
  GNN_INL void fillBias(const Layer& L, int R, float* out) {
    for (int r = 0; r < R; ++r) for (int o = 0; o < H; ++o) out[(size_t)r * H + o] = L.b[o];
  }
  template <int H>
  GNN_INL void postBatch(const Layer& L, int R, float* out) {
    if (L.ln || L.relu) for (int r = 0; r < R; ++r) layerPostT<H>(L, out + (size_t)r * H);
  }

  template <int H>
  GNN_INL void forwardBody(const Network& net, const Graph& g, Workspace& w) {
    const int N = g.n, E = g.ne, M = std::max(N, E);
    w.h.resize((size_t)N * H); w.e.resize((size_t)E * H);
    w.ps.resize((size_t)N * H); w.pd.resize((size_t)N * H);
    w.asrc.resize((size_t)N * H); w.adst.resize((size_t)N * H);
    w.tmp.resize((size_t)M * H); w.tmp2.resize((size_t)M * H);
    w.es.resize(E); w.ns.resize(N);
    float* const h = w.h.data(); float* const e = w.e.data(); float* const ps = w.ps.data(); float* const pd = w.pd.data();
    float* const T1 = w.tmp.data(); float* const T2 = w.tmp2.data();
    const int* const ei = g.ei.data(); const int* const ej = g.ej.data();
    // encoders
    {
      const Mlp& m = net.node_enc;
      fillBias<H>(m[0], N, T1); accumBatch<H>(m[0].WT.data(), g.x.data(), NNODEF, NNODEF, N, T1); postBatch<H>(m[0], N, T1);
      fillBias<H>(m[1], N, h); accumBatch<H>(m[1].WT.data(), T1, H, H, N, h); postBatch<H>(m[1], N, h);
    }
    {
      const Mlp& m = net.edge_enc;
      fillBias<H>(m[0], E, T1); accumBatch<H>(m[0].WT.data(), g.ea.data(), NEDGEF, NEDGEF, E, T1); postBatch<H>(m[0], E, T1);
      fillBias<H>(m[1], E, e); accumBatch<H>(m[1].WT.data(), T1, H, H, E, e); postBatch<H>(m[1], E, e);
    }
    // ps = Ws h_src, pd = Wd h_dst: the h-dependent parts of the first layer of a 3H -> H edge MLP on cat[h_src, h_dst, e]
    auto proj = [&](const Layer& L) __attribute__((always_inline)) {
      std::fill_n(ps, (size_t)N * H, 0.f); std::fill_n(pd, (size_t)N * H, 0.f);
      accumBatch<H>(L.WT.data(), h, H, H, N, ps);
      accumBatch<H>(L.WT.data() + (size_t)H * H, h, H, H, N, pd);
    };
    // T1[k] = layer-0 pre-activation of edge k: bias + ps + pd, then + We e
    auto edgeFirst = [&](const Layer& L) __attribute__((always_inline)) {
      for (int k = 0; k < E; ++k) {
        const float* a = ps + (size_t)ei[k] * H; const float* b = pd + (size_t)ej[k] * H;
        for (int o = 0; o < H; ++o) T1[(size_t)k * H + o] = L.b[o] + a[o] + b[o];
      }
      accumBatch<H>(L.WT.data() + (size_t)2 * H * H, e, H, H, E, T1);
      postBatch<H>(L, E, T1);
    };
    for (int it = 0; it < net.n_iter; ++it) {
      const Mlp& eu = net.edge_up[it];
      proj(eu[0]);
      edgeFirst(eu[0]);
      fillBias<H>(eu[1], E, T2); accumBatch<H>(eu[1].WT.data(), T1, H, H, E, T2); postBatch<H>(eu[1], E, T2);
      std::fill(w.asrc.begin(), w.asrc.end(), 0.f); std::fill(w.adst.begin(), w.adst.end(), 0.f);
      for (int k = 0; k < E; ++k) {
        float* ek = e + (size_t)k * H; const float* t2 = T2 + (size_t)k * H;
        float* as = &w.asrc[(size_t)ei[k] * H]; float* ad = &w.adst[(size_t)ej[k] * H];
        for (int q = 0; q < H; ++q) { ek[q] += t2[q]; as[q] += ek[q]; ad[q] += ek[q]; }
      }
      const Mlp& nu = net.node_up[it];
      fillBias<H>(nu[0], N, T1);
      accumBatch<H>(nu[0].WT.data(), h, H, H, N, T1);
      accumBatch<H>(nu[0].WT.data() + (size_t)H * H, w.asrc.data(), H, H, N, T1);
      accumBatch<H>(nu[0].WT.data() + (size_t)2 * H * H, w.adst.data(), H, H, N, T1);
      postBatch<H>(nu[0], N, T1);
      fillBias<H>(nu[1], N, T2); accumBatch<H>(nu[1].WT.data(), T1, H, H, N, T2); postBatch<H>(nu[1], N, T2);
      for (size_t q = 0; q < (size_t)N * H; ++q) h[q] += T2[q];
    }
    proj(net.edge_head[0]);
    edgeFirst(net.edge_head[0]);
    {
      const Layer& L = net.edge_head[1];
      for (int k = 0; k < E; ++k) {
        const float* t1 = T1 + (size_t)k * H;
        float lo = L.b[0];
        for (int q = 0; q < H; ++q) lo += t1[q] * L.WT[q];
        w.es[k] = 1.f / (1.f + std::exp(-lo));
      }
    }
    if (w.nodeScores) {
      fillBias<H>(net.node_head[0], N, T1); accumBatch<H>(net.node_head[0].WT.data(), h, H, H, N, T1); postBatch<H>(net.node_head[0], N, T1);
      const Layer& L = net.node_head[1];
      for (int i = 0; i < N; ++i) {
        const float* t1 = T1 + (size_t)i * H;
        float lo = L.b[0];
        for (int q = 0; q < H; ++q) lo += t1[q] * L.WT[q];
        w.ns[i] = 1.f / (1.f + std::exp(-lo));
      }
    }
  }

  // entry point of this namespace's kernels
  template <int H>
  GNN_TARGET_CLONES inline void forwardT(const Network& net, const Graph& g, Workspace& w) { forwardBody<H>(net, g, w); }
  }

  inline void forward(const Network& net, const Graph& g, Workspace& w) {
    if (net.hidden == 32) fwd_plain::forwardT<32>(net, g, w);
    else if (net.hidden == 64) fwd_plain::forwardT<64>(net, g, w);
    else forwardRef(net, g, w);
  }

  // ------------------------------------------------------------------ weights file
  inline Network loadNetworkImpl(const std::string& fname) {
    auto fail = [&](const std::string& m) {
      throw cet::exception("RECO") << m << " (weights file " << fname << ")";
    };
    std::ifstream in(fname);
    if (!in) fail("GNNHelixFinder: cannot open weights file " + fname);
    std::string line;
    std::map<std::string, std::vector<float>> T;
    std::map<std::string, std::vector<int>> Tshape;
    std::map<std::string, std::map<std::string, std::string>> kv;
    std::vector<std::string> nf, ef;
    bool first = true;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ls(line);
      std::string key; ls >> key;
      if (first) { if (key != "HELIXML_IN")  /* format identifier of the weights file, unrelated to the module name */ fail("GNNHelixFinder: bad weights file header"); first = false; continue; }
      if (key == "model" || key == "graph" || key == "tracking") {
        std::string k, v; while (ls >> k >> v) kv[key][k] = v;
      } else if (key == "node_features") { std::string s; while (ls >> s) nf.push_back(s);
      } else if (key == "edge_features") { std::string s; while (ls >> s) ef.push_back(s);
      } else if (key == "tensor") {
        std::string name; int nd = 0;
        if (!(ls >> name >> nd) || nd < 1 || nd > 2) fail("GNNHelixFinder: bad tensor header line: " + line);
        std::vector<int> sh(nd); size_t tot = 1;
        for (int d = 0; d < nd; ++d) {
          if (!(ls >> sh[d]) || sh[d] < 1) fail("GNNHelixFinder: bad tensor shape: " + line);
          tot *= sh[d];
        }
        std::vector<float> v; v.reserve(tot);
        while (v.size() < tot && std::getline(in, line)) { std::istringstream vs(line); float f; while (vs >> f) v.push_back(f); }
        if (v.size() != tot) fail("GNNHelixFinder: truncated tensor " + name);
        T[name] = std::move(v); Tshape[name] = sh;
      }
    }
    static const std::vector<std::string> NF = {"x", "y", "z", "r", "cosphi", "sinphi", "dt", "edep", "nsh", "ures", "vres", "ux", "uy", "bkg"};
    static const std::vector<std::string> EF = {"dz", "dphi", "dr", "dt", "dphi_dz", "kappa", "dphic_dz"};
    if (nf != NF || ef != EF) fail("GNNHelixFinder: weights file feature list differs from the C++ implementation");
    auto& M = kv["model"];
    if (M["kind"] != "in" || std::stoi(M["n_node"]) != NNODEF || std::stoi(M["n_edge"]) != NEDGEF)
      fail("GNNHelixFinder: unsupported model in weights file");
    Network net;
    net.hidden = std::stoi(M["hidden"]); net.n_iter = std::stoi(M["n_iter"]);
    const int nl = std::stoi(M["layers"]); const bool useLN = std::stoi(M["layernorm"]) != 0;
    auto build = [&](const std::string& pre, bool ln, bool outAct) {
      Mlp m; int idx = 0;
      for (int l = 0; l < nl; ++l) {
        Layer L; const bool last = l == nl - 1;
        const std::string b = pre + "." + std::to_string(idx++) + ".";
        L.W = T.at(b + "weight"); L.b = T.at(b + "bias");
        const auto& ws = Tshape.at(b + "weight");
        if (ws.size() != 2) fail("GNNHelixFinder: weights file tensor " + b + "weight is not 2-dimensional");
        L.out = ws[0]; L.in = ws[1];
        L.WT.resize(L.W.size());
        for (int o = 0; o < L.out; ++o) for (int k = 0; k < L.in; ++k) L.WT[(size_t)k * L.out + o] = L.W[(size_t)o * L.in + k];
        if (!last || outAct) {
          if (ln) { const std::string c = pre + "." + std::to_string(idx++) + "."; L.ln = true; L.g = T.at(c + "weight"); L.be = T.at(c + "bias"); }
          L.relu = true; ++idx;
        }
        m.push_back(std::move(L));
      }
      return m;
    };
    net.node_enc = build("node_enc", useLN, true);
    net.edge_enc = build("edge_enc", useLN, true);
    for (int k = 0; k < net.n_iter; ++k) {
      net.edge_up.push_back(build("edge_up." + std::to_string(k), useLN, false));
      net.node_up.push_back(build("node_up." + std::to_string(k), useLN, false));
    }
    net.edge_head = build("edge_head", false, false);
    net.node_head = build("node_head", false, false);
    if (nl != 2) fail("GNNHelixFinder: only 2-layer MLPs are implemented");
    // every layer must match the widths the kernels assume
    auto expect = [&](const Mlp& m, int in0, int outLast, const std::string& pre) {
      int nin = in0;
      for (size_t l = 0; l < m.size(); ++l) {
        const Layer& L = m[l];
        const int nout = (l + 1 == m.size()) ? outLast : net.hidden;
        const bool ok = L.in == nin && L.out == nout && (int)L.b.size() == nout && (int)L.W.size() == nin * nout &&
                        (!L.ln || ((int)L.g.size() == nout && (int)L.be.size() == nout));
        if (!ok)
          fail("GNNHelixFinder: weights file layer " + pre + "[" + std::to_string(l) + "] is " + std::to_string(L.out) + "x" +
               std::to_string(L.in) + ", expected " + std::to_string(nout) + "x" + std::to_string(nin));
        nin = nout;
      }
    };
    const int Hd = net.hidden;
    expect(net.node_enc, NNODEF, Hd, "node_enc"); expect(net.edge_enc, NEDGEF, Hd, "edge_enc");
    for (int k = 0; k < net.n_iter; ++k) {
      expect(net.edge_up[k], 3 * Hd, Hd, "edge_up." + std::to_string(k));
      expect(net.node_up[k], 3 * Hd, Hd, "node_up." + std::to_string(k));
    }
    expect(net.edge_head, 3 * Hd, 1, "edge_head"); expect(net.node_head, Hd, 1, "node_head");
    auto& G = kv["graph"];
    auto gd = [&](const char* k) { return std::stod(G.at(k)); };
    GraphConfig& c = net.gc;
    c.max_dplane = std::stoi(G.at("max_dplane")); c.tau = gd("tau"); c.phimax = gd("phimax"); c.bkg_bit = std::stoi(G.at("bkg_bit"));
    c.pos_scale = gd("pos_scale"); c.z_scale = gd("z_scale"); c.t_scale = gd("t_scale"); c.edep_scale = gd("edep_scale");
    c.ures_scale = gd("ures_scale"); c.vres_scale = gd("vres_scale"); c.dz_scale = gd("dz_scale"); c.dr_scale = gd("dr_scale");
    c.kappa_scale = gd("kappa_scale"); c.dz_clamp = gd("dz_clamp");
    auto& K = kv["tracking"];
    auto kd = [&](const char* k) { return std::stod(K.at(k)); };
    TrackConfig& t = net.tc;
    t.thr = kd("thr"); t.node_thr = kd("node_thr"); t.min_hits = (int)kd("min_hits"); t.min_frag = (int)kd("min_frag");
    t.merge_chi2 = kd("merge_chi2"); t.merge_min_used_frac = kd("merge_min_used_frac"); t.merge_target_sigma = kd("merge_target_sigma");
    t.fit.min_hits = t.min_hits; t.fit.target_sigma = kd("target_sigma"); t.fit.n_gn = (int)kd("n_gn");
    t.fit.zphi_sigma_cut = kd("zphi_sigma_cut"); t.fit.min_sigma = kd("min_sigma"); t.fit.outlier_pull = kd("outlier_pull");
    t.fit.max_slope = kd("max_slope");
    return net;
  }

  // Loads and validates the weights file; throws cet::exception (naming the file) on any inconsistency.
  inline Network loadNetwork(const std::string& fname) {
    try {
      return loadNetworkImpl(fname);
    } catch (const std::logic_error& e) {  // missing key (map::at) or unparsable number (stoi/stod)
      throw cet::exception("RECO") << "GNNHelixFinder: malformed weights file " << fname << ": " << e.what();
    }
  }

  // ------------------------------------------------------------------ fits
  struct HelixFit {
    bool ok = false;
    double R = 0, xc = 0, yc = 0, lam = 0, fz0 = 0, d0 = 0, chi2xy = 0, chi2zphi = 0;
    int nused = 0, nhits = 0;
    bool target_refit = false;
    std::vector<char> used;
  };

  struct Candidate {
    std::vector<int> nodes;  // ascending
    double score = 1.;
    bool hasFit = false;
    HelixFit fit;
  };

  // hit arrays of a fit (gathered subset)
  struct Pts {
    std::vector<double> x, y, z;
    std::vector<float> ux, uy, ures, vres;
    void clear() { x.clear(); y.clear(); z.clear(); ux.clear(); uy.clear(); ures.clear(); vres.clear(); }
    size_t size() const { return x.size(); }
  };

  inline double hitErr2(double x, double y, float ux, float uy, float ures, float vres, double xc, double yc, double min_sigma) {
    const double dx = x - xc, dy = y - yc;
    const double vx = -(double)uy, vy = (double)ux;
    const double dn = dx * vx + dy * vy;
    const double cos2 = dn * dn / std::max(dx * dx + dy * dy, 1e-12);
    const double u2 = (double)(ures * ures), v2 = (double)(vres * vres);  // float32 squares as numpy
    return std::max(u2 * (1. - cos2) + v2 * cos2, min_sigma * min_sigma);
  }
  inline double hitCos2(double x, double y, float ux, float uy, double xc, double yc) {
    const double dx = x - xc, dy = y - yc;
    const double dn = dx * -(double)uy + dy * (double)ux;
    return dn * dn / std::max(dx * dx + dy * dy, 1e-12);
  }

  inline bool kasa(const std::vector<double>& x, const std::vector<double>& y, const std::vector<double>& w, double& xc, double& yc, double& R) {
    const size_t n = x.size();
    double sw = 0, mx = 0, my = 0;
    for (size_t i = 0; i < n; ++i) { sw += w[i]; mx += w[i] * x[i]; my += w[i] * y[i]; }
    mx /= sw; my /= sw;
    double suu = 0, svv = 0, suv = 0, suuu = 0, svvv = 0, suvv = 0, svuu = 0;
    for (size_t i = 0; i < n; ++i) {
      const double u = x[i] - mx, v = y[i] - my, wi = w[i];
      suu += wi * u * u; svv += wi * v * v; suv += wi * u * v;
      suuu += wi * u * u * u; svvv += wi * v * v * v; suvv += wi * u * v * v; svuu += wi * v * u * u;
    }
    const double b0 = 0.5 * (suuu + suvv), b1 = 0.5 * (svvv + svuu);
    const double det = suu * svv - suv * suv;
    if (std::fabs(det) < 1e-9 * std::max(suu * svv, 1e-12)) return false;
    const double uc = (b0 * svv - b1 * suv) / det, vc = (suu * b1 - suv * b0) / det;
    R = std::sqrt(uc * uc + vc * vc + (suu + svv) / sw);
    xc = mx + uc; yc = my + vc;
    return true;
  }

  struct Circle { double xc = 0, yc = 0, R = 0, chi2ndf = 0; };

  // fit_circle: weighted circle fit with optional (0,0) pseudo-point
  inline bool fitCircle(const Pts& p, const FitConfig& cfg, Circle& out) {
    const size_t nr = p.size();
    const bool tgt = cfg.target_sigma > 0.;
    std::vector<double> px(p.x), py(p.y), err2(nr + (tgt ? 1 : 0)), w(nr + (tgt ? 1 : 0));
    if (tgt) { px.push_back(0.); py.push_back(0.); }
    const double ts2 = cfg.target_sigma * cfg.target_sigma;
    for (size_t i = 0; i < nr; ++i) {
      const float u2 = p.ures[i] * p.ures[i], v2 = p.vres[i] * p.vres[i];
      err2[i] = std::max((double)(0.5f * (u2 + v2)), cfg.min_sigma * cfg.min_sigma);
    }
    if (tgt) err2[nr] = ts2;
    for (size_t i = 0; i < err2.size(); ++i) w[i] = 1. / err2[i];
    double xc, yc, R;
    if (!kasa(px, py, w, xc, yc, R)) return false;
    for (int it = 0; it <= cfg.n_gn; ++it) {
      for (size_t i = 0; i < nr; ++i) err2[i] = hitErr2(p.x[i], p.y[i], p.ux[i], p.uy[i], p.ures[i], p.vres[i], xc, yc, cfg.min_sigma);
      if (tgt) err2[nr] = ts2;
      if (it == 0) {
        for (size_t i = 0; i < err2.size(); ++i) w[i] = 1. / err2[i];
        if (!kasa(px, py, w, xc, yc, R)) return false;
        continue;
      }
      double A[3][3] = {{0, 0, 0}, {0, 0, 0}, {0, 0, 0}}, b[3] = {0, 0, 0};
      for (size_t i = 0; i < px.size(); ++i) {
        const double dx = px[i] - xc, dy = py[i] - yc;
        const double d = std::max(std::hypot(dx, dy), 1e-9);
        const double res = d - R;
        const double J[3] = {-dx / d, -dy / d, -1.};
        const double wi = 1. / err2[i];
        for (int a = 0; a < 3; ++a) { b[a] += J[a] * wi * res; for (int c = 0; c < 3; ++c) A[a][c] += J[a] * wi * J[c]; }
      }
      for (int a = 0; a < 3; ++a) { A[a][a] += 1e-9; b[a] = -b[a]; }
      // solve A s = b (Gaussian elimination, partial pivoting)
      int piv[3] = {0, 1, 2}; bool sing = false;
      double M[3][4];
      for (int a = 0; a < 3; ++a) { for (int c = 0; c < 3; ++c) M[a][c] = A[a][c]; M[a][3] = b[a]; }
      for (int c = 0; c < 3 && !sing; ++c) {
        int pr = c; for (int a = c + 1; a < 3; ++a) if (std::fabs(M[a][c]) > std::fabs(M[pr][c])) pr = a;
        if (M[pr][c] == 0.) { sing = true; break; }
        if (pr != c) for (int k = 0; k < 4; ++k) std::swap(M[pr][k], M[c][k]);
        for (int a = c + 1; a < 3; ++a) { const double f = M[a][c] / M[c][c]; for (int k = c; k < 4; ++k) M[a][k] -= f * M[c][k]; }
      }
      (void)piv;
      if (sing) break;
      double s[3];
      for (int a = 2; a >= 0; --a) { double v = M[a][3]; for (int k = a + 1; k < 3; ++k) v -= M[a][k] * s[k]; s[a] = v / M[a][a]; }
      xc += s[0]; yc += s[1]; R += s[2];
      if (R <= 1.0 || R > 1e6) return false;
    }
    for (size_t i = 0; i < nr; ++i) err2[i] = hitErr2(p.x[i], p.y[i], p.ux[i], p.uy[i], p.ures[i], p.vres[i], xc, yc, cfg.min_sigma);
    if (tgt) err2[nr] = ts2;
    double chi2 = 0;
    for (size_t i = 0; i < px.size(); ++i) { const double r = std::hypot(px[i] - xc, py[i] - yc) - R; chi2 += r * r / err2[i]; }
    const double ndf = std::max<double>((double)px.size() - 3., 1.);
    out.xc = xc; out.yc = yc; out.R = R; out.chi2ndf = chi2 / ndf;
    return true;
  }

  inline double medianOf(std::vector<double> v) {
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
  }

  // approximate phase-coherence scan used by fitPhiZ: A[k] = |sum_i w_i exp(i phase_i(k))|^2 for NS slopes, the phases advanced
  // by the per-hit rotation (rr, ri) between slopes. n is a multiple of 4.
  typedef double v4d __attribute__((vector_size(32), aligned(8)));
  GNN_TARGET_CLONES inline void scanCoherence(int n, int NS, double* cr, double* ci, const double* rr,
                                                                              const double* ri, const double* ww, double* A) {
    for (int k = 0; k < NS; ++k) {
      v4d SR = {0, 0, 0, 0}, SI = {0, 0, 0, 0};
      for (int i = 0; i < n; i += 4) {
        const v4d r = *reinterpret_cast<const v4d*>(cr + i), q = *reinterpret_cast<const v4d*>(ci + i);
        const v4d a = *reinterpret_cast<const v4d*>(rr + i), b = *reinterpret_cast<const v4d*>(ri + i), w = *reinterpret_cast<const v4d*>(ww + i);
        SR += w * r; SI += w * q;
        *reinterpret_cast<v4d*>(cr + i) = r * a - q * b;
        *reinterpret_cast<v4d*>(ci + i) = r * b + q * a;
      }
      const double a = (SR[0] + SR[1]) + (SR[2] + SR[3]), b = (SI[0] + SI[1]) + (SI[2] + SI[3]);
      A[k] = a * a + b * b;
    }
  }

  struct PhiZ { double fz0 = 0, lam = 0, chi2ndf = 0; std::vector<char> inl; };

  // fit_phiz: phi = fz0 + z/lam with 2pi ambiguity resolution and outlier rejection
  inline bool fitPhiZ(const std::vector<double>& phi, const std::vector<double>& z, const std::vector<double>& sig, const FitConfig& cfg, PhiZ& out) {
    const int n = (int)z.size();
    if (n < 3) return false;
    const double zmin = *std::min_element(z.begin(), z.end()), zmax = *std::max_element(z.begin(), z.end());
    if (zmax - zmin < 50) return false;
    std::vector<int> o(n);
    for (int i = 0; i < n; ++i) o[i] = i;
    std::stable_sort(o.begin(), o.end(), [&](int a, int b) { return z[a] < z[b]; });
    std::vector<double> zs(n), ps(n), ss(n), wc(n), w(n);
    for (int i = 0; i < n; ++i) { zs[i] = z[o[i]]; ps[i] = phi[o[i]]; ss[i] = sig[o[i]]; wc[i] = 1. / std::max(ss[i], 1e-3); w[i] = wc[i] * wc[i]; }
    // slope scan of the phase coherence |sum_i wc_i exp(i (phi_i - S z_i))|, S_k = -ms + k dS. The reference value of slope k
    // is a rotation recurrence per hit, resynchronised with libm cos/sin every 64 slopes, summed over the hits in ascending
    // order. Only the position of the first maximum is used, so: (1) rank all slopes with a fast approximation (one
    // resynchronisation, hit sums in 4 interleaved partial sums, relative error ~1e-10 on the squared coherence), then
    // (2) evaluate the reference expression for every slope within 1e-7 of the approximate maximum, in ascending order with the
    // original strict '>' (first maximum wins). Identical result to evaluating all slopes with the reference expression.
    const int NS = 801;
    const double ms = cfg.max_slope, dS = 2. * ms / (NS - 1);
    std::vector<double> rrS(n), riS(n);
    for (int i = 0; i < n; ++i) { rrS[i] = std::cos(-dS * zs[i]); riS[i] = std::sin(-dS * zs[i]); }
    int kb = 0;
    {
      const int np = (n + 3) & ~3;  // padded to a multiple of 4 (padding: weight 0)
      std::vector<double> cr(np, 0.), ci(np, 0.), rr(np, 1.), ri(np, 0.), ww(np, 0.), A(NS);
      for (int i = 0; i < n; ++i) {
        const double a = ps[i] + ms * zs[i];  // slope k = 0
        cr[i] = std::cos(a); ci[i] = std::sin(a); rr[i] = rrS[i]; ri[i] = riS[i]; ww[i] = wc[i];
      }
      scanCoherence(np, NS, cr.data(), ci.data(), rr.data(), ri.data(), ww.data(), A.data());
      double amax = -1.;
      for (int k = 0; k < NS; ++k) if (A[k] > amax) amax = A[k];
      const double thr = amax * (1. - 1e-7);
      double best = -1.;
      for (int k = 0; k < NS; ++k) {
        if (!(A[k] >= thr)) continue;
        const int k0 = k - k % 64;
        const double Sk = -ms + k0 * dS;
        double sr = 0, si = 0;
        for (int i = 0; i < n; ++i) {
          const double a = ps[i] - Sk * zs[i];
          double r = std::cos(a), q = std::sin(a);
          for (int j = k0; j < k; ++j) { const double nr = r * rrS[i] - q * riS[i], ni = r * riS[i] + q * rrS[i]; r = nr; q = ni; }
          sr += wc[i] * r; si += wc[i] * q;
        }
        const double a2 = sr * sr + si * si;
        if (a2 > best) { best = a2; kb = k; }
      }
    }
    const double s0 = -ms + kb * dS;
    double slope = 0, icpt = 0, bestA = -1;
    {
      // 61-slope refinement around the scan maximum. The exact coherence (libm cos/sin per hit and slope) is only needed for
      // the winner: first rank all 61 slopes with a cheap rotation recurrence (relative error ~1e-13 on the squared
      // coherence), then evaluate the exact expression for every slope within 1e-9 (relative) of the best approximate value,
      // in ascending order, with the original strict '>' selection. The result is identical to evaluating all 61 exactly.
      const double dSr = 3. * dS / 60.;
      std::vector<double> crS(n), ciS(n);
      double A[61], amax = -1.;
      for (int i = 0; i < n; ++i) {
        const double S0 = s0 + (-1.5 * dS);
        const double a0 = ps[i] - S0 * zs[i];
        crS[i] = std::cos(a0); ciS[i] = std::sin(a0);
        rrS[i] = std::cos(-dSr * zs[i]); riS[i] = std::sin(-dSr * zs[i]);
      }
      for (int k = 0; k < 61; ++k) {
        double re = 0, im = 0;
        for (int i = 0; i < n; ++i) {
          const double r = crS[i], q = ciS[i];
          re += wc[i] * r; im += wc[i] * q;
          crS[i] = r * rrS[i] - q * riS[i]; ciS[i] = r * riS[i] + q * rrS[i];
        }
        A[k] = re * re + im * im;
        if (A[k] > amax) amax = A[k];
      }
      const double thr = amax * (1. - 1e-9);
      for (int k = 0; k < 61; ++k) {
        if (!(A[k] >= thr)) continue;
        const double S = s0 + (-1.5 * dS + k * (3. * dS / 60.));
        double re = 0, im = 0;
        for (int i = 0; i < n; ++i) { const double a = ps[i] - S * zs[i]; re += wc[i] * std::cos(a); im += wc[i] * std::sin(a); }
        const double a2 = re * re + im * im;
        if (a2 > bestA) { bestA = a2; slope = S; icpt = std::atan2(im, re); }
      }
    }
    std::vector<char> inl(n, 1);
    std::vector<double> un(n), pull(n);
    for (int rep = 0; rep < 4; ++rep) {
      for (int i = 0; i < n; ++i) {
        const double pred = icpt + slope * zs[i];
        const double k = std::nearbyint((pred - ps[i]) / (2. * M_PI));
        un[i] = ps[i] + 2. * M_PI * k;
        pull[i] = (un[i] - pred) / ss[i];
      }
      int ni = 0; for (int i = 0; i < n; ++i) ni += inl[i];
      double s = 1.0;
      if (ni > 3) {
        std::vector<double> pi_; for (int i = 0; i < n; ++i) if (inl[i]) pi_.push_back(pull[i]);
        const double med = medianOf(pi_);
        for (auto& v : pi_) v = std::fabs(v - med);
        s = std::max(1.4826 * medianOf(pi_), 1.0);
      }
      ni = 0; double lo = 1e300, hi = -1e300;
      for (int i = 0; i < n; ++i) { inl[i] = std::fabs(pull[i]) < cfg.zphi_sigma_cut * s; if (inl[i]) { ++ni; lo = std::min(lo, zs[i]); hi = std::max(hi, zs[i]); } }
      if (ni < 3 || hi - lo < 50) return false;
      double sw = 0, sz = 0, szz = 0, su = 0, szu = 0;
      for (int i = 0; i < n; ++i) if (inl[i]) { sw += w[i]; sz += w[i] * zs[i]; szz += w[i] * zs[i] * zs[i]; su += w[i] * un[i]; szu += w[i] * zs[i] * un[i]; }
      const double a00 = sw + 1e-12, a01 = sz, a11 = szz + 1e-12;
      const double det = a00 * a11 - a01 * a01;
      icpt = (a11 * su - a01 * szu) / det;
      slope = (-a01 * su + a00 * szu) / det;
    }
    double chi2 = 0; int ni = 0;
    for (int i = 0; i < n; ++i) if (inl[i]) { const double r = un[i] - (icpt + slope * zs[i]); chi2 += w[i] * r * r; ++ni; }
    chi2 /= std::max(ni - 2, 1);
    if (std::fabs(slope) < 1e-7) return false;
    out.inl.assign(n, 0);
    for (int i = 0; i < n; ++i) if (inl[i]) out.inl[o[i]] = 1;
    out.fz0 = icpt; out.lam = 1. / slope; out.chi2ndf = chi2;
    return true;
  }

  struct Raw {  // node arrays of the graph for the fits
    const float *x, *y, *z, *ux, *uy, *ures, *vres;
    const float* t = nullptr;  // hit times (only the second pass of TrackConfig::grow uses them)
  };

  inline void gather(const Raw& r, const std::vector<int>& nodes, const std::vector<char>* use, Pts& p) {
    p.clear();
    for (size_t k = 0; k < nodes.size(); ++k) {
      if (use && !(*use)[k]) continue;
      const int i = nodes[k];
      p.x.push_back(r.x[i]); p.y.push_back(r.y[i]); p.z.push_back(r.z[i]);
      p.ux.push_back(r.ux[i]); p.uy.push_back(r.uy[i]); p.ures.push_back(r.ures[i]); p.vres.push_back(r.vres[i]);
    }
  }

  // _fit_helix_once
  inline bool fitHelixOnce(const Raw& raw, const std::vector<int>& nodes, const FitConfig& cfg, HelixFit& out) {
    const int n = (int)nodes.size();
    const int minh = std::max(cfg.min_hits, 4);
    if (n < minh) return false;
    Pts all, sel;
    gather(raw, nodes, nullptr, all);
    std::vector<char> use(n, 1);
    Circle c;
    auto pulls = [&](const Circle& cc, std::vector<double>& pl) {
      pl.resize(n);
      for (int i = 0; i < n; ++i) {
        const double e2 = hitErr2(all.x[i], all.y[i], all.ux[i], all.uy[i], all.ures[i], all.vres[i], cc.xc, cc.yc, cfg.min_sigma);
        pl[i] = (std::hypot(all.x[i] - cc.xc, all.y[i] - cc.yc) - cc.R) / std::sqrt(e2);
      }
    };
    std::vector<double> pl;
    for (int rep = 0; rep < 4; ++rep) {
      gather(raw, nodes, &use, sel);
      if (!fitCircle(sel, cfg, c)) return false;
      pulls(c, pl);
      std::vector<char> nw(n); int nn = 0; bool same = true;
      for (int i = 0; i < n; ++i) { nw[i] = std::fabs(pl[i]) < cfg.outlier_pull; nn += nw[i]; if (nw[i] != use[i]) same = false; }
      if (nn < minh || same) break;
      use = nw;
    }
    PhiZ zp;
    std::vector<double> phi(n), sph(n);
    for (int rnd = 0; rnd < 2; ++rnd) {
      std::vector<double> ph, zz, sg;
      for (int i = 0; i < n; ++i) {
        phi[i] = std::atan2(all.y[i] - c.yc, all.x[i] - c.xc);
        const double cos2 = hitCos2(all.x[i], all.y[i], all.ux[i], all.uy[i], c.xc, c.yc);
        const double u2 = (double)(all.ures[i] * all.ures[i]), v2 = (double)(all.vres[i] * all.vres[i]);
        sph[i] = std::sqrt(std::max(u2 * cos2 + v2 * (1. - cos2), cfg.min_sigma * cfg.min_sigma)) / c.R;
        if (use[i]) { ph.push_back(phi[i]); zz.push_back(all.z[i]); sg.push_back(sph[i]); }
      }
      if (!fitPhiZ(ph, zz, sg, cfg, zp)) return false;
      if (rnd == 1) break;
      std::vector<char> keep(n, 0); int nk = 0, nu = 0, q = 0;
      for (int i = 0; i < n; ++i) if (use[i]) { ++nu; if (zp.inl[q]) { keep[i] = 1; ++nk; } ++q; }
      if (nk < minh || nk == nu) break;
      use = keep;
      gather(raw, nodes, &use, sel);
      Circle c2;
      if (!fitCircle(sel, cfg, c2)) break;
      c = c2;
    }
    out.ok = true; out.R = c.R; out.xc = c.xc; out.yc = c.yc; out.lam = zp.lam; out.fz0 = zp.fz0;
    out.d0 = std::hypot(c.xc, c.yc) - c.R; out.chi2xy = c.chi2ndf; out.chi2zphi = zp.chi2ndf;
    out.nhits = n; out.nused = 0; for (char u : use) out.nused += u;
    out.used = use; out.target_refit = false;
    return true;
  }

  // fitHelix: seed fit plus the optional target refit
  inline bool fitHelix(const Raw& raw, const std::vector<int>& nodes, const FitConfig& cfg, HelixFit& out) {
    HelixFit f;
    const bool okf = fitHelixOnce(raw, nodes, cfg, f);
    const bool need = !okf || (cfg.target_refit_d0 > 0. && std::fabs(f.d0) > cfg.target_refit_d0);
    if (cfg.target_refit_d0 <= 0. || !need) { out = f; return okf; }
    FitConfig tc = cfg; tc.target_sigma = cfg.target_refit_sigma; tc.target_refit_d0 = 0.;
    HelixFit g;
    if (!fitHelixOnce(raw, nodes, tc, g) || g.chi2xy > cfg.target_refit_chi2 || g.chi2zphi > cfg.target_refit_chi2) { out = f; return okf; }
    if (okf && g.nused < f.nused - cfg.target_refit_max_loss) { out = f; return okf; }
    g.target_refit = true; out = g;
    return true;
  }

  // ------------------------------------------------------------------ candidates
  inline int ufFind(std::vector<int>& p, int a) {
    while (p[a] != a) { p[a] = p[p[a]]; a = p[a]; }
    return a;
  }

  // build_candidates: threshold + union-find (+ optional node threshold)
  inline void buildCandidates(const Graph& g, const std::vector<float>& es, const std::vector<float>& ns, const TrackConfig& tc, int minHits,
                              std::vector<Candidate>& out) {
    out.clear();
    std::vector<char> keep(g.n, 1);
    if (tc.node_thr >= 0.) for (int i = 0; i < g.n; ++i) keep[i] = ns[i] > tc.node_thr;
    std::vector<int> parent(g.n);
    for (int i = 0; i < g.n; ++i) parent[i] = i;
    std::vector<int> ke;
    for (int k = 0; k < g.ne; ++k) {
      if (!(es[k] > (float)tc.thr) || !keep[g.ei[k]] || !keep[g.ej[k]]) continue;
      ke.push_back(k);
      const int ra = ufFind(parent, g.ei[k]), rb = ufFind(parent, g.ej[k]);
      if (ra != rb) parent[rb] = ra;
    }
    if (ke.empty()) return;
    std::map<int, Candidate> comp;  // by root (= label order of np.unique)
    std::map<int, int> nedge;
    std::vector<char> hasEdge(g.n, 0);
    for (int k : ke) { hasEdge[g.ei[k]] = hasEdge[g.ej[k]] = 1; }
    for (int i = 0; i < g.n; ++i) if (hasEdge[i]) comp[ufFind(parent, i)].nodes.push_back(i);
    for (int k : ke) { auto& c = comp[ufFind(parent, g.ei[k])]; c.score += es[k]; ++nedge[ufFind(parent, g.ei[k])]; }
    for (auto& [r, c] : comp) {
      c.score = (c.score - 1.) / nedge[r];
      if ((int)c.nodes.size() >= minHits) out.push_back(std::move(c));
    }
  }

  inline std::vector<int> unionSorted(const std::vector<int>& a, const std::vector<int>& b) {
    std::vector<int> r; r.reserve(a.size() + b.size());
    std::set_union(a.begin(), a.end(), b.begin(), b.end(), std::back_inserter(r));
    return r;
  }

  // merge_candidates: greedy merging of fragments (target-origin pseudo-point in the joint fits)
  inline void mergeCandidates(const Raw& raw, std::vector<Candidate>& cl, const TrackConfig& tc, std::vector<Candidate>& out) {
    FitConfig mc = tc.fit;
    mc.target_sigma = tc.fit.target_sigma > 0. ? tc.fit.target_sigma : tc.merge_target_sigma;
    mc.min_hits = 4; mc.target_refit_d0 = 0.;
    for (auto& c : cl) { c.hasFit = false; }
    while (cl.size() > 1) {
      double best = 0; bool have = false; size_t bi = 0, bj = 0; std::vector<int> bn;
      HelixFit f;
      for (size_t i = 0; i < cl.size(); ++i) {
        for (size_t j = i + 1; j < cl.size(); ++j) {
          std::vector<int> nodes = unionSorted(cl[i].nodes, cl[j].nodes);
          if (!fitHelix(raw, nodes, mc, f)) continue;
          if (f.chi2xy > tc.merge_chi2 || f.chi2zphi > tc.merge_chi2 || f.nused < tc.merge_min_used_frac * (double)nodes.size()) continue;
          if (!have || f.chi2xy < best) { have = true; best = f.chi2xy; bi = i; bj = j; bn = std::move(nodes); }
        }
      }
      if (!have) break;
      Candidate m; m.nodes = std::move(bn); m.score = 0.5 * (cl[bi].score + cl[bj].score);
      std::vector<Candidate> ncl;
      for (size_t k = 0; k < cl.size(); ++k) if (k != bi && k != bj) ncl.push_back(std::move(cl[k]));
      ncl.push_back(std::move(m));
      cl = std::move(ncl);
    }
    out.clear();
    for (auto& c : cl) {
      if ((int)c.nodes.size() < tc.min_hits) continue;
      Candidate o; o.nodes = c.nodes; o.score = c.score;
      o.hasFit = fitHelix(raw, o.nodes, tc.fit, o.fit);
      out.push_back(std::move(o));
    }
  }

  // ------------------------------------------------------------------ second pass: seed fit + hit attach (TrackConfig::grow)
  inline int overlapCount(const std::vector<int>& a, const std::vector<int>& b) {  // both ascending
    int n = 0; size_t i = 0, j = 0;
    while (i < a.size() && j < b.size()) { if (a[i] == b[j]) { ++n; ++i; ++j; } else if (a[i] < b[j]) ++i; else ++j; }
    return n;
  }

  // grow one seed; false if the grown candidate fails the cuts of TrackConfig::grow
  inline bool growSeed(const Raw& raw, int nall, const std::vector<int>& seed, const TrackConfig& tc, Candidate& out) {
    const auto& G = tc.grow;
    FitConfig mc = tc.fit;
    mc.target_sigma = G.sigma_target; mc.min_hits = 4; mc.target_refit_d0 = 0.;
    std::vector<double> ts;
    for (int i : seed) ts.push_back((double)raw.t[i]);
    const double tref = medianOf(ts);
    std::vector<int> nodes = seed;
    HelixFit f;
    for (int it = 0; it <= G.iters; ++it) {
      if (!fitHelix(raw, nodes, mc, f)) return false;
      std::vector<int> nw;
      for (int i = 0; i < nall; ++i) {
        const double x = raw.x[i], y = raw.y[i];
        const double e2 = hitErr2(x, y, raw.ux[i], raw.uy[i], raw.ures[i], raw.vres[i], f.xc, f.yc, mc.min_sigma);
        const double pc = (std::hypot(x - f.xc, y - f.yc) - f.R) / std::sqrt(e2);
        if (!(std::fabs(pc) < G.kc)) continue;
        if (!(std::fabs((double)raw.t[i] - tref) < G.tw)) continue;
        const double cos2 = hitCos2(x, y, raw.ux[i], raw.uy[i], f.xc, f.yc);
        const double u2 = (double)(raw.ures[i] * raw.ures[i]), v2 = (double)(raw.vres[i] * raw.vres[i]);
        const double sphi = std::sqrt(std::max(u2 * cos2 + v2 * (1. - cos2), mc.min_sigma * mc.min_sigma)) / f.R;
        double res = std::atan2(y - f.yc, x - f.xc) - (f.fz0 + (double)raw.z[i] / f.lam);
        res -= 2. * M_PI * std::nearbyint(res / (2. * M_PI));
        if (!(std::fabs(res / sphi) < G.kz)) continue;
        nw.push_back(i);
      }
      if (nw == nodes) break;
      nodes = std::move(nw);
      if (nodes.size() < 4) return false;
    }
    if ((int)nodes.size() < G.min_hits || f.chi2xy > G.chi_xy || f.chi2zphi > G.chi_zp || f.nused < G.used_frac * (double)nodes.size()) return false;
    out = Candidate(); out.nodes = std::move(nodes); out.score = 1.;
    out.hasFit = fitHelix(raw, out.nodes, tc.fit, out.fit);
    return true;
  }

  // frag: fragments before the merge, cands: merged baseline candidates (replaced by the final list)
  inline void growCandidates(const Raw& raw, int nall, const std::vector<Candidate>& frag, std::vector<Candidate>& cands, const TrackConfig& tc) {
    const auto& G = tc.grow;
    std::vector<const std::vector<int>*> seeds;
    for (const auto& c : frag) if ((int)c.nodes.size() >= G.seed_min) seeds.push_back(&c.nodes);
    for (const auto& c : cands) seeds.push_back(&c.nodes);
    std::vector<Candidate> grown;
    for (const auto* s : seeds) {
      Candidate g;
      if (growSeed(raw, nall, *s, tc, g)) grown.push_back(std::move(g));
    }
    std::stable_sort(grown.begin(), grown.end(), [](const Candidate& a, const Candidate& b) {
      if (a.nodes.size() != b.nodes.size()) return a.nodes.size() > b.nodes.size();
      return a.fit.chi2xy < b.fit.chi2xy; });
    std::vector<Candidate> keep;
    for (auto& c : grown) {
      bool drop = false;
      for (const auto& k : keep) if (overlapCount(c.nodes, k.nodes) >= G.overlap * (double)c.nodes.size()) { drop = true; break; }
      if (!drop) keep.push_back(std::move(c));
    }
    {  // new candidates (not containing 50% of a baseline candidate) must pass the stricter cuts
      std::vector<Candidate> k2;
      for (auto& c : keep) {
        bool isNew = true;
        for (const auto& b : cands) if (2 * overlapCount(c.nodes, b.nodes) >= (int)b.nodes.size()) { isNew = false; break; }
        if (isNew && (((G.new_min_hits > 0) && (int)c.nodes.size() < G.new_min_hits) || (G.new_chi_xy > 0. && c.fit.chi2xy > G.new_chi_xy) ||
                      (G.new_chi_zp > 0. && c.fit.chi2zphi > G.new_chi_zp))) continue;
        k2.push_back(std::move(c));
      }
      keep = std::move(k2);
    }
    std::vector<Candidate> res = std::move(keep);
    const size_t nk = res.size();
    for (auto& b : cands) {
      bool sup = false;
      for (size_t k = 0; k < nk; ++k) if (2 * overlapCount(b.nodes, res[k].nodes) >= (int)b.nodes.size()) { sup = true; break; }
      if (!sup) res.push_back(std::move(b));
    }
    cands = std::move(res);
  }

  // full chain for one graph: scores -> candidates -> merged fitted candidates
  inline void findHelices(const Network& net, const Graph& g, Workspace& w, const TrackConfig& tc, std::vector<Candidate>& out) {
    out.clear();
    if (g.n < 2) return;
    forward(net, g, w);
    std::vector<Candidate> frag;
    buildCandidates(g, w.es, w.ns, tc, tc.min_frag, frag);
    if (frag.empty()) return;
    Raw raw{g.rx.data(), g.ry.data(), g.rz.data(), g.rux.data(), g.ruy.data(), g.rures.data(), g.rvres.data(), g.rt.data()};
    std::vector<Candidate> fragCopy;
    if (tc.grow.on) fragCopy = frag;
    mergeCandidates(raw, frag, tc, out);
    if (tc.grow.on) growCandidates(raw, g.n, fragCopy, out, tc);
  }

}  // namespace gnnhelix
}  // namespace mu2e
#endif
