// The strings no hammer struck: with their dampers lifted (the sustain pedal, or above the dampers'
// range) they ring in sympathy, driven by the bridge's motion (KB §5.3, §10.11).
//
// Each key's unison is its strings, slightly apart in tuning and inharmonicity as the struck ones are
// (so motion the bridge starts together drifts into the slow antisymmetric aftersound, as Weinreich's),
// their partials up to kTopHz (and at most kMaxPartials: a treble note's partners are the bass's high
// partials), each a complex mode as in PianoString.h (z = q - i q'/w), one polarisation (the bridge's).
// Above partial kPerString the unison is one string moving in step (the slow ringing is the low
// partials'). The
// bridge's velocity at the key, v = G F (the bridge conductance times the force every string puts on
// it there, these included), drives partial n as the unison's own strings drive each other:
//
//   dz/dt = (i w - sigma) z - (c_n / kappa_n) 2 v,   c_n / kappa_n = 1 / (pi n (1 + B n^2)) (sign of kappa)
//
// (2 v: a real drive's positive-frequency half), with sigma the strings' own loss plus the damper's,
// x (1 - lift)^2. The in-phase drain into the bridge (N c G) comes out of that same coupling, since a
// free string's own force is part of F. Each string's partial pushes back kappa_n q on the bridge, which
// is how they're heard. Keys with a voice of their own (their strings already in PianoString) are skipped.
#pragma once

#include <algorithm>
#include <cmath>

namespace pm {

class FreeStrings {
 public:
  static constexpr int kKeys = 88;
  static constexpr int kMaxPartials = 200;
  static constexpr int kPerString = 12;   // partials up to here: every string; above, the unison as one
  static constexpr double kTopHz = 5000;
  static constexpr int kMaxModes = 6144;
  static constexpr int kNodes = 16;
  static constexpr int kDecimate = 4;

  struct Key {
    double f0 = 100, B = 0, b1 = 0.5, b3 = 0, Ms = 0.01;   // as StringParams (Ms: the unison's total)
    int strings = 1;
    double detune[3] = {0, 0, 0};   // cents, each string's
    double bDev[3] = {0, 0, 0};     // each string's inharmonicity re B (fraction)
    double damper = 0;     // 1/s: the damper's added loss, once down (0: no damper)
    int n0 = 0, n1 = 0;    // its bridge nodes and their weights
    double w0 = 1, w1 = 0;
  };

  void prepare(double sampleRate) {
    sr_ = sampleRate;
    dec_ = sampleRate >= 40000 ? kDecimate : (sampleRate >= 20000 ? 2 : 1);
    phase_ = 0;
    for (int s = 0; s < kNodes; ++s) { acc_[s] = 0; for (auto& r : vRing_[s]) r = 0; }
    time_ = 0;
    for (int k = 0; k < kKeys; ++k) fNow_[k] = fLast_[k] = 0;
    for (int k = 0; k < kKeys; ++k) { first_[k] = 0; count_[k] = 0; free_[k] = 0; active_[k] = false; lift_[k] = -1; }
    nModes_ = 0;
  }

  // (Re)build every key's partials (all keys together: their modes are laid out key by key). Clears
  // the state; call when the tuning or the strings change, not while playing.
  void build(const Key* keys) {
    int m = 0;
    const double dt = dec_ / sr_;   // the bank's step
    for (int k = 0; k < kKeys; ++k) {
      key_[k] = keys[k];
      first_[k] = m;
      const Key& K = keys[k];
      const double ms = K.Ms / std::max(1, K.strings);
      const int nsAll = std::clamp(K.strings, 1, 3);
      for (int n = 1; n <= kMaxPartials && m + nsAll <= kMaxModes; ++n) {
        const int ns = n <= kPerString ? nsAll : 1;
        const double stiff = 1 + K.B * n * n, f = n * K.f0 * std::sqrt(stiff);
        if (f >= std::min(kTopHz, 0.45 * sr_ / dec_) && n > 1) break;
        const double sign = (n % 2) ? -1.0 : 1.0;                  // as PianoString's kappa
        for (int j = 0; j < ns; ++j) {
          const double fj = f * std::pow(2.0, K.detune[j] / 1200) *
                            std::sqrt((1 + K.B * (1 + K.bDev[j]) * n * n) / stiff);
          const double w = 2 * kPi * fj, sig = K.b1 + K.b3 * w * w;
          const double d = std::exp(-sig * dt);
          cr_[m] = d * std::cos(w * dt);
          ci_[m] = d * std::sin(w * dt);
          drv_[m] = 2 * dt * sign / (kPi * n * stiff);              // dt (c/kappa) 2
          out_[m] = (nsAll / ns) * 4 * K.f0 * K.f0 * ms * kPi * n * sign;   // kappa_n (N/m), this string's (or the unison's)
          mk_[m] = k;
          zr_[m] = zi_[m] = 0;
          ++m;
        }
      }
      count_[k] = m - first_[k];
      S_[k] = 0;
      for (int j = first_[k]; j < m; ++j) S_[k] += out_[j] * drv_[j];
    }
    nModes_ = m;
    for (int k = 0; k < kKeys; ++k) { active_[k] = false; lift_[k] = -1; }
  }

  // Each key's state this block: voiced (its strings are a voice's: skipped, cleared) and the lift of
  // its damper (1: off the strings; keys without dampers are always free).
  void setKey(int k, bool voiced, double lift) {
    if (voiced) {
      if (active_[k]) clearKey(k);
      active_[k] = false;
      free_[k] = 0;
      return;
    }
    const Key& K = key_[k];
    if (K.damper <= 0) lift = 1;
    if (lift != lift_[k]) {
      const double down = 1 - std::clamp(lift, 0.0, 1.0);
      extra_[k] = std::exp(-down * down * K.damper * dec_ / sr_);
      lift_[k] = lift;
    }
    free_[k] = lift > 0 ? 1 : 0;
    if (free_[k]) active_[k] = true;
  }

  // n samples. nodeF: the voices' forces at the bridge nodes (N); nodeG: the bridge's conductance at
  // each (s/kg). Writes each active key's force on the bridge (N) into outF[key] (the caller sends it
  // into the board through the key's own path, as a voice's).
  // n samples. nodeF: the voices' forces at the bridge nodes (N); nodeG: the bridge's conductance at
  // each (s/kg). Writes each active key's force on the bridge (N) into outF[key], one step late (the
  // caller sends it into the board through the key's own path). The bank's share of the bridge's
  // velocity at each node, at its true time, is bankVelocity() once the step holding it is done (at
  // most kDecimate samples later).
  void process(const float* const* nodeF, const double* nodeG, int nNodes, int n, float* const* outF) {
    nNodes_ = nNodes;
    for (int s = 0; s < nNodes; ++s) g_[s] = nodeG[s];
    for (int i = 0; i < n; ++i) {
      const double a = double(phase_) / dec_;
      for (int k = 0; k < kKeys; ++k)
        if (active_[k]) outF[k][i] = float(fLast_[k] + a * (fNow_[k] - fLast_[k]));
      for (int s = 0; s < nNodes; ++s) acc_[s] += nodeF[s][i];
      ++time_;
      if (++phase_ < dec_) continue;
      phase_ = 0;
      step();
    }
    // keys whose strings are back at rest (damped, or never driven) stop being computed
    for (int k = 0; k < kKeys; ++k) {
      if (!active_[k] || free_[k]) continue;
      double e = 0;
      for (int m = first_[k]; m < first_[k] + count_[k]; ++m) e = std::max(e, zr_[m] * zr_[m] + zi_[m] * zi_[m]);
      if (e < kRest * kRest) { clearKey(k); active_[k] = false; fNow_[k] = fLast_[k] = 0; }
    }
  }

  // The bank's share of the bridge's velocity at node s at sample time t (as counted by process()),
  // for t at least kDecimate samples old (m/s).
  double bankVelocity(int s, long t) const { return vRing_[s][t & (kRing - 1)]; }
  long time() const { return time_; }

  bool active(int k) const { return active_[k]; }
  int modes() const { return nModes_; }
  int partials(int k) const { return count_[k]; }
  double partialFreq(int k, int n) const {
    const Key& K = key_[k];
    return (n + 1) * K.f0 * std::sqrt(1 + K.B * (n + 1) * (n + 1));
  }
  double amplitude(int k, int n) const { const int m = first_[k] + n; return std::hypot(zr_[m], zi_[m]); }

 private:
  static constexpr double kPi = 3.14159265358979323846;
  static constexpr double kRest = 1e-12;   // m: below this a damped key's strings stop being computed

  // One step of the bank at its own rate. Every string at a node drains through the same bridge, and
  // together they load it heavily: the bridge's velocity at the step's end is solved with them
  // (implicitly: (I + G C) v = G (F + A), a few nodes), which keeps the step stable and passive.
  //   A_k: key k's force from its partials turned by the step; S_k: sum of out_m drv_m (its partials'
  //   drive into force); C = sum_k S_k w_k w_k^T over the keys' node weights.
  void step() {
    double fb[kNodes] = {}, A[kNodes] = {}, C[kNodes][kNodes] = {};
    for (int k = 0; k < kKeys; ++k) {
      if (!active_[k]) { ak_[k] = 0; continue; }
      const Key& K = key_[k];
      fb[K.n0] += K.w0 * fNow_[k];
      fb[K.n1] += K.w1 * fNow_[k];
      const double g = extra_[k];
      double ak = 0;
      for (int m = first_[k], e = first_[k] + count_[k]; m < e; ++m) {   // turn every partial by the step
        const double zr = g * (cr_[m] * zr_[m] - ci_[m] * zi_[m]);
        const double zi = g * (cr_[m] * zi_[m] + ci_[m] * zr_[m]);
        zr_[m] = zr; zi_[m] = zi;
        ak += out_[m] * zr;
      }
      ak_[k] = ak;
      A[K.n0] += K.w0 * ak;
      A[K.n1] += K.w1 * ak;
      const double w[2] = {K.w0, K.w1};
      const int nd[2] = {K.n0, K.n1};
      for (int x = 0; x < 2; ++x)
        for (int y = 0; y < 2; ++y) C[nd[x]][nd[y]] += S_[k] * w[x] * w[y];
    }
    // (I + G C) v = G (F + A)
    const int N = nNodes_;
    double M[kNodes][kNodes + 1];
    for (int r = 0; r < N; ++r) {
      for (int c = 0; c < N; ++c) M[r][c] = (r == c ? 1.0 : 0.0) + g_[r] * C[r][c];
      M[r][N] = g_[r] * (acc_[r] / dec_ + A[r]);
      acc_[r] = 0;
    }
    for (int c = 0; c < N; ++c) {   // Gaussian elimination (the matrix is diagonally dominant)
      for (int r = c + 1; r < N; ++r) {
        const double q = M[r][c] / M[c][c];
        for (int j = c; j <= N; ++j) M[r][j] -= q * M[c][j];
      }
    }
    double v[kNodes];
    for (int r = N - 1; r >= 0; --r) {
      double x = M[r][N];
      for (int j = r + 1; j < N; ++j) x -= M[r][j] * v[j];
      v[r] = x / M[r][r];
    }
    double fb1[kNodes] = {};
    for (int k = 0; k < kKeys; ++k) {
      fLast_[k] = fNow_[k];
      if (!active_[k]) { fNow_[k] = 0; continue; }
      const Key& K = key_[k];
      const double vk = K.w0 * v[K.n0] + K.w1 * v[K.n1];
      for (int m = first_[k], e = first_[k] + count_[k]; m < e; ++m) zr_[m] -= drv_[m] * vk;
      const double f = ak_[k] - S_[k] * vk;   // = sum of out_m Re z_m, the partials driven
      fNow_[k] = f;
      fb1[K.n0] += K.w0 * f;
      fb1[K.n1] += K.w1 * f;
    }
    // the bank's share of the bridge's velocity over the step just done, between its two ends
    const long t0 = time_ - dec_;
    for (int s = 0; s < N; ++s)
      for (int j = 0; j < dec_; ++j)
        vRing_[s][(t0 + j) & (kRing - 1)] = float(g_[s] * (fb[s] + (fb1[s] - fb[s]) * j / dec_));
  }

  void clearKey(int k) {
    for (int m = first_[k]; m < first_[k] + count_[k]; ++m) zr_[m] = zi_[m] = 0;
  }

  double sr_ = 48000;
  int dec_ = kDecimate, phase_ = 0;
  static constexpr int kRing = 128;
  double acc_[kNodes] = {}, g_[kNodes] = {};      // the voices' forces summed over this step; the conductances
  int nNodes_ = 0;
  long time_ = 0;
  float vRing_[kNodes][kRing] = {};               // the bank's share of the bridge's velocity, by sample time
  double fNow_[kKeys] = {}, fLast_[kKeys] = {};
  double S_[kKeys] = {}, ak_[kKeys] = {};   // each key's force at its last two steps
  int nModes_ = 0;
  Key key_[kKeys];
  int first_[kKeys] = {}, count_[kKeys] = {}, free_[kKeys] = {};
  bool active_[kKeys] = {};
  double lift_[kKeys] = {}, extra_[kKeys] = {};
  int mk_[kMaxModes] = {};
  double cr_[kMaxModes] = {}, ci_[kMaxModes] = {}, drv_[kMaxModes] = {}, out_[kMaxModes] = {};
  double zr_[kMaxModes] = {}, zi_[kMaxModes] = {};
};

}  // namespace pm
