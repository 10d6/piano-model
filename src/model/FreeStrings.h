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
    for (int k = 0; k < kKeys; ++k) { first_[k] = 0; count_[k] = 0; free_[k] = 0; active_[k] = false; lift_[k] = -1; }
    nModes_ = 0;
  }

  // (Re)build every key's partials (all keys together: their modes are laid out key by key). Clears
  // the state; call when the tuning or the strings change, not while playing.
  void build(const Key* keys) {
    int m = 0;
    const double dt = 1.0 / sr_;
    for (int k = 0; k < kKeys; ++k) {
      key_[k] = keys[k];
      first_[k] = m;
      const Key& K = keys[k];
      const double ms = K.Ms / std::max(1, K.strings);
      const int nsAll = std::clamp(K.strings, 1, 3);
      for (int n = 1; n <= kMaxPartials && m + nsAll <= kMaxModes; ++n) {
        const int ns = n <= kPerString ? nsAll : 1;
        const double stiff = 1 + K.B * n * n, f = n * K.f0 * std::sqrt(stiff);
        if (f >= std::min(kTopHz, 0.45 * sr_) && n > 1) break;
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
      extra_[k] = std::exp(-down * down * K.damper / sr_);
      lift_[k] = lift;
    }
    free_[k] = lift > 0 ? 1 : 0;
    if (free_[k]) active_[k] = true;
  }

  // n samples. nodeF: the voices' forces at the bridge nodes (N); nodeG: the bridge's conductance at
  // each (s/kg). Writes each active key's force on the bridge (N) into outF[key] (the caller sends it
  // into the board through the key's own path, as a voice's).
  // vOut (optional): the bridge's velocity at each node, per sample (m/s), for the struck strings.
  void process(const float* const* nodeF, const double* nodeG, int nNodes, int n, float* const* outF,
               float* const* vOut = nullptr) {
    for (int i = 0; i < n; ++i) {
      double v[kNodes];
      for (int s = 0; s < nNodes; ++s) v[s] = nodeG[s] * (nodeF[s][i] + prev_[s]);
      if (vOut)
        for (int s = 0; s < nNodes; ++s) vOut[s][i] = float(v[s]);
      for (int s = 0; s < nNodes; ++s) prev_[s] = 0;
      for (int k = 0; k < kKeys; ++k) {
        if (!active_[k]) continue;
        const Key& K = key_[k];
        const double vk = K.w0 * v[K.n0] + K.w1 * v[K.n1];
        const double g = extra_[k];
        double f = 0;
        const int a = first_[k], b = a + count_[k];
        for (int m = a; m < b; ++m) {
          const double zr = g * (cr_[m] * zr_[m] - ci_[m] * zi_[m]) - drv_[m] * vk;
          const double zi = g * (cr_[m] * zi_[m] + ci_[m] * zr_[m]);
          zr_[m] = zr; zi_[m] = zi;
          f += out_[m] * zr;
        }
        prev_[K.n0] += K.w0 * f;
        prev_[K.n1] += K.w1 * f;
        outF[k][i] = float(f);
      }
    }
    // keys whose strings are back at rest (damped, or never driven) stop being computed
    for (int k = 0; k < kKeys; ++k) {
      if (!active_[k] || free_[k]) continue;
      double e = 0;
      for (int m = first_[k]; m < first_[k] + count_[k]; ++m) e = std::max(e, zr_[m] * zr_[m] + zi_[m] * zi_[m]);
      if (e < kRest * kRest) { clearKey(k); active_[k] = false; }
    }
  }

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

  void clearKey(int k) {
    for (int m = first_[k]; m < first_[k] + count_[k]; ++m) zr_[m] = zi_[m] = 0;
  }

  double sr_ = 48000;
  int nModes_ = 0;
  Key key_[kKeys];
  int first_[kKeys] = {}, count_[kKeys] = {}, free_[kKeys] = {};
  bool active_[kKeys] = {};
  double lift_[kKeys] = {}, extra_[kKeys] = {};
  double prev_[kNodes] = {};
  int mk_[kMaxModes] = {};
  double cr_[kMaxModes] = {}, ci_[kMaxModes] = {}, drv_[kMaxModes] = {}, out_[kMaxModes] = {};
  double zr_[kMaxModes] = {}, zi_[kMaxModes] = {};
};

}  // namespace pm
