// A piano key's strings: 1-3 stiff, lossy strings, each vibrating in two polarisations, coupled
// through the bridge they share, and struck together by one felt hammer.
//
// Each string j, polarisation p (v: vertical, toward the soundboard; h: horizontal), partial n is a
// mode with displacement q (m, at an antinode):
//
//   q'' + 2 s_n q' + w_jpn^2 q = (2 / m_s) phi_n F_j           (vertical only: the hammer)
//                                 - bridge coupling (below)
//   w_jpn = 2 pi n f0_jp sqrt(1 + B n^2)     f0_jp: the string's tuning (unison spread; h a touch off)
//   s_n   = b1 + b3 w^2                      the string's own loss (the aftersound's)
//   phi_n = sin(n pi x0)
//   m_s   = Ms / N                           each string's mass; Ms is the hammer fit's total
//
// The bridge. Each mode pushes on the bridge with F = kappa_n q (kappa_n = T n pi / L), and the bridge
// moves with velocity Y F (Y: its admittance, s/kg, a 2x2 matrix over the polarisations). A moving
// bridge in turn drives every string's mode n. For a weak coupling (Y Z0 << 1) and slowly varying
// amplitudes, writing z = q - i q'/w (so q = Re z), this is
//
//   dz_jp/dt = (i w_jp - s) z_jp - c_n sum_k sum_q Y_pq z_kq      c_n = (T / L) / (1 + B n^2)
//
// with T / L = 4 f0^2 m_s. A conductance G = Re Y drains the strings' *summed* motion: N strings in
// step decay at s + N c G (Weinreich's prompt sound), any motion whose sum is zero isn't drained (the
// aftersound), and the unison's spread in tuning moves energy from one to the other. One string on a
// bridge decays at c G = 2 f0 Z0 G: KB §4.3's sigma = 2 f0 Z0 Re(Y_b). Off-diagonal G_vh lets the
// vertical motion feed the horizontal (the single string's two-stage decay in the bass).
//
// Time stepping. Every sample: each component's exact damped rotation, then the bridge term as an
// explicit step (c N G / sample rate ~ 1e-4, far inside stability). While the hammer is near the
// strings, the hammer and the strings are integrated together at >= 192 kHz with
// hammer_fit.py's split step (half a force kick, the rotations and the bridge, half a kick); each
// string has its own felt contact, sharing the felt's stiffness: K_j = K / N, so N identical strings
// act as one string of mass Ms (the hammer fit's model). With N = 1 and no bridge this is exactly
// milestone 1's single string, and hammer_fit.py's model to machine precision.
//
// Output: the bridge's vertical velocity over G_v, i.e. sum_n kappa_n (sum_j q_jvn + (G_vh / G_v)
// sum_j q_jhn): the vertical force of every string, and what the horizontal motion adds through the
// cross-admittance. With no bridge, the vertical force.
//
// The admittance also has reactive parts, Y_v = G_v + i X_v and Y_h = G_h + i X_h: a spring-like
// bridge (X > 0) lowers the frequency of the strings' summed motion by N c X, a mass-like one (X < 0)
// raises it, which keeps a unison's strings moving together, or pushes them apart (Weinreich). It
// moves no energy. A bridge that yields differently to vertical and horizontal motion splits the two
// polarisations by N c (X_v - X_h): the same number of rad/s on every partial (over 1 + B n^2),
// not a fixed number of cents. With `promptTuned`, every component is raised by N c X_v so that the
// strings' vertical summed motion (the prompt sound, which the tuning and inharmonicity were
// measured from) sounds at f_n.
//
// The strike. Each string meets the felt on its own contact, with its own share of the felt's
// stiffness, K_j = K / N (1 + uneven_j) (strings at slightly different heights, a felt grooved by
// them): uneven blows start the strings' antisymmetric motion directly, the aftersound's other source
// besides mistuning (Weinreich). The felt meets the strings along a direction tilted from the vertical
// by asin(tilt), so each blow also pushes the horizontal polarisation: the contact's compression is
// eta - (cos y_v + tilt y_h), its force goes to the string's vertical (cos) and horizontal (tilt)
// motion, and the hammer loses all of it (energy is kept).
//
// Partials whose every component has fallen below a floor stop being computed (an inaudible
// partial costs nothing); they are checked again once per block.
//
// Real-time safe: fixed-size arrays, no allocation.
#pragma once
#include <algorithm>
#include <cmath>

namespace pm {

constexpr int kMaxModes = 256;
constexpr int kMaxStrings = 3;
constexpr int kMaxComps = 2 * kMaxStrings;
constexpr double kFeltD0 = 5e-4;          // m: the felt stiffness's reference compression
constexpr double kPi = 3.14159265358979323846;

struct StringParams {
  double f0 = 261.6;       // Hz: the stiff-string series' f0 (f_n = n f0 sqrt(1 + B n^2))
  double B = 3e-4;         // inharmonicity
  double x0 = 0.12;        // strike point, fraction of the speaking length
  double Ms = 0.02;        // kg: total mass of the key's strings
  double b1 = 0.5;         // 1/s: the strings' own loss, sigma(f) = b1 + b3 (2 pi f)^2, on amplitude
  double b3 = 2e-9;        // s
  double fMax = 16000;     // Hz: highest mode kept (also kept below 0.45 x the sample rate)
  int strings = 1;         // 1-3
  double detune[kMaxStrings] = {0, 0, 0};   // cents: each string's tuning re f0
  double Gv = 0;           // s/kg: the bridge's vertical conductance (0: no bridge, uncoupled)
  double Gh = 0;           // s/kg: horizontal
  double Gvh = 0;          // s/kg: vertical-horizontal cross term (|Gvh| <= sqrt(Gv Gh): passive)
  double Xv = 0;           // s/kg: the vertical admittance's reactive part (> 0: spring-like)
  double Xh = 0;           // s/kg: the horizontal admittance's reactive part
  bool promptTuned = true; // raise the strings by N c X so the in-phase motion sounds at f_n
  double floor = 1e-3;     // N: a partial whose every component's bridge force is below this is
                           // skipped (~ -114 dBFS at the synth's output gain)
};

struct HammerParams {
  double mass = 0.008;     // kg
  double p = 2.25;         // felt exponent
  double a = 4000;         // m/s^2: felt force per unit hammer mass at kFeltD0
  double tilt = 0;         // sine of the blow's angle from the vertical (horizontal share)
  double uneven[kMaxStrings] = {0, 0, 0};   // each string's felt stiffness re K / N, as a fraction
};

struct StrikeStats {       // what the last strike did (for tests and tools)
  double contactSec = 0;   // total time in contact (any string)
  int contacts = 0;        // separate contacts (of the first string)
  double exitSpeed = 0;    // hammer speed when the strike ended (negative: moving away)
  double maxForce = 0;     // N, summed over the strings
};

class PianoString {
 public:
  void prepare(double sampleRate, double strikeRate = 192000.0) {
    sr_ = sampleRate;
    sub_ = std::max(1, int(std::ceil(strikeRate / sampleRate - 1e-9)));
  }

  // (Re)build the modes for these parameters. Mode state is kept (a ringing key can be re-voiced).
  void setup(const StringParams& s) {
    sp_ = s;
    ns_ = std::clamp(s.strings, 1, kMaxStrings);
    nc_ = 2 * ns_;
    ms_ = s.Ms / ns_;
    hOut_ = s.Gv > 0 ? s.Gvh / s.Gv : 0.0;
    const double fTop = std::min(s.fMax, 0.45 * sr_);
    double ratio[kMaxComps];
    for (int j = 0; j < ns_; ++j) {
      ratio[2 * j] = std::pow(2.0, s.detune[j] / 1200);
      ratio[2 * j + 1] = ratio[2 * j];
    }
    const double dt = 1.0 / sr_, h = dt / sub_;
    int n = 0;
    while (n < kMaxModes) {
      const double k = n + 1;
      const double stiff = std::sqrt(1.0 + s.B * k * k);
      const double f = k * s.f0 * stiff;
      if (f >= fTop && n > 0) break;
      Mode& m = m_[n];
      m.w = 2 * kPi * f;
      m.phi = std::sin(k * kPi * s.x0);
      const double sig = s.b1 + s.b3 * m.w * m.w;
      // bridge force per unit displacement: T n pi / L cos(n pi), T / L = 4 f0^2 m_s
      m.kappa = 4.0 * s.f0 * s.f0 * ms_ * kPi * k * ((n % 2) ? 1.0 : -1.0);
      const double c = 4.0 * s.f0 * s.f0 * ms_ / (stiff * stiff);
      m.kvv = c * s.Gv; m.kvh = c * s.Gvh; m.khh = c * s.Gh; m.kx = c * s.Xv; m.kxh = c * s.Xh;
      const double lift = s.promptTuned ? ns_ * m.kx : 0.0;   // rad/s
      m.xr1 = (std::cos(ns_ * m.kx * dt) - 1) / ns_; m.xi1 = -std::sin(ns_ * m.kx * dt) / ns_;
      m.xrh = (std::cos(ns_ * m.kx * h) - 1) / ns_;  m.xih = -std::sin(ns_ * m.kx * h) / ns_;
      m.yr1 = (std::cos(ns_ * m.kxh * dt) - 1) / ns_; m.yi1 = -std::sin(ns_ * m.kxh * dt) / ns_;
      m.yrh = (std::cos(ns_ * m.kxh * h) - 1) / ns_;  m.yih = -std::sin(ns_ * m.kxh * h) / ns_;
      for (int i = 0; i < nc_; ++i) {
        const double w = m.w * ratio[i] + lift;
        m.wc[i] = w;
        const double d1 = std::exp(-sig * dt), dh = std::exp(-sig * h);
        m.c1[i] = d1 * std::cos(w * dt); m.s1[i] = d1 * std::sin(w * dt);
        m.ch[i] = dh * std::cos(w * h);  m.sh[i] = dh * std::sin(w * h);
      }
      ++n;
    }
    for (int i = n; i < nModes_; ++i) clearMode(m_[i]);
    nModes_ = n;
  }

  // Strike the strings now with this hammer at speed v (m/s). Ringing strings are struck as they are.
  void strike(const HammerParams& h, double v) {
    normalize();
    hm_ = h;
    const double K = h.mass * h.a / std::pow(kFeltD0, h.p) / ns_;
    for (int j = 0; j < ns_; ++j) Kj_[j] = K * std::max(0.0, 1.0 + h.uneven[j]);
    tilt_ = std::clamp(h.tilt, 0.0, 0.5);
    cosT_ = std::sqrt(1 - tilt_ * tilt_);
    vh_ = v;
    double y[kMaxStrings];
    contactDisplacements(y);
    eta_ = y[0];
    for (int j = 1; j < ns_; ++j) eta_ = std::min(eta_, y[j]);   // touching the nearest string
    for (int j = 0; j < ns_; ++j) force_[j] = 0;
    reach_ = 1e-12;
    inContact_ = false;
    hammerOn_ = true;
    hammerTime_ = 0;
    stats_ = {};
    for (int n = 0; n < nModes_; ++n) m_[n].on = true;
  }

  // Extra loss (1/s on amplitude) on every mode's vertical and horizontal motion, e.g. a damper: no
  // change of frequency (KB §10.14). The common part is applied to the whole state at once; only what
  // one polarisation gets beyond the other costs a multiply per component.
  void setExtraLoss(double vertical, double horizontal) {
    const double common = std::min(vertical, horizontal);
    extra_ = std::exp(-common / sr_);
    gv_ = std::exp(-(vertical - common) / sr_);
    gh_ = std::exp(-(horizontal - common) / sr_);
  }
  void setExtraLoss(double sigma) { setExtraLoss(sigma, sigma); }

  // Advance n samples, adding gain x the output (N) into out.
  void process(float* out, int n, double gain) {
    for (int i = 0; i < n; ++i) {
      double y;
      if (hammerOn_) y = stepStrike();
      else y = stepFree();
      scale_ *= extra_;
      out[i] += float(gain * scale_ * y);
    }
    if (!hammerOn_) cull();
  }

  // The output's amplitude envelope (N): root-sum-square over partials of |bridge term|.
  double level() const {
    double e = 0;
    for (int n = 0; n < nModes_; ++n) {
      const Mode& m = m_[n];
      if (!m.on) continue;
      double re = 0, im = 0;
      for (int j = 0; j < ns_; ++j) {
        re += m.re[2 * j] + hOut_ * m.re[2 * j + 1];
        im += m.im[2 * j] + hOut_ * m.im[2 * j + 1];
      }
      e += m.kappa * m.kappa * (re * re + im * im);
    }
    return std::sqrt(e) * scale_;
  }

  // Partial n's output as a complex amplitude (N): |.| is its envelope (beats included).
  void partialOutput(int n, double& re, double& im) const {
    const Mode& m = m_[n];
    re = im = 0;
    for (int j = 0; j < ns_; ++j) {
      re += m.re[2 * j] + hOut_ * m.re[2 * j + 1];
      im += m.im[2 * j] + hOut_ * m.im[2 * j + 1];
    }
    re *= m.kappa * scale_;
    im *= m.kappa * scale_;
  }

  // Mode n's vertical displacement amplitude (m) on string j, or summed over the strings (j < 0).
  double modeAmplitude(int n, int j = -1) const {
    const Mode& m = m_[n];
    double re = 0, im = 0;
    for (int s = 0; s < ns_; ++s)
      if (j < 0 || s == j) { re += m.re[2 * s]; im += m.im[2 * s]; }
    if (j < 0 && ns_ > 1) return std::sqrt(re * re + im * im) * scale_ / ns_;
    return std::sqrt(re * re + im * im) * scale_;
  }
  double componentAmplitude(int n, int comp) const {
    return std::hypot(m_[n].re[comp], m_[n].im[comp]) * scale_;
  }
  double modeFreq(int n) const { return m_[n].w / (2 * kPi); }
  int modes() const { return nModes_; }
  int strings() const { return ns_; }
  int activeModes() const {
    int c = 0;
    for (int n = 0; n < nModes_; ++n) c += m_[n].on;
    return c;
  }
  bool hammerActive() const { return hammerOn_; }
  const StrikeStats& stats() const { return stats_; }
  double hammerSpeed() const { return vh_; }

  // The strings' vibrational energy (J): each component's modal mass m_s / 2 times w^2 |z|^2 / 2.
  double energy() const {
    double e = 0;
    for (int n = 0; n < nModes_; ++n)
      for (int i = 0; i < nc_; ++i)
        e += m_[n].wc[i] * m_[n].wc[i] * (m_[n].re[i] * m_[n].re[i] + m_[n].im[i] * m_[n].im[i]);
    return 0.25 * ms_ * e * scale_ * scale_;
  }

  void clear() {
    for (int n = 0; n < kMaxModes; ++n) clearMode(m_[n]);
    scale_ = 1;
    extra_ = 1;
    gv_ = gh_ = 1;
    hammerOn_ = false;
  }

 private:
  struct Mode {
    double w = 0, phi = 0, kappa = 0;
    double kvv = 0, kvh = 0, khh = 0, kx = 0, kxh = 0;      // c_n G, c_n X (1/s)
    double xr1 = 0, xi1 = 0, xrh = 0, xih = 0;               // exact reactive step: (e^{-i N c X dt} - 1) / N
    double yr1 = 0, yi1 = 0, yrh = 0, yih = 0;               // the same for the horizontal
    double wc[kMaxComps] = {};
    double c1[kMaxComps] = {}, s1[kMaxComps] = {}, ch[kMaxComps] = {}, sh[kMaxComps] = {};
    double re[kMaxComps] = {}, im[kMaxComps] = {};          // z = q - i q'/w: q = re
    bool on = false;
  };

  static void clearMode(Mode& m) {
    for (int i = 0; i < kMaxComps; ++i) m.re[i] = m.im[i] = 0;
    m.on = false;
  }

  void normalize() {
    if (scale_ == 1) return;
    for (int n = 0; n < nModes_; ++n)
      for (int i = 0; i < nc_; ++i) { m_[n].re[i] *= scale_; m_[n].im[i] *= scale_; }
    scale_ = 1;
  }

  // Each string's displacement at the strike point along the blow's direction.
  void contactDisplacements(double* y) const {
    for (int j = 0; j < ns_; ++j) y[j] = 0;
    for (int n = 0; n < nModes_; ++n)
      for (int j = 0; j < ns_; ++j) y[j] += m_[n].phi * (cosT_ * m_[n].re[2 * j] + tilt_ * m_[n].re[2 * j + 1]);
    for (int j = 0; j < ns_; ++j) y[j] *= scale_;
  }

  // One step of mode m: rotation by (c, s), then the bridge over dt: its reactive part exactly
  // (z_j += (e^{-i N c X dt} - 1) / N S, unitary), its conductances as an explicit drain (passive at
  // these rates). Returns the output term. NS (the number of strings) is a compile-time constant so
  // the loops over the strings unroll; DAMP (a damper's per-polarisation factors gv, gh in play) too,
  // so an undamped string doesn't pay for them.
  template <int NS, bool DAMP = false>
  inline double stepMode(Mode& m, const double* c, const double* s, double dt, bool sub = false, double gv = 1,
                         double gh = 1) {
    double svr = 0, svi = 0, shr = 0, shi = 0;
    for (int j = 0; j < NS; ++j) {
      const int v = 2 * j, h = 2 * j + 1;
      double rv = c[v] * m.re[v] - s[v] * m.im[v], iv = c[v] * m.im[v] + s[v] * m.re[v];
      double rh = c[h] * m.re[h] - s[h] * m.im[h], ih = c[h] * m.im[h] + s[h] * m.re[h];
      if constexpr (DAMP) { rv *= gv; iv *= gv; rh *= gh; ih *= gh; }
      m.re[v] = rv; m.im[v] = iv; m.re[h] = rh; m.im[h] = ih;
      svr += rv; svi += iv; shr += rh; shi += ih;
    }
    if (m.kx != 0) {
      const double xr = sub ? m.xrh : m.xr1, xi = sub ? m.xih : m.xi1;
      const double ar = xr * svr - xi * svi, ai = xr * svi + xi * svr;
      for (int j = 0; j < NS; ++j) { m.re[2 * j] += ar; m.im[2 * j] += ai; }
      svr += NS * ar; svi += NS * ai;
    }
    if (m.kxh != 0) {
      const double yr = sub ? m.yrh : m.yr1, yi = sub ? m.yih : m.yi1;
      const double ar = yr * shr - yi * shi, ai = yr * shi + yi * shr;
      for (int j = 0; j < NS; ++j) { m.re[2 * j + 1] += ar; m.im[2 * j + 1] += ai; }
      shr += NS * ar; shi += NS * ai;
    }
    if (m.kvv != 0 || m.khh != 0 || m.kvh != 0) {
      const double av = dt * m.kvv, ah = dt * m.khh, ax = dt * m.kvh;
      const double dvr = av * svr + ax * shr, dvi = av * svi + ax * shi;   // drain on vertical
      const double dhr = ax * svr + ah * shr, dhi = ax * svi + ah * shi;   // drain on horizontal
      for (int j = 0; j < NS; ++j) {
        m.re[2 * j] -= dvr; m.im[2 * j] -= dvi;
        m.re[2 * j + 1] -= dhr; m.im[2 * j + 1] -= dhi;
      }
      svr -= NS * dvr; shr -= NS * dhr;   // (only the real parts are needed for the output)
    }
    return m.kappa * (svr + hOut_ * shr);
  }

  double step(Mode& m, const double* c, const double* s, double dt, bool sub) {
    switch (ns_) {
      case 1: return stepMode<1>(m, c, s, dt, sub);
      case 2: return stepMode<2>(m, c, s, dt, sub);
      default: return stepMode<3>(m, c, s, dt, sub);
    }
  }

  template <int NS>
  double stepFreeN() {
    const double dt = 1.0 / sr_;
    double y = 0;
    if (gv_ == 1 && gh_ == 1) {
      for (int n = 0; n < nModes_; ++n)
        if (m_[n].on) y += stepMode<NS>(m_[n], m_[n].c1, m_[n].s1, dt);
    } else {
      for (int n = 0; n < nModes_; ++n)
        if (m_[n].on) y += stepMode<NS, true>(m_[n], m_[n].c1, m_[n].s1, dt, false, gv_, gh_);
    }
    return y;
  }

  double stepFree() {
    switch (ns_) {
      case 1: return stepFreeN<1>();
      case 2: return stepFreeN<2>();
      default: return stepFreeN<3>();
    }
  }

  // One audio sample of the strike: sub_ split steps (hammer_fit.py's _strike, with loss and bridge).
  double stepStrike() {
    normalize();
    const double h = 1.0 / (sr_ * sub_);
    const double kick = 2.0 / ms_;
    double y = 0;
    for (int st = 0; st < sub_; ++st) {
      kickAll(0.5 * h, kick);
      double ys[kMaxStrings] = {};
      y = 0;
      for (int n = 0; n < nModes_; ++n) {
        Mode& m = m_[n];
        y += step(m, m.ch, m.sh, h, true);
        for (int j = 0; j < ns_; ++j) ys[j] += m.phi * (cosT_ * m.re[2 * j] + tilt_ * m.re[2 * j + 1]);
      }
      eta_ += vh_ * h;
      bool any = false;
      double ftot = 0, gapMin = 1e30;
      for (int j = 0; j < ns_; ++j) {
        const double d = eta_ - ys[j];
        force_[j] = d > 0 ? Kj_[j] * std::pow(d, hm_.p) : 0.0;
        any = any || d > 0;
        ftot += force_[j];
        gapMin = std::min(gapMin, ys[j] - eta_);
        reach_ = std::max(reach_, std::abs(ys[j]));
      }
      if (any) {
        if (!inContact_) ++stats_.contacts;
        stats_.contactSec += h;
        stats_.maxForce = std::max(stats_.maxForce, ftot);
      }
      inContact_ = any;
      kickAll(0.5 * h, kick);
      hammerTime_ += h;
      if ((!any && vh_ < 0 && gapMin > 3 * reach_ && stats_.contacts > 0) || hammerTime_ > 0.03) {
        hammerOn_ = false;
        stats_.exitSpeed = vh_;
        // the rest of this audio sample at the sub-step rate keeps the time exact
        for (int r = st + 1; r < sub_; ++r) {
          y = 0;
          for (int n = 0; n < nModes_; ++n) y += step(m_[n], m_[n].ch, m_[n].sh, h, true);
        }
        break;
      }
    }
    return y;
  }

  void kickAll(double hk, double kick) {
    double ftot = 0;
    for (int j = 0; j < ns_; ++j) ftot += force_[j];
    if (ftot == 0) return;
    for (int n = 0; n < nModes_; ++n) {
      Mode& m = m_[n];
      for (int j = 0; j < ns_; ++j)
        if (force_[j] != 0) {                                   // u += ..., z = q - i u
          m.im[2 * j] -= hk * kick * m.phi * cosT_ * force_[j] / m.wc[2 * j];
          if (tilt_ != 0) m.im[2 * j + 1] -= hk * kick * m.phi * tilt_ * force_[j] / m.wc[2 * j + 1];
        }
    }
    vh_ -= hk * ftot / hm_.mass;
  }

  // Skip partials that have decayed below the floor (checked once per block, after the strike).
  void cull() {
    for (int n = 0; n < nModes_; ++n) {
      Mode& m = m_[n];
      if (!m.on) continue;
      const double f2 = sp_.floor * sp_.floor / (m.kappa * m.kappa * scale_ * scale_ + 1e-300);
      double e = 0;
      for (int i = 0; i < nc_; ++i) e = std::max(e, m.re[i] * m.re[i] + m.im[i] * m.im[i]);
      if (e < f2) { clearMode(m); }
    }
  }

  StringParams sp_;
  HammerParams hm_;
  double sr_ = 48000;
  int sub_ = 4;
  int nModes_ = 0, ns_ = 1, nc_ = 2;
  double ms_ = 0.02, hOut_ = 0;
  Mode m_[kMaxModes];
  double scale_ = 1;      // a common factor on every mode (the damper's extra loss)
  double extra_ = 1;      // per-sample factor of that extra loss
  double gv_ = 1, gh_ = 1;  // per-sample factors of what each polarisation loses beyond the common part
  // hammer
  bool hammerOn_ = false, inContact_ = false;
  double Kj_[kMaxStrings] = {}, vh_ = 0, eta_ = 0, reach_ = 1e-12, hammerTime_ = 0;
  double tilt_ = 0, cosT_ = 1;
  double force_[kMaxStrings] = {};
  StrikeStats stats_;
};

}  // namespace pm
