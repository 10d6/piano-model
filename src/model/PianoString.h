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
#include <cstdint>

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
  double phantom = 0;      // N/m^2: the stretching's tension on the bridge per sum of n^2 q_n^2 (0: none).
                           // Its 2 f_n components are the bass's phantom partials (KB §2.5, milestone 7)
  double longRatio = 0;    // the first longitudinal mode over f0 (0: the stretching stays quasi-static)
  double longQ = 30;       // the longitudinal modes' Q (milestone 10)
  const double* gRatio = nullptr;           // per partial: the bridge's conductances x this (the board's
                                            // Re Y at the partial over its mean); null: 1
  double bDev[kMaxStrings] = {0, 0, 0};     // each string's inharmonicity re B (fraction): partial n's
                                            // detuning between strings grows as B n^2
  double Gv = 0;           // s/kg: the bridge's vertical conductance (0: no bridge, uncoupled)
  double Gh = 0;           // s/kg: horizontal
  double Gvh = 0;          // s/kg: vertical-horizontal cross term (|Gvh| <= sqrt(Gv Gh): passive)
  double Xv = 0;           // s/kg: the vertical admittance's reactive part (> 0: spring-like)
  double Xh = 0;           // s/kg: the horizontal admittance's reactive part
  double xSpread = 0;      // the bridge's reactance as it varies from partial to partial with the board's modes
                           // (RMS re Gv, each polarisation its own): a partial's beating is not its neighbour's
  double xString = 0;      // the same between a unison's strings, each on its own point of the bridge (RMS re Gv)
  uint32_t seed = 1;       // the key's own draw of both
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
  double feltMass = 0;     // the felt layer's share of the head's mass (0: a rigid head, as fitted)
  double feltHz = 0;       // Hz: the felt layer's resonance on its spring to the core (the underfelt):
                           // a mechanical low-pass between the core's push and the string
  double loss = 0;         // s/m: the felt's own loss (Hunt-Crossley): F = K d^p (1 + loss d'), d' the
                           // compression's speed; it takes most from fast, short contacts (the treble)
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
    stCoef_ = 1 - std::exp(-2 * kPi * 20.0 / sampleRate);   // (setup sets it per key: f0 / 2)
    sub_ = std::max(1, int(std::ceil(strikeRate / sampleRate - 1e-9)));
  }

  // (Re)build the modes for these parameters. Mode state is kept (a ringing key can be re-voiced).
  void setup(const StringParams& s) {
    sp_ = s;
    // the stretching's slow part (its step at the strike and its envelope) is a load the board barely
    // radiates: high-passed at f0 / 2, below its lowest components (the difference tones near f0).
    // At 20 Hz it reached the output as a thump growing as the square of the blow (milestone 10)
    stCoef_ = 1 - std::exp(-2 * kPi * 0.5 * s.f0 / sr_);
    nLong_ = nLongAll_ = 0;
    if (s.phantom != 0 && s.longRatio > 0) {   // longitudinal modes below 5 kHz (where the partials stop)
      const double fl = s.longRatio * s.f0;
      const double hr = sr_ / kLongDecim;   // the modes run at a third of the rate
      nLong_ = nLongAll_ = std::clamp(int(std::min(5000.0, 0.4 * hr) / fl), 0, kMaxLong);
      for (int k = 1; k <= nLong_; ++k) {
        const double w = 2 * kPi * fl * k, sig = w / (2 * s.longQ);
        const double r = std::exp(-sig / hr), wd = std::sqrt(std::max(0.0, w * w - sig * sig));
        la1_[k] = 2 * r * std::cos(wd / hr);
        la2_[k] = r * r;
        lb_[k] = 1 - la1_[k] + la2_[k];   // unity at DC: below f_L, w_k follows g_k
      }
    }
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
    uint32_t rng = s.seed * 2654435769u + 1u;
    auto uniform = [&rng]() { rng = rng * 1664525u + 1013904223u; return ((rng >> 8) + 0.5) * (1.0 / 16777216.0); };
    auto normal = [&uniform]() { const double a = uniform(); return std::sqrt(-2 * std::log(a)) * std::cos(2 * kPi * uniform()); };
    int n = 0;
    while (n < kMaxModes) {
      const double k = n + 1;
      const double stiff = std::sqrt(1.0 + s.B * k * k);
      const double f = k * s.f0 * stiff;
      if (f >= fTop && n > 0) break;
      w_[n] = 2 * kPi * f;
      n2_[n] = k * k;
      phi_[n] = std::sin(k * kPi * s.x0);
      const double sig = s.b1 + s.b3 * w_[n] * w_[n];
      // bridge force per unit displacement: T n pi / L cos(n pi), T / L = 4 f0^2 m_s
      kappa_[n] = 4.0 * s.f0 * s.f0 * ms_ * kPi * k * ((n % 2) ? 1.0 : -1.0);
      const double c = 4.0 * s.f0 * s.f0 * ms_ / (stiff * stiff);
      const double gr = s.gRatio ? s.gRatio[n] : 1.0;
      kvv_[n] = c * s.Gv * gr; kvh_[n] = c * s.Gvh * gr; khh_[n] = c * s.Gh * gr;
      const double kx = c * (s.Xv + s.Gv * s.xSpread * normal()), kxh = c * (s.Xh + s.Gv * s.xSpread * normal());
      double own[kMaxStrings];   // rad/s
      for (double& o : own) o = c * s.Gv * s.xString * normal();
      const double lift = s.promptTuned ? ns_ * kx : 0.0;   // rad/s
      {
        const double cOverK = ((n % 2) ? 1.0 : -1.0) / (kPi * k * stiff * stiff);   // c_n / kappa_n
        const double ph = w_[n] * driveDelay_ * dt;
        drr_[n] = -2 * dt * cOverK * std::cos(ph);
        dri_[n] = -2 * dt * cOverK * std::sin(ph);
      }
      xr1_[n] = (std::cos(ns_ * kx * dt) - 1) / ns_; xi1_[n] = -std::sin(ns_ * kx * dt) / ns_;
      xrh_[n] = (std::cos(ns_ * kx * h) - 1) / ns_;  xih_[n] = -std::sin(ns_ * kx * h) / ns_;
      yr1_[n] = (std::cos(ns_ * kxh * dt) - 1) / ns_; yi1_[n] = -std::sin(ns_ * kxh * dt) / ns_;
      yrh_[n] = (std::cos(ns_ * kxh * h) - 1) / ns_;  yih_[n] = -std::sin(ns_ * kxh * h) / ns_;
      for (int i = 0; i < nc_; ++i) {
        const double bj = s.B * (1 + s.bDev[i / 2]);
        const double w = w_[n] * ratio[i] * std::sqrt((1 + bj * k * k) / (1 + s.B * k * k)) + lift + own[i / 2];
        wc_[i][n] = w;
        const double d1 = std::exp(-sig * dt), dh = std::exp(-sig * h);
        c1_[i][n] = d1 * std::cos(w * dt); s1_[i][n] = d1 * std::sin(w * dt);
        ch_[i][n] = dh * std::cos(w * h);  sh_[i][n] = dh * std::sin(w * h);
      }
      ++n;
    }
    for (int i = n; i < nModes_; ++i) clearMode(i);
    nModes_ = n;
    for (double& g : heard_) g = 0;
    top_ = std::min(top_, nModes_);
  }

  // Strike the strings now with this hammer at speed v (m/s). Ringing strings are struck as they are.
  void strike(const HammerParams& h, double v) {
    nLong_ = nLongAll_;   // a new blow rings them again
    lPeak_ = 0;
    normalize();
    hm_ = h;
    const double K = h.mass * h.a / std::pow(kFeltD0, h.p) / ns_;
    for (int j = 0; j < ns_; ++j) Kj_[j] = K * std::max(0.0, 1.0 + h.uneven[j]);
    tilt_ = std::clamp(h.tilt, 0.0, 0.5);
    cosT_ = std::sqrt(1 - tilt_ * tilt_);
    vh_ = v;
    vc_ = v;               // the core (two-mass head): moving with the felt, its spring relaxed
    twoMass_ = h.feltMass > 0 && h.feltHz > 0;
    if (twoMass_) {
      mf_ = h.mass * std::clamp(h.feltMass, 0.01, 0.9);
      mc_ = h.mass - mf_;
      kc_ = mf_ * std::pow(2 * kPi * h.feltHz, 2);
    }
    double y[kMaxStrings];
    contactDisplacements(y);
    eta_ = 1e30;
    for (int j = 0; j < ns_; ++j)   // touching the nearest string it strikes (una corda: a string it misses)
      if (Kj_[j] > 0 || j == ns_ - 1) eta_ = std::min(eta_, y[j]);
    ec_ = eta_;
    for (int j = 0; j < ns_; ++j) force_[j] = 0;
    reach_ = 1e-12;
    inContact_ = false;
    hammerOn_ = true;
    hammerTime_ = 0;
    stats_ = {};
    for (int n = 0; n < nModes_; ++n) on_[n] = true;
    top_ = nModes_;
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

  // Partial n's (0-based) gain in process's `heard` output; 1 after setup.
  void setHeard(int n, double gain) { heard_[n] = gain - 1; }
  double modeHz(int n) const { return w_[n] / (2 * kPi); }

  // The delay (samples) of the bridge velocity process() is given; each partial's drive is turned
  // forward by e^{i w D}, exact for what lies near the partial's own frequency (all a mode responds to).
  void setDriveDelay(int samples) { driveDelay_ = samples; }

  // Advance n samples, adding gain x the output (N) into out.
  // vExt (optional): the bridge's velocity at this key from every other string (m/s), D samples old
  // (setDriveDelay): it drives each string's partials as the unison's strings drive each other
  // (milestone 6: what the pedal's free strings give back).
  // heard (optional): the same output with each partial x its setHeard gain, for the way to the microphones.
  void process(float* out, int n, double gain, const float* vExt = nullptr, float* heard = nullptr) {
    for (int i = 0; i < n; ++i) {
      double y;
      const bool striking = hammerOn_;
      if (striking) y = stepStrike();
      else y = stepFree();
      double colour = 0;
      if (heard)
        for (int m = 0; m < top_; ++m) colour += heard_[m] * y_[m];
      if (sp_.phantom != 0) y += stretching(!striking);   // the state as the output saw it
      if (nLong_ > 0) y += longitudinal();
      if (vExt && vExt[i] != 0) drive(vExt[i] / scale_);   // the state is stored over scale_
      scale_ *= extra_;
      out[i] += float(gain * scale_ * y);
      if (heard) heard[i] += float(gain * scale_ * (y + colour));
    }
    if (!hammerOn_) cull();
  }

  // The output's amplitude envelope (N): root-sum-square over partials of |bridge term|.
  double level() const {
    double e = 0;
    for (int n = 0; n < top_; ++n) {
      if (!on_[n]) continue;
      double re, im;
      partialSum(n, re, im);
      e += kappa_[n] * kappa_[n] * (re * re + im * im);
    }
    return std::sqrt(e) * scale_;
  }

  // Partial n's output as a complex amplitude (N): |.| is its envelope (beats included).
  void partialOutput(int n, double& re, double& im) const {
    partialSum(n, re, im);
    re *= kappa_[n] * scale_;
    im *= kappa_[n] * scale_;
  }

  // Mode n's vertical displacement amplitude (m) on string j, or summed over the strings (j < 0).
  double modeAmplitude(int n, int j = -1) const {
    double re = 0, im = 0;
    for (int s = 0; s < ns_; ++s)
      if (j < 0 || s == j) { re += re_[2 * s][n]; im += im_[2 * s][n]; }
    if (j < 0 && ns_ > 1) return std::sqrt(re * re + im * im) * scale_ / ns_;
    return std::sqrt(re * re + im * im) * scale_;
  }
  double componentAmplitude(int n, int comp) const { return std::hypot(re_[comp][n], im_[comp][n]) * scale_; }
  double modeFreq(int n) const { return w_[n] / (2 * kPi); }
  double componentFreq(int n, int comp) const { return wc_[comp][n] / (2 * kPi); }
  int modes() const { return nModes_; }
  int strings() const { return ns_; }
  int activeModes() const {
    int c = 0;
    for (int n = 0; n < nModes_; ++n) c += on_[n];
    return c;
  }
  bool hammerActive() const { return hammerOn_; }
  const StrikeStats& stats() const { return stats_; }
  double hammerSpeed() const { return vh_; }
  // The head's energy (J): kinetic, and with a felt layer its two masses' and the underfelt spring's.
  double hammerEnergy() const {
    if (!twoMass_) return 0.5 * hm_.mass * vh_ * vh_;
    return 0.5 * mf_ * vh_ * vh_ + 0.5 * mc_ * vc_ * vc_ + 0.5 * kc_ * (ec_ - eta_) * (ec_ - eta_);
  }

  // The strings' vibrational energy (J): each component's modal mass m_s / 2 times w^2 |z|^2 / 2.
  double energy() const {
    double e = 0;
    for (int n = 0; n < nModes_; ++n)
      for (int i = 0; i < nc_; ++i)
        e += wc_[i][n] * wc_[i][n] * (re_[i][n] * re_[i][n] + im_[i][n] * im_[i][n]);
    return 0.25 * ms_ * e * scale_ * scale_;
  }

  void clear() {
    for (int n = 0; n < kMaxModes; ++n) clearMode(n);
    scale_ = 1;
    extra_ = 1;
    gv_ = gh_ = 1;
    stLow_ = 0;
    for (int k = 0; k <= kMaxLong; ++k) lw1_[k] = lw2_[k] = lg_[k] = 0;
    lPhase_ = kLongDecim - 1;   // the first sample computes
    lOut_ = lSlope_ = lPeak_ = 0;
    hammerOn_ = false;
    top_ = 0;
  }

 private:
  // Layout: every per-partial quantity is an array over the partials, and each component's state
  // and coefficients one array over the partials too, so each step is a loop over partials with no
  // dependence between them, which the compiler vectorises.

  void clearMode(int n) {
    for (int i = 0; i < kMaxComps; ++i) re_[i][n] = im_[i][n] = 0;
    on_[n] = false;
  }

  void partialSum(int n, double& re, double& im) const {
    re = im = 0;
    for (int j = 0; j < ns_; ++j) {
      re += re_[2 * j][n] + hOut_ * re_[2 * j + 1][n];
      im += im_[2 * j][n] + hOut_ * im_[2 * j + 1][n];
    }
  }

  void normalize() {
    if (scale_ == 1) return;
    for (int i = 0; i < nc_; ++i)
      for (int n = 0; n < nModes_; ++n) { re_[i][n] *= scale_; im_[i][n] *= scale_; }
    scale_ = 1;
  }

  // Each string's displacement at the strike point along the blow's direction.
  void contactDisplacements(double* y) const {
    for (int j = 0; j < ns_; ++j) y[j] = 0;
    for (int n = 0; n < nModes_; ++n)
      for (int j = 0; j < ns_; ++j) y[j] += phi_[n] * (cosT_ * re_[2 * j][n] + tilt_ * re_[2 * j + 1][n]);
    for (int j = 0; j < ns_; ++j) y[j] *= scale_;
  }

  // One step of partials [0, top): each component's rotation by (c, s), then the bridge over dt: its
  // reactive parts exactly (z_j += (e^{-i N c X dt} - 1) / N S, unitary), its conductances as an
  // explicit drain (passive at these rates). Each partial's output term goes to y_[n]. NS (the
  // number of strings) and DAMP (a damper's per-polarisation factors gv, gh in play) are
  // compile-time constants, so the loops over the strings unroll and an undamped string doesn't pay
  // for the damper. Partials that have been culled are zero and stay zero.
  template <int NS, bool DAMP, bool SUB, bool STRETCH = false>
  void stepAll(double dt, double gv = 1, double gh = 1) {
    double (*__restrict C)[kMaxModes] = SUB ? ch_ : c1_;
    double (*__restrict S)[kMaxModes] = SUB ? sh_ : s1_;
    const double* __restrict xr = SUB ? xrh_ : xr1_;
    const double* __restrict xi = SUB ? xih_ : xi1_;
    const double* __restrict yr = SUB ? yrh_ : yr1_;
    const double* __restrict yi = SUB ? yih_ : yi1_;
    const double hOut = hOut_;
    const int top = top_;
    for (int n = 0; n < top; ++n) {
      double svr = 0, svi = 0, shr = 0, shi = 0;
      for (int j = 0; j < NS; ++j) {
        const int v = 2 * j, h = 2 * j + 1;
        double rv = C[v][n] * re_[v][n] - S[v][n] * im_[v][n], iv = C[v][n] * im_[v][n] + S[v][n] * re_[v][n];
        double rh = C[h][n] * re_[h][n] - S[h][n] * im_[h][n], ih = C[h][n] * im_[h][n] + S[h][n] * re_[h][n];
        if constexpr (DAMP) { rv *= gv; iv *= gv; rh *= gh; ih *= gh; }
        re_[v][n] = rv; im_[v][n] = iv; re_[h][n] = rh; im_[h][n] = ih;
        svr += rv; svi += iv; shr += rh; shi += ih;
      }
      {
        const double ar = xr[n] * svr - xi[n] * svi, ai = xr[n] * svi + xi[n] * svr;
        for (int j = 0; j < NS; ++j) { re_[2 * j][n] += ar; im_[2 * j][n] += ai; }
        svr += NS * ar; svi += NS * ai;
      }
      {
        const double ar = yr[n] * shr - yi[n] * shi, ai = yr[n] * shi + yi[n] * shr;
        for (int j = 0; j < NS; ++j) { re_[2 * j + 1][n] += ar; im_[2 * j + 1][n] += ai; }
        shr += NS * ar; shi += NS * ai;
      }
      const double av = dt * kvv_[n], ah = dt * khh_[n], ax = dt * kvh_[n];
      const double dvr = av * svr + ax * shr, dvi = av * svi + ax * shi;   // drain on vertical
      const double dhr = ax * svr + ah * shr, dhi = ax * svi + ah * shi;   // drain on horizontal
      for (int j = 0; j < NS; ++j) {
        re_[2 * j][n] -= dvr; im_[2 * j][n] -= dvi;
        re_[2 * j + 1][n] -= dhr; im_[2 * j + 1][n] -= dhi;
      }
      svr -= NS * dvr; shr -= NS * dhr;   // (only the real parts are needed for the output)
      y_[n] = kappa_[n] * (svr + hOut * shr);
      if constexpr (STRETCH) {   // the stretching's n^2 q^2, while the partial is at hand (stretching())
        double e = 0;
        for (int j = 0; j < 2 * NS; ++j) e += re_[j][n] * re_[j][n];
        st_[n] = n2_[n] * e;
      }
    }
  }

  void drive(double v) {
    for (int j = 0; j < ns_; ++j) {
      double* __restrict re = re_[2 * j];
      double* __restrict im = im_[2 * j];
      for (int n = 0; n < top_; ++n) {
        const double on = on_[n] ? v : 0.0;
        re[n] += drr_[n] * on;
        im[n] += dri_[n] * on;
      }
    }
  }

  // The string's stretching: its tension rises by (EA / 2L) times the integral of y'^2, which for
  // modes is a sum of n^2 q_n^2 (each polarisation, each string); quadratic, so at 2 f_n (and a slow
  // part, the bridge's steady load, high-passed out: it doesn't radiate). Returns that force (N),
  // in the output's units (before scale_ and gain, as y_).
  double stretching(bool fused) {
    double e = stretch_;
    if (!fused) {
      e = 0;
      for (int i = 0; i < nc_; ++i) {
        const double* __restrict re = re_[i];
        for (int n = 0; n < top_; ++n) e += n2_[n] * re[n] * re[n];
      }
    }
    const double t = sp_.phantom * e * scale_;   // the output gets x scale_ once more in process
    stLow_ += stCoef_ * (t - stLow_);
    return t - stLow_;
  }

  // The longitudinal modes (milestone 10; KB §2.5, Bank & Sujbert 2005). The stretching's force along
  // the string, (ES/2) d/dx (y_x^2), projected on longitudinal mode k (sin k pi x / L) gathers the
  // partial pairs n, n + k and n, k - n: S_k = 2 sum n (n+k) y_n y_{n+k} + sum_{n<k} n (k-n) y_n y_{k-n}
  // (each polarisation, each string: a unison's longitudinal modes share a frequency, so one
  // resonator per k takes them all). Mode k's bridge force, quasi-statically, is g_k = -(-1)^k P S_k
  // (P = sp_.phantom), and summed over k that is the uniform stretching above; so only each mode's
  // departure from it is added here: w_k rings at k f_L with Q, driven to g_k, and w_k - g_k goes to
  // the bridge. Below f_L it is ≈ 0 (the phantoms stay stretching()'s); at the strike, the tension's
  // sudden rise rings the modes for tens of ms, as the square of the blow.
  double longitudinal() {
    if (++lPhase_ < kLongDecim) return lOut_ + lSlope_ * lPhase_ / kLongDecim;   // computed every 3rd sample
    lPhase_ = 0;                                                                   // and interpolated
    const double s2 = scale_ * scale_;
    const int nt = std::min(top_, kLongPartials);
    double S[kMaxLong + 1] = {};   // all the lags in one pass: independent accumulators
    double u[kLongPartials + kMaxLong] = {};   // zero past nt, so u[i + k] needs no test
    for (int c = 0; c < nc_; ++c) {   // u_n = n y_n: S_k = 2 sum u_n u_{n+k} + sum_{n<k} u_n u_{k-n}
      const double* __restrict re = re_[c];
      for (int i = 0; i < nt; ++i) u[i] = (i + 1.0) * re[i];
      double a[kMaxLong] = {};
      const int nl = nLong_;
      for (int i = 0; i < nt; ++i) {
        const double ui = u[i];
        for (int k = 0; k < nl; ++k) a[k] += ui * u[i + k + 1];   // independent accumulators
      }
      for (int k = 1; k <= nLong_; ++k) {
        double sum = 0;
        for (int i = 0; i < k - 1; ++i) sum += u[i] * u[k - 2 - i];
        S[k] += 2 * a[k - 1] + sum;
      }
    }
    double out = 0, drive = 0;
    for (int k = 1; k <= nLong_; ++k) {
      double g = ((k & 1) ? 1.0 : -1.0) * sp_.phantom * S[k] * s2;   // -(-1)^k P S_k (N)
      if (std::abs(g) < 1e-30) g = 0;
      drive += std::abs(g);
      double w = la1_[k] * lw1_[k] - la2_[k] * lw2_[k] + lb_[k] * lg_[k];
      if (std::abs(w) < 1e-30) w = 0;   // no denormals as a note dies away
      lw2_[k] = lw1_[k];
      lw1_[k] = w;
      out += w - lg_[k];
      lg_[k] = g;
    }
    // Quadratic in the motion: once the drive is 60 dB under its peak (the strings 30 dB down), what
    // the modes add is inaudible, and they stop being computed (as a partial is culled)
    lPeak_ = std::max(lPeak_, drive);
    if (!hammerOn_ && drive < 1e-3 * lPeak_) nLong_ = 0;
    out /= scale_;   // process multiplies by scale_
    lSlope_ = out - lOut_;
    lOut_ = out;
    return out;
  }

  // The output: the partials' terms summed in order.
  double sumOutput() const {
    double y = 0;
    for (int n = 0; n < top_; ++n) y += y_[n];
    return y;
  }

  template <int NS>
  double stepFreeN() {
    const double dt = 1.0 / sr_;
    if (sp_.phantom != 0) {
      if (gv_ == 1 && gh_ == 1) stepAll<NS, false, false, true>(dt);
      else stepAll<NS, true, false, true>(dt, gv_, gh_);
      double e = 0;
      for (int n = 0; n < top_; ++n) e += st_[n];
      stretch_ = e;
    } else if (gv_ == 1 && gh_ == 1) stepAll<NS, false, false>(dt);
    else stepAll<NS, true, false>(dt, gv_, gh_);
    return sumOutput();
  }

  double stepFree() {
    switch (ns_) {
      case 1: return stepFreeN<1>();
      case 2: return stepFreeN<2>();
      default: return stepFreeN<3>();
    }
  }

  void stepSub(double h) {
    switch (ns_) {
      case 1: stepAll<1, false, true>(h); break;
      case 2: stepAll<2, false, true>(h); break;
      default: stepAll<3, false, true>(h); break;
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
      stepSub(h);
      y = sumOutput();
      double ys[kMaxStrings] = {}, vs[kMaxStrings] = {};
      for (int n = 0; n < nModes_; ++n)
        for (int j = 0; j < ns_; ++j) ys[j] += phi_[n] * (cosT_ * re_[2 * j][n] + tilt_ * re_[2 * j + 1][n]);
      if (hm_.loss != 0)   // the strings' speed at the strike point, along the blow: q' = -w Im z
        for (int n = 0; n < nModes_; ++n)
          for (int j = 0; j < ns_; ++j)
            vs[j] -= phi_[n] * (cosT_ * wc_[2 * j][n] * im_[2 * j][n] + tilt_ * wc_[2 * j + 1][n] * im_[2 * j + 1][n]);
      eta_ += vh_ * h;
      if (twoMass_) ec_ += vc_ * h;
      bool any = false;
      double ftot = 0, gapMin = 1e30;
      for (int j = 0; j < ns_; ++j) {
        const double d = eta_ - ys[j];
        force_[j] = d > 0 ? Kj_[j] * std::pow(d, hm_.p) * std::max(0.0, 1 + hm_.loss * (vh_ - vs[j])) : 0.0;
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
      const double vOut = twoMass_ ? (mf_ * vh_ + mc_ * vc_) / hm_.mass : vh_;   // the head's centre of mass
      if ((!any && vOut < 0 && gapMin > 3 * reach_ && stats_.contacts > 0) || hammerTime_ > 0.03) {
        hammerOn_ = false;
        stats_.exitSpeed = vOut;
        // the rest of this audio sample at the sub-step rate keeps the time exact
        for (int r = st + 1; r < sub_; ++r) {
          stepSub(h);
          y = sumOutput();
        }
        break;
      }
    }
    return y;
  }

  void kickAll(double hk, double kick) {
    double ftot = 0;
    for (int j = 0; j < ns_; ++j) ftot += force_[j];
    if (twoMass_) {   // the core pushes the felt layer through its spring, the strings push back on the felt
      const double fk = kc_ * (ec_ - eta_);
      vh_ += hk * (fk - ftot) / mf_;
      vc_ -= hk * fk / mc_;
    }
    if (ftot == 0) return;
    for (int j = 0; j < ns_; ++j) {
      if (force_[j] == 0) continue;                             // u += ..., z = q - i u
      const double fv = hk * kick * cosT_ * force_[j], fh = hk * kick * tilt_ * force_[j];
      for (int n = 0; n < nModes_; ++n) {
        im_[2 * j][n] -= fv * phi_[n] / wc_[2 * j][n];
        if (tilt_ != 0) im_[2 * j + 1][n] -= fh * phi_[n] / wc_[2 * j + 1][n];
      }
    }
    if (!twoMass_) vh_ -= hk * ftot / hm_.mass;
  }

  // Skip partials that have decayed below the floor (checked once per block, after the strike), and
  // shorten the loops to the highest partial still sounding.
  void cull() {
    for (int n = 0; n < top_; ++n) {
      if (!on_[n]) continue;
      const double f2 = sp_.floor * sp_.floor / (kappa_[n] * kappa_[n] * scale_ * scale_ + 1e-300);
      double e = 0;
      for (int i = 0; i < nc_; ++i) e = std::max(e, re_[i][n] * re_[i][n] + im_[i][n] * im_[i][n]);
      if (e < f2) clearMode(n);
    }
    while (top_ > 0 && !on_[top_ - 1]) --top_;
  }

  StringParams sp_;
  HammerParams hm_;
  double sr_ = 48000;
  int sub_ = 4;
  int nModes_ = 0, ns_ = 1, nc_ = 2, top_ = 0;
  double ms_ = 0.02, hOut_ = 0;
  // per partial
  double heard_[kMaxModes] = {};   // each partial's gain on the way to the microphones, less 1
  double w_[kMaxModes] = {}, phi_[kMaxModes] = {}, kappa_[kMaxModes] = {};
  double kvv_[kMaxModes] = {}, kvh_[kMaxModes] = {}, khh_[kMaxModes] = {};       // c_n G (1/s)
  double xr1_[kMaxModes] = {}, xi1_[kMaxModes] = {}, xrh_[kMaxModes] = {}, xih_[kMaxModes] = {};   // exact reactive step:
  double yr1_[kMaxModes] = {}, yi1_[kMaxModes] = {}, yrh_[kMaxModes] = {}, yih_[kMaxModes] = {};   // (e^{-i N c X dt} - 1) / N
  bool on_[kMaxModes] = {};
  double n2_[kMaxModes] = {};       // n^2
  double st_[kMaxModes] = {};       // each partial's n^2 q^2 (summed over components) after a free step
  double stretch_ = 0;
  double stLow_ = 0, stCoef_ = 0;   // the stretching's slow part (one pole, f0 / 2)
  // longitudinal modes; the partials that drive them (a struck string's displacement falls ≈ 1/n^2, so
  // n y_n's lag products converge fast: partials 1-24 carry nearly all of S_k); computed at a third of
  // the rate (16 kHz at 48: the modes stop at 5 kHz), the output interpolated between
  static constexpr int kMaxLong = 8, kLongPartials = 24, kLongDecim = 3;
  int nLong_ = 0, nLongAll_ = 0, lPhase_ = 0;   // the modes computed now; the key's
  double lOut_ = 0, lSlope_ = 0, lPeak_ = 0;
  double la1_[kMaxLong + 1] = {}, la2_[kMaxLong + 1] = {}, lb_[kMaxLong + 1] = {};
  double lw1_[kMaxLong + 1] = {}, lw2_[kMaxLong + 1] = {}, lg_[kMaxLong + 1] = {};
  double drr_[kMaxModes] = {}, dri_[kMaxModes] = {};   // the bridge's drive per partial (delay-turned)
  int driveDelay_ = 0;
  double y_[kMaxModes] = {};       // each partial's output term this step
  // per component and partial
  double wc_[kMaxComps][kMaxModes] = {};
  double c1_[kMaxComps][kMaxModes] = {}, s1_[kMaxComps][kMaxModes] = {};
  double ch_[kMaxComps][kMaxModes] = {}, sh_[kMaxComps][kMaxModes] = {};
  double re_[kMaxComps][kMaxModes] = {}, im_[kMaxComps][kMaxModes] = {};   // z = q - i q'/w: q = re
  double scale_ = 1;      // a common factor on every mode (the damper's extra loss)
  double extra_ = 1;      // per-sample factor of that extra loss
  double gv_ = 1, gh_ = 1;  // per-sample factors of what each polarisation loses beyond the common part
  // hammer
  bool hammerOn_ = false, inContact_ = false;
  double Kj_[kMaxStrings] = {}, vh_ = 0, eta_ = 0, reach_ = 1e-12, hammerTime_ = 0;
  bool twoMass_ = false;
  double ec_ = 0, vc_ = 0, mf_ = 0, mc_ = 0, kc_ = 0;   // the core of a two-mass head (eta_, vh_: its felt)
  double tilt_ = 0, cosT_ = 1;
  double force_[kMaxStrings] = {};
  StrikeStats stats_;
};

}  // namespace pm
