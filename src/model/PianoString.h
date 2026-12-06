// A struck piano string: a stiff, lossy string as its transverse modes, struck by a felt hammer.
//
//   q_n'' + 2 sigma_n q_n' + w_n^2 q_n = (2 / Ms) phi_n F        w_n = 2 pi n f0 sqrt(1 + B n^2)
//   m_h eta'' = -F                                               phi_n = sin(n pi x0)
//   F = K delta^p while delta = eta - sum(phi_n q_n) > 0         sigma_n = b1 + b3 w_n^2
//
// q_n is mode n's displacement (m, at an antinode), Ms the struck strings' total mass (each mode's
// modal mass is Ms / 2), eta the hammer's position, x0 the strike point as a fraction of the
// length. Hinged ends, a point contact, one polarisation, no felt loss: the model of
// instrument-research's tools/analysis/hammer_fit.py (KB §10.12), so the hammers fitted there
// drop in. The felt's stiffness is given as `a`, its force per unit hammer mass at the reference
// compression kFeltD0, so K = m_h a / kFeltD0^p and p and the stiffness don't trade.
//
// Time stepping. Between strikes each mode is one exact damped rotation per sample. While the
// hammer is near the string, the hammer and the modes are integrated together at an oversampled
// rate (>= 192 kHz) with the same split step as hammer_fit.py: half a force kick, each mode's
// exact rotation, half a kick. The output, the force the string puts on the bridge, is read once
// per audio sample. The modes all lie below the audio Nyquist, so reading them there doesn't alias.
//
// Real-time safe: fixed-size arrays, no allocation; setup() is cheap (one pass over the modes).
#pragma once
#include <algorithm>
#include <cmath>

namespace pm {

constexpr int kMaxModes = 256;
constexpr double kFeltD0 = 5e-4;          // m: the felt stiffness's reference compression
constexpr double kPi = 3.14159265358979323846;

struct StringParams {
  double f0 = 261.6;     // Hz: the stiff-string series' f0 (f_n = n f0 sqrt(1 + B n^2))
  double B = 3e-4;       // inharmonicity
  double x0 = 0.12;      // strike point, fraction of the speaking length
  double Ms = 0.02;      // kg: total mass of the struck strings
  double b1 = 0.5;       // 1/s: loss, sigma(f) = b1 + b3 (2 pi f)^2, on amplitude
  double b3 = 2e-9;      // s
  double fMax = 16000;   // Hz: highest mode kept (also kept below 0.45 x the sample rate)
};

struct HammerParams {
  double mass = 0.008;   // kg
  double p = 2.25;       // felt exponent
  double a = 4000;       // m/s^2: felt force per unit hammer mass at kFeltD0
};

struct StrikeStats {     // what the last strike did (for tests and tools)
  double contactSec = 0;   // total time in contact
  int contacts = 0;        // separate contacts
  double exitSpeed = 0;    // hammer speed when the strike ended (negative: moving away)
  double maxForce = 0;     // N
};

class PianoString {
 public:
  // Sample rate of the output, and how finely the strike is integrated.
  void prepare(double sampleRate, double strikeRate = 192000.0) {
    sr_ = sampleRate;
    sub_ = std::max(1, int(std::ceil(strikeRate / sampleRate - 1e-9)));
  }

  // (Re)build the modes for these parameters. Mode state is kept, so a sounding string can be
  // retuned or re-voiced without a click (modes that no longer exist are dropped).
  void setup(const StringParams& s) {
    sp_ = s;
    const double fTop = std::min(s.fMax, 0.45 * sr_);
    int n = 0;
    while (n < kMaxModes) {
      const double k = n + 1;
      const double f = k * s.f0 * std::sqrt(1.0 + s.B * k * k);
      if (f >= fTop && n > 0) break;
      w_[n] = 2 * kPi * f;
      phi_[n] = std::sin(k * kPi * s.x0);
      sigma_[n] = s.b1 + s.b3 * w_[n] * w_[n];
      // bridge force of mode n at a hinged end: T dy/dx = T (n pi / L) q_n cos(n pi), and
      // T / L = 4 f0^2 Ms (the ideal string's T = 4 L^2 f0^2 mu, Ms = mu L)
      wout_[n] = 4.0 * s.f0 * s.f0 * s.Ms * kPi * k * ((n % 2) ? 1.0 : -1.0);
      setRot(n);
      ++n;
    }
    for (int i = n; i < nModes_; ++i) q_[i] = u_[i] = 0;
    nModes_ = n;
  }

  // Strike the string now with this hammer at speed v (m/s). A ringing string is struck as it is.
  void strike(const HammerParams& h, double v) {
    normalize();
    hm_ = h;
    K_ = h.mass * h.a / std::pow(kFeltD0, h.p);
    vh_ = v;
    eta_ = contactDisplacement();     // the hammer arrives touching the string
    force_ = 0;
    reach_ = 1e-12;
    inContact_ = false;
    hammerOn_ = true;
    hammerTime_ = 0;
    stats_ = {};
  }

  // Extra loss on every mode (1/s on amplitude), e.g. a damper: no change of frequency (KB §10.14).
  void setExtraLoss(double sigma) { extra_ = std::exp(-sigma / sr_); }

  // Advance n samples, adding gain x the bridge force (N) into out.
  void process(float* out, int n, double gain) {
    for (int i = 0; i < n; ++i) {
      if (hammerOn_) stepStrike();
      else stepFree();
      scale_ *= extra_;
      double y = 0;
      for (int k = 0; k < nModes_; ++k) y += wout_[k] * q_[k];
      out[i] += float(gain * scale_ * y);
    }
  }

  // The bridge force's amplitude envelope (N): the root-sum-square of every mode's contribution.
  double level() const {
    double e = 0;
    for (int k = 0; k < nModes_; ++k) e += wout_[k] * wout_[k] * (q_[k] * q_[k] + u_[k] * u_[k]);
    return std::sqrt(e) * scale_;
  }

  // Modal displacement amplitudes (m), for tests and tools.
  double modeAmplitude(int k) const { return std::sqrt(q_[k] * q_[k] + u_[k] * u_[k]) * scale_; }
  double modeFreq(int k) const { return w_[k] / (2 * kPi); }
  int modes() const { return nModes_; }
  bool hammerActive() const { return hammerOn_; }
  const StrikeStats& stats() const { return stats_; }
  // The string's vibrational energy (J): each mode's modal mass Ms/2 times w^2 amp^2 / 2.
  double energy() const {
    double e = 0;
    for (int k = 0; k < nModes_; ++k) e += w_[k] * w_[k] * (q_[k] * q_[k] + u_[k] * u_[k]);
    return 0.25 * sp_.Ms * e * scale_ * scale_;
  }
  double hammerSpeed() const { return vh_; }
  void clear() {
    for (int k = 0; k < kMaxModes; ++k) q_[k] = u_[k] = 0;
    scale_ = 1;
    hammerOn_ = false;
  }

 private:
  void setRot(int n) {
    const double dt = 1.0 / sr_, h = dt / sub_;
    const double d1 = std::exp(-sigma_[n] * dt), dh = std::exp(-sigma_[n] * h);
    c1_[n] = d1 * std::cos(w_[n] * dt);
    s1_[n] = d1 * std::sin(w_[n] * dt);
    ch_[n] = dh * std::cos(w_[n] * h);
    sh_[n] = dh * std::sin(w_[n] * h);
  }

  // The damper's running scale is folded into the state before a strike, so the hammer meets the
  // string's real displacement.
  void normalize() {
    for (int k = 0; k < nModes_; ++k) { q_[k] *= scale_; u_[k] *= scale_; }
    scale_ = 1;
  }

  double contactDisplacement() const {
    double y = 0;
    for (int k = 0; k < nModes_; ++k) y += phi_[k] * q_[k];
    return y * scale_;
  }

  void stepFree() {
    for (int k = 0; k < nModes_; ++k) {
      const double q = c1_[k] * q_[k] + s1_[k] * u_[k];
      u_[k] = c1_[k] * u_[k] - s1_[k] * q_[k];
      q_[k] = q;
    }
  }

  // One audio sample of the strike: sub_ split steps (hammer_fit.py's _strike, with loss).
  void stepStrike() {
    normalize();
    const double h = 1.0 / (sr_ * sub_);
    const double kick = 2.0 / sp_.Ms;
    for (int s = 0; s < sub_; ++s) {
      const double hk = 0.5 * h * force_;
      if (hk != 0) {
        for (int k = 0; k < nModes_; ++k) u_[k] += hk * kick * phi_[k] / w_[k];
        vh_ -= hk / hm_.mass;
      }
      double ys = 0;
      for (int k = 0; k < nModes_; ++k) {
        const double q = ch_[k] * q_[k] + sh_[k] * u_[k];
        u_[k] = ch_[k] * u_[k] - sh_[k] * q_[k];
        q_[k] = q;
        ys += phi_[k] * q;
      }
      eta_ += vh_ * h;
      const double d = eta_ - ys;
      if (d > 0) {
        force_ = K_ * std::pow(d, hm_.p);
        if (!inContact_) ++stats_.contacts;
        inContact_ = true;
        stats_.contactSec += h;
        stats_.maxForce = std::max(stats_.maxForce, force_);
      } else {
        force_ = 0;
        inContact_ = false;
      }
      const double hk2 = 0.5 * h * force_;
      if (hk2 != 0) {
        for (int k = 0; k < nModes_; ++k) u_[k] += hk2 * kick * phi_[k] / w_[k];
        vh_ -= hk2 / hm_.mass;
      }
      reach_ = std::max(reach_, std::abs(ys));
      hammerTime_ += h;
      // the hammer has left: moving away, out of contact, and clear of the string's swing
      if ((force_ == 0 && vh_ < 0 && (ys - eta_) > 3 * reach_ && stats_.contacts > 0) || hammerTime_ > 0.03) {
        hammerOn_ = false;
        stats_.exitSpeed = vh_;
        // the rest of this audio sample: plain rotation at the sub-step rate keeps the time exact
        for (int r = s + 1; r < sub_; ++r)
          for (int k = 0; k < nModes_; ++k) {
            const double q = ch_[k] * q_[k] + sh_[k] * u_[k];
            u_[k] = ch_[k] * u_[k] - sh_[k] * q_[k];
            q_[k] = q;
          }
        break;
      }
    }
  }

  StringParams sp_;
  HammerParams hm_;
  double sr_ = 48000;
  int sub_ = 4;
  int nModes_ = 0;
  double w_[kMaxModes] = {}, phi_[kMaxModes] = {}, sigma_[kMaxModes] = {}, wout_[kMaxModes] = {};
  double c1_[kMaxModes] = {}, s1_[kMaxModes] = {}, ch_[kMaxModes] = {}, sh_[kMaxModes] = {};
  double q_[kMaxModes] = {}, u_[kMaxModes] = {};   // displacement, velocity / w
  double scale_ = 1;      // a common factor on every mode (the damper's extra loss)
  double extra_ = 1;      // per-sample factor of that extra loss
  // hammer
  bool hammerOn_ = false, inContact_ = false;
  double K_ = 0, vh_ = 0, eta_ = 0, force_ = 0, reach_ = 1e-12, hammerTime_ = 0;
  StrikeStats stats_;
};

}  // namespace pm
