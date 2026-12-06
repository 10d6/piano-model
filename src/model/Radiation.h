// From the board's velocity to the microphones' pressure: the one stage fitted to the recordings
// directly (PLAN.md §2.5), as a smooth filter with a few parameters (tools/fit_path.py): a
// high-pass for the board's poor radiation at low frequencies (a dipole below ≈ 200 Hz, KB §6),
// and a high shelf for how the radiation and the close microphones tilt the treble.
#pragma once

#include <cmath>

namespace pm {

struct RadiationParams {
  double hpHz = 0;      // high-pass corner (0: none)
  int hpStages = 1;     // 2nd-order Butterworth sections at that corner (1: 12 dB/oct, 2: 24)
  double shelfHz = 2000, shelfDb = 0;
};

class Radiation {
 public:
  void prepare(double sr, const RadiationParams& p) {
    n_ = 0;
    if (p.hpHz > 0) {
      for (int s = 0; s < p.hpStages && n_ < kMax - 1; ++s) {
        // Butterworth: each section's Q from its pole pair
        const double q = 1.0 / (2 * std::sin(kPi * (2 * s + 1) / (4.0 * p.hpStages)));
        set(n_++, sr, p.hpHz, q, 0, true);
      }
    }
    if (p.shelfDb != 0) set(n_++, sr, p.shelfHz, 0.7071, p.shelfDb, false);
    clear();
  }
  void clear() {
    for (int s = 0; s < kMax; ++s)
      for (int c = 0; c < 2; ++c) x1_[s][c] = x2_[s][c] = y1_[s][c] = y2_[s][c] = 0;
  }
  void process(float* l, float* r, int n) {
    for (int s = 0; s < n_; ++s) {
      run(s, 0, l, n);
      run(s, 1, r, n);
    }
  }
  // The filter's gain (dB) at f: what tools/fit_path.py models.
  double gainDb(double f, double sr) const {
    double g = 0;
    for (int s = 0; s < n_; ++s) {
      const double w = 2 * kPi * f / sr;
      const double cr = std::cos(w), ci = -std::sin(w), c2r = std::cos(2 * w), c2i = -std::sin(2 * w);
      const double nr = b0_[s] + b1_[s] * cr + b2_[s] * c2r, ni = b1_[s] * ci + b2_[s] * c2i;
      const double dr = 1 + a1_[s] * cr + a2_[s] * c2r, di = a1_[s] * ci + a2_[s] * c2i;
      g += 10 * std::log10((nr * nr + ni * ni) / (dr * dr + di * di));
    }
    return g;
  }

 private:
  static constexpr int kMax = 4;
  static constexpr double kPi = 3.14159265358979323846;

  // RBJ cookbook: high-pass, or high shelf
  void set(int s, double sr, double f, double q, double db, bool hp) {
    const double w = 2 * kPi * f / sr, cw = std::cos(w), sw = std::sin(w), al = sw / (2 * q);
    double b0, b1, b2, a0, a1, a2;
    if (hp) {
      b0 = (1 + cw) / 2; b1 = -(1 + cw); b2 = b0;
      a0 = 1 + al; a1 = -2 * cw; a2 = 1 - al;
    } else {
      const double A = std::pow(10.0, db / 40), sa = 2 * std::sqrt(A) * al;
      b0 = A * ((A + 1) + (A - 1) * cw + sa); b1 = -2 * A * ((A - 1) + (A + 1) * cw); b2 = A * ((A + 1) + (A - 1) * cw - sa);
      a0 = (A + 1) - (A - 1) * cw + sa; a1 = 2 * ((A - 1) - (A + 1) * cw); a2 = (A + 1) - (A - 1) * cw - sa;
    }
    b0_[s] = b0 / a0; b1_[s] = b1 / a0; b2_[s] = b2 / a0; a1_[s] = a1 / a0; a2_[s] = a2 / a0;
  }
  void run(int s, int c, float* x, int n) {
    double x1 = x1_[s][c], x2 = x2_[s][c], y1 = y1_[s][c], y2 = y2_[s][c];
    for (int i = 0; i < n; ++i) {
      const double y = b0_[s] * x[i] + b1_[s] * x1 + b2_[s] * x2 - a1_[s] * y1 - a2_[s] * y2;
      x2 = x1; x1 = x[i]; y2 = y1; y1 = y;
      x[i] = float(y);
    }
    x1_[s][c] = x1; x2_[s][c] = x2; y1_[s][c] = y1; y2_[s][c] = y2;
  }

  int n_ = 0;
  double b0_[kMax] = {}, b1_[kMax] = {}, b2_[kMax] = {}, a1_[kMax] = {}, a2_[kMax] = {};
  double x1_[kMax][2] = {}, x2_[kMax][2] = {}, y1_[kMax][2] = {}, y2_[kMax][2] = {};
};

}  // namespace pm
