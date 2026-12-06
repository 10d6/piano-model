// Physics checks of the string and hammer (src/model/PianoString.h) and of the tables the synth
// plays (src/PianoTables.h). Run by CTest; exits non-zero on any failure.
//
//   ./build/piano_model_physics
#include <cmath>
#include <cstdio>
#include <vector>

#include "../PianoTables.h"
#include "../model/PianoString.h"

using pm::PianoString;

static int failures = 0;
#define CHECK(cond, ...)                                    \
  do {                                                      \
    if (cond) { std::printf("  PASS  "); }                  \
    else { std::printf("  FAIL  "); ++failures; }           \
    std::printf(__VA_ARGS__);                               \
    std::printf("\n");                                      \
  } while (0)

static PianoString s;   // ~16 kB: kept static

// Strike a string at rest with hammer_fit.py's units (forces per unit hammer mass) and run until the
// hammer has left. Returns levels (dB of modal displacement) of the first n modes.
static std::vector<double> strike(double f0, double B, double x, double r, double a, double p, double v, double fs,
                                  int n, pm::StrikeStats* st = nullptr, double outRate = 0) {
  s.prepare(outRate > 0 ? outRate : fs, fs);
  pm::StringParams sp;
  sp.f0 = f0; sp.B = B; sp.x0 = x; sp.Ms = 1.0 / r; sp.b1 = 0; sp.b3 = 0;
  s.clear();
  s.setup(sp);
  pm::HammerParams h;
  h.mass = 1; h.a = a; h.p = p;
  s.strike(h, v);
  float buf[64];
  for (int i = 0; i < 400 && s.hammerActive(); ++i) { for (float& b : buf) b = 0; s.process(buf, 64, 0); }
  if (st) *st = s.stats();
  std::vector<double> L(n);
  for (int k = 0; k < n; ++k) L[k] = 20 * std::log10(s.modeAmplitude(k) + 1e-30);
  return L;
}

static double maxAbsDiff(const std::vector<double>& a, const std::vector<double>& b, int n, double offset = 0) {
  double m = 0;
  for (int i = 0; i < n; ++i) m = std::max(m, std::abs(a[i] - b[i] - offset));
  return m;
}

int main() {
  std::printf("String and hammer\n");
  const double f0 = 261.6, B = 3e-4, x = 0.12;

  // 1. the modes are the stiff string's: f_n = n f0 sqrt(1 + B n^2), up to 16 kHz
  {
    s.prepare(48000);
    pm::StringParams sp; sp.f0 = f0; sp.B = B;
    s.clear(); s.setup(sp);
    double worst = 0;
    for (int k = 0; k < s.modes(); ++k) {
      const double n = k + 1;
      worst = std::max(worst, std::abs(s.modeFreq(k) / (n * f0 * std::sqrt(1 + B * n * n)) - 1));
    }
    const double nextF = (s.modes() + 1) * f0 * std::sqrt(1 + B * (s.modes() + 1.0) * (s.modes() + 1.0));
    CHECK(worst < 1e-12 && s.modeFreq(s.modes() - 1) < 16000 && nextF >= 16000,
          "modes at n f0 sqrt(1 + B n^2), %d below 16 kHz (relative error %.1e)", s.modes(), worst);
  }

  // 2. the same strike as instrument-research's hammer_fit.py (golden values from its pure-Python
  //    _strike at 192 kHz): the hammers fitted there drop in unchanged
  {
    struct Golden { double f0, B, x, r, a, p, v; double L[8]; double tc; int nc; double vo; };
    const Golden g[] = {
        {261.6, 0.0003, 0.12, 0.3, 4000, 2.6, 2, {-68.246495, -72.505447, -80.431399, -89.012811, -89.937060, -93.572884, -100.766611, -117.432538}, 0.00166145833, 1, -1.28268503},
        {65.34, 0.000128, 0.12, 0.166, 467.6, 2.477, 4, {-55.684764, -58.190675, -62.756370, -69.146654, -71.292842, -71.572209, -75.605717, -88.789067}, 0.00350520833, 1, -1.90936526},
        {65.34, 0.000128, 0.12, 0.166, 467.6, 2.477, 0.7, {-70.382898, -72.978168, -77.348104, -82.653295, -86.339232, -89.757047, -96.359274, -112.166889}, 0.00483854167, 1, -0.394495349},
        {440.7, 0.000748, 0.12, 0.22, 8207.8, 1.688, 1, {-81.005776, -87.043411, -99.875172, -108.361561, -115.341104, -124.582837, -133.413076, -151.549604}, 0.00113020833, 1, -0.83762148},
    };
    double worst = 0, worstT = 0, worstV = 0;
    bool contacts = true;
    for (const auto& c : g) {
      pm::StrikeStats st;
      auto L = strike(c.f0, c.B, c.x, c.r, c.a, c.p, c.v, 192000, 8, &st);
      for (int k = 0; k < 8; ++k) worst = std::max(worst, std::abs(L[k] - c.L[k]));
      worstT = std::max(worstT, std::abs(st.contactSec - c.tc));
      worstV = std::max(worstV, std::abs(st.exitSpeed - c.vo));
      contacts = contacts && st.contacts == c.nc;
    }
    CHECK(worst < 1e-4 && worstT < 1e-8 && worstV < 1e-6 && contacts,
          "matches hammer_fit.py: levels within %.1e dB, contact time %.1e s, exit speed %.1e m/s", worst, worstT, worstV);
  }

  // 3. a plain spring (p = 1) gives the same spectrum at every speed: louder, never brighter
  {
    auto a1 = strike(f0, B, x, 0.3, 2000, 1.0, 1.0, 192000, 40);
    auto a3 = strike(f0, B, x, 0.3, 2000, 1.0, 3.0, 192000, 40);
    const double d = maxAbsDiff(a3, a1, 40, 20 * std::log10(3.0));
    CHECK(d < 1e-4, "p = 1: shape the same at 1 and 3 m/s (max %.1e dB)", d);
  }

  // 4. speed and stiffness trade exactly: (a, v) -> (a s^(1-p), s v) only raises the level by s
  {
    const double p = 2.6, a = 4000, r = 0.3;
    auto t1 = strike(f0, B, x, r, a, p, 2.0, 192000, 40);
    auto t2 = strike(f0, B, x, r, a * std::pow(2.0, 1 - p), p, 4.0, 192000, 40);
    const double d = maxAbsDiff(t2, t1, 40, 20 * std::log10(2.0));
    CHECK(d < 1e-4, "invariance a v^(p-1): max %.1e dB", d);
  }

  // 5. felt (p > 1): a harder blow is brighter, by several dB per octave of partial number
  {
    const double p = 2.6, a = 4000, r = 0.3;
    auto lo = strike(f0, B, x, r, a, p, 0.5, 192000, 20);
    auto hi = strike(f0, B, x, r, a, p, 4.0, 192000, 20);
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (int k = 0; k < 20; ++k) {
      const double X = std::log2(k + 1.0), Y = hi[k] - lo[k];
      sx += X; sy += Y; sxx += X * X; sxy += X * Y;
    }
    const double slope = (20 * sxy - sx * sy) / (20 * sxx - sx * sx);
    CHECK(slope > 3, "p = 2.6, 0.5 -> 4 m/s: partials brighten %+.1f dB per octave of n", slope);
  }

  // 6. against a near-rigid string the contact shortens as v^(-(p-1)/(p+1)) (Hertz-like contact)
  {
    const double p = 2.6, a = 4000;
    pm::StrikeStats s1, s4;
    strike(f0, B, x, 1e-4, a, p, 1.0, 192000, 1, &s1);
    strike(f0, B, x, 1e-4, a, p, 4.0, 192000, 1, &s4);
    const double e = std::log(s4.contactSec / s1.contactSec) / std::log(4.0), want = -(p - 1) / (p + 1);
    CHECK(std::abs(e - want) < 0.03, "contact time exponent %.3f (expect %.3f)", e, want);
  }

  // 7. the integration has converged: 192 kHz against 768 kHz
  {
    auto c1 = strike(f0, B, x, 0.3, 4000, 2.6, 3.0, 192000, 30);
    auto c2 = strike(f0, B, x, 0.3, 4000, 2.6, 3.0, 768000, 30);
    const double d = maxAbsDiff(c1, c2, 30);
    CHECK(d < 0.3, "192 vs 768 kHz: within %.3f dB over partials 1-30", d);
  }

  // 8. the strike is the same at every audio rate (44.1, 48, 96 kHz: sub-steps of 220.5, 192, 192 kHz)
  {
    auto a = strike(f0, B, x, 0.3, 4000, 2.6, 3.0, 192000, 20, nullptr, 48000);
    auto b = strike(f0, B, x, 0.3, 4000, 2.6, 3.0, 192000, 20, nullptr, 44100);
    auto c = strike(f0, B, x, 0.3, 4000, 2.6, 3.0, 192000, 20, nullptr, 96000);
    const double d = std::max(maxAbsDiff(a, b, 20), maxAbsDiff(a, c, 20));
    CHECK(d < 0.3, "44.1 / 48 / 96 kHz: partials 1-20 within %.3f dB", d);
  }

  // 9. energy: the hammer's kinetic energy goes into the string and the rebound (no loss anywhere)
  {
    const double r = 0.3, v = 3.0;
    pm::StrikeStats st;
    strike(f0, B, x, r, 4000, 2.6, v, 768000, 1, &st);
    const double eIn = 0.5 * v * v, eOut = 0.5 * st.exitSpeed * st.exitSpeed;
    const double eStr = s.energy();   // per unit hammer mass (hammer mass 1)
    const double err = std::abs(eStr + eOut - eIn) / eIn;
    CHECK(err < 1e-3, "energy: in %.4f = string %.4f + hammer %.4f (error %.1e)", eIn, eStr, eOut, err);
  }

  // 10. free decay: each mode decays at sigma = b1 + b3 w^2, and an added loss (the damper) adds
  //     the same rate to every mode without moving any frequency
  {
    const double sr = 48000;
    s.prepare(sr);
    pm::StringParams sp; sp.f0 = 110; sp.B = 1.2e-4; sp.Ms = 0.1; sp.b1 = 0.4; sp.b3 = 2e-9;
    s.clear(); s.setup(sp);
    pm::HammerParams h; h.mass = 0.009; h.a = 2500; h.p = 2.25;
    s.strike(h, 2.0);
    std::vector<float> buf(4800);
    while (s.hammerActive()) { std::fill(buf.begin(), buf.end(), 0.f); s.process(buf.data(), 64, 0); }
    const int n = std::min(s.modes(), 60);
    std::vector<double> a0(n), a1(n), a2(n);
    for (int k = 0; k < n; ++k) a0[k] = s.modeAmplitude(k);
    for (int i = 0; i < 10; ++i) s.process(buf.data(), 4800, 0);     // 1 s
    for (int k = 0; k < n; ++k) a1[k] = s.modeAmplitude(k);
    const double sd = 12.0;
    s.setExtraLoss(sd);
    for (int i = 0; i < 5; ++i) s.process(buf.data(), 4800, 0);      // 0.5 s damped
    for (int k = 0; k < n; ++k) a2[k] = s.modeAmplitude(k);
    double worst = 0, worstD = 0;
    for (int k = 0; k < n; ++k) {
      if (a0[k] < 1e-12) continue;
      const double w = 2 * pm::kPi * s.modeFreq(k), sig = sp.b1 + sp.b3 * w * w;
      worst = std::max(worst, std::abs(std::log(a0[k] / a1[k]) - sig) / sig);
      worstD = std::max(worstD, std::abs(std::log(a1[k] / a2[k]) / 0.5 - (sig + sd)) / (sig + sd));
    }
    CHECK(worst < 1e-6, "free decay at b1 + b3 w^2 (relative error %.1e over %d modes)", worst, n);
    CHECK(worstD < 1e-6, "damper: every mode decays sd faster (relative error %.1e)", worstD);
  }

  // 11. a restrike on a ringing string stays finite and the hammer leaves
  {
    s.prepare(48000);
    pm::StringParams sp; sp.f0 = 130.8; sp.B = 1.2e-4; sp.Ms = 0.06; sp.b1 = 0.6; sp.b3 = 2e-9;
    s.clear(); s.setup(sp);
    pm::HammerParams h; h.mass = 0.0084; h.a = 3800; h.p = 2.24;
    std::vector<float> buf(64);
    bool finite = true, left = true;
    for (int j = 0; j < 20; ++j) {
      s.strike(h, 0.5 + 0.2 * j);
      for (int i = 0; i < 70; ++i) {   // ~90 ms between strikes
        std::fill(buf.begin(), buf.end(), 0.f);
        s.process(buf.data(), 64, 0.004);
        for (float v : buf) finite = finite && std::isfinite(v);
      }
      left = left && !s.hammerActive();
    }
    CHECK(finite && left, "20 restrikes 90 ms apart: finite, hammer always leaves (level %.3g N)", s.level());
  }

  // The tables: the hammer the synth plays on each key, at the Iowa fit's median speeds
  std::printf("Tables\n");
  {
    namespace T = pm::tables;
    const double speeds[3] = {0.41, 1.58, 4.0};   // pp, mf, ff (tools/data/hammer_fit.json medians)
    // KB §10.12, contact times (ms) on the Iowa piano, median per register: pp / mf / ff
    struct Reg { int lo, hi; double kb[3]; } regs[] = {{21, 47, {3.5, 2.3, 1.8}}, {48, 59, {2.7, 2.1, 1.8}}, {60, 71, {1.5, 1.0, 0.8}}};
    std::vector<double> tc[88];
    bool shortens = true, inRange = true;
    for (int i = 0; i < 88; ++i) {
      const int m = 21 + i;
      const double f1 = 440.0 * std::pow(2.0, (m - 69 + 0.01 * T::kStretchCents[i]) / 12.0);
      for (double v : speeds) {
        s.prepare(48000);
        pm::StringParams sp; sp.f0 = f1 / std::sqrt(1 + T::kB[i]); sp.B = T::kB[i]; sp.Ms = T::kStringMass[i];
        sp.b1 = T::kB1[i]; sp.b3 = T::kB3[i];
        s.clear(); s.setup(sp);
        pm::HammerParams h; h.mass = T::kHammerMass[i]; h.p = T::kFeltP[i]; h.a = T::kFeltA[i];
        s.strike(h, v);
        std::vector<float> buf(64);
        while (s.hammerActive()) s.process(buf.data(), 64, 0);
        tc[i].push_back(s.stats().contactSec * 1e3);
      }
      // a bass key's ff blow can catch a second contact from the string's reflection, so its total
      // contact may exceed mf's (Iowa's own per-key fits show it too: D♭1 4.34 -> 4.60 ms); never pp's
      shortens = shortens && tc[i][2] < tc[i][0] && tc[i][1] < tc[i][0];
      for (double t : tc[i]) inRange = inRange && t > 0.3 && t < 6.0;
    }
    CHECK(shortens, "every key's contact is shorter at mf and ff than at pp");
    CHECK(inRange, "every key's contact lies within 0.3-6 ms");
    for (const auto& r : regs) {
      double med[3];
      for (int d = 0; d < 3; ++d) {
        std::vector<double> v;
        for (int m = r.lo; m <= r.hi; ++m) v.push_back(tc[m - 21][d]);
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        med[d] = v[v.size() / 2];
      }
      bool ok = med[0] > med[1] && med[1] > med[2];
      for (int d = 0; d < 3; ++d) ok = ok && med[d] / r.kb[d] < 1.6 && med[d] / r.kb[d] > 1 / 1.6;
      CHECK(ok, "keys %d-%d: contact %.2f / %.2f / %.2f ms (KB §10.12: %.1f / %.1f / %.1f; within x1.6)", r.lo, r.hi,
            med[0], med[1], med[2], r.kb[0], r.kb[1], r.kb[2]);
    }
    double top = 0;
    for (int m = 96; m <= 108; ++m) top = std::max(top, tc[m - 21][2]);
    CHECK(top < 1.0, "top octave (C7-C8) ff contact under 1 ms (longest %.2f ms; KB §3.2)", top);
  }

  std::printf(failures ? "FAILED: %d\n" : "OK\n", failures);
  return failures ? 1 : 0;
}
