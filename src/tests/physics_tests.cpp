// Physics checks of the string and hammer (src/model/PianoString.h), the soundboard and radiation
// (src/model/Soundboard.h, Radiation.h) and of the tables the synth plays (src/PianoTables.h). Run by CTest; exits non-zero on any failure.
//
//   ./build/piano_model_physics
#include <cmath>
#include <cstdio>
#include <vector>

#include "../PianoTables.h"
#include "../model/PianoString.h"
#include "../model/FreeStrings.h"
#include "../model/Radiation.h"
#include "../model/Soundboard.h"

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
  sp.f0 = f0; sp.B = B; sp.x0 = x; sp.Ms = 1.0 / r; sp.b1 = 0; sp.b3 = 0; sp.floor = 0;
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

  // 9b. a head with a felt layer (a mass on its underfelt spring): energy still goes only into the
  //     string and the head (its two masses and the spring), and the contact lengthens
  {
    const double r = 0.3, v = 3.0;
    s.prepare(768000, 768000);
    pm::StringParams sp; sp.f0 = f0; sp.B = B; sp.x0 = x; sp.Ms = 1.0 / r; sp.b1 = 0; sp.b3 = 0; sp.floor = 0;
    double contact[2];
    for (int layer = 0; layer < 2; ++layer) {
      s.clear(); s.setup(sp);
      pm::HammerParams h; h.mass = 1; h.a = 4000; h.p = 2.6;
      if (layer) { h.feltMass = 0.3; h.feltHz = 3 * f0; }
      s.strike(h, v);
      float buf[64];
      for (int i = 0; i < 4000 && s.hammerActive(); ++i) { for (float& b_ : buf) b_ = 0; s.process(buf, 64, 0); }
      contact[layer] = s.stats().contactSec;
      if (layer) {
        const double eIn = 0.5 * v * v, err = std::abs(s.energy() + s.hammerEnergy() - eIn) / eIn;
        CHECK(err < 1e-3, "felt layer: energy in %.4f = string %.4f + head %.4f (error %.1e)", eIn, s.energy(),
              s.hammerEnergy(), err);
      }
    }
    CHECK(contact[1] > contact[0], "felt layer: the contact lengthens (%.2f -> %.2f ms)", contact[0] * 1e3, contact[1] * 1e3);
  }

  // 10. free decay: each mode decays at sigma = b1 + b3 w^2, and an added loss (the damper) adds
  //     the same rate to every mode without moving any frequency
  {
    const double sr = 48000;
    s.prepare(sr);
    pm::StringParams sp; sp.f0 = 110; sp.B = 1.2e-4; sp.Ms = 0.1; sp.b1 = 0.4; sp.b3 = 2e-9; sp.floor = 0;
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

  // Coupled strings at the bridge (milestone 2)
  std::printf("Strings coupled at the bridge\n");
  // partial n's envelope (|complex output|) now, and after running t seconds
  auto envelope = [](int n) { double re, im; s.partialOutput(n, re, im); return std::hypot(re, im); };
  auto run = [](double sec) {
    std::vector<float> buf(480);
    const int blocks = int(sec * 100 + 0.5);
    for (int i = 0; i < blocks; ++i) { std::fill(buf.begin(), buf.end(), 0.f); s.process(buf.data(), 480, 0); }
  };
  auto setupStrike = [](pm::StringParams sp, double v) {
    s.prepare(48000);
    sp.floor = 0;
    s.clear(); s.setup(sp);
    pm::HammerParams h; h.mass = 0.009; h.a = 3500; h.p = 2.25;
    s.strike(h, v);
    std::vector<float> buf(64);
    while (s.hammerActive()) { std::fill(buf.begin(), buf.end(), 0.f); s.process(buf.data(), 64, 0); }
  };
  {
    // 12. one string on a conductance G decays at b1 + c G, c = 4 f0^2 m_s / (1 + B n^2)  (KB §4.3:
    //     sigma = 2 f0 Z0 Re Y); N tuned strings struck alike decay at b1 + N c G (Weinreich's prompt)
    double worst = 0;
    for (int N = 1; N <= 3; ++N) {
      pm::StringParams sp; sp.f0 = 261.6; sp.B = 3e-4; sp.Ms = 0.03; sp.b1 = 0.4; sp.b3 = 0; sp.strings = N;
      sp.Gv = 2e-4;
      setupStrike(sp, 2.0);
      double e0[4], e1[4];
      for (int n = 0; n < 4; ++n) e0[n] = envelope(n);
      run(0.5);
      for (int n = 0; n < 4; ++n) e1[n] = envelope(n);
      for (int n = 0; n < 4; ++n) {
        const double k = n + 1, c = 4 * sp.f0 * sp.f0 * (sp.Ms / N) / (1 + sp.B * k * k);
        const double want = sp.b1 + N * c * sp.Gv, got = std::log(e0[n] / e1[n]) / 0.5;
        worst = std::max(worst, std::abs(got / want - 1));
      }
    }
    CHECK(worst < 2e-3, "1-3 tuned strings: partials decay at b1 + N c G (worst %.1e)", worst);
  }
  {
    // 13. two strings detuned by D (rad/s) on a conductance: the slow mode's rate is
    //     b1 + a - sqrt(a^2 - D^2/4), a = c G (the 2x2 system's eigenvalue, a > D/2): Weinreich's aftersound
    pm::StringParams sp; sp.f0 = 261.6; sp.B = 0; sp.Ms = 0.03; sp.b1 = 0.3; sp.b3 = 0; sp.strings = 2;
    sp.detune[0] = -0.6; sp.detune[1] = 0.6; sp.Gv = 3e-4;
    setupStrike(sp, 2.0);
    run(6.0);                       // by 6 s the prompt mode is < 1e-4 of the output
    const double eA = envelope(0);
    run(2.0);
    const double eB = envelope(0);
    const double w0 = 2 * pm::kPi * sp.f0, D = w0 * (std::pow(2.0, 0.6 / 1200) - std::pow(2.0, -0.6 / 1200));
    const double a = 4 * sp.f0 * sp.f0 * (sp.Ms / 2) * sp.Gv;
    const double want = sp.b1 + a - std::sqrt(a * a - D * D / 4), got = std::log(eA / eB) / 2.0;
    CHECK(std::abs(got / want - 1) < 0.02, "detuned pair: aftersound %.3f /s (eigenvalue %.3f /s; prompt %.2f /s)", got, want,
          sp.b1 + a + std::sqrt(a * a - D * D / 4));
  }
  {
    // 14. passive: with no internal loss the bridge can only take energy out (detuned trichord, both
    //     polarisations, Gvh^2 < Gv Gh), and with no bridge the energy stays
    pm::StringParams sp; sp.f0 = 98; sp.B = 2e-4; sp.Ms = 0.08; sp.b1 = 0; sp.b3 = 0; sp.strings = 3;
    sp.detune[0] = -1; sp.detune[1] = 0.3; sp.detune[2] = 0.8; sp.Xh = -2e-4; sp.Xv = 1e-4;
    sp.Gv = 3e-4; sp.Gh = 1e-4; sp.Gvh = 1.5e-4;
    setupStrike(sp, 3.0);
    double prev = s.energy();
    bool down = true;
    for (int i = 0; i < 20; ++i) { run(0.1); const double e = s.energy(); down = down && e <= prev * (1 + 1e-9); prev = e; }
    sp.Gv = sp.Gh = sp.Gvh = sp.Xv = sp.Xh = 0;
    setupStrike(sp, 3.0);
    const double e0 = s.energy();
    run(2.0);
    const double drift = std::abs(s.energy() / e0 - 1);
    CHECK(down && drift < 1e-9, "passive bridge: energy never rises; no bridge: conserved (drift %.1e)", drift);
  }
  {
    // 14b. a tilted, uneven blow on a trichord: the hammer's energy all goes to the strings (both
    //      polarisations) and its rebound, and the uneven felt starts the strings apart
    pm::StringParams sp; sp.f0 = 196; sp.B = 2e-4; sp.Ms = 0.05; sp.b1 = 0; sp.b3 = 0; sp.strings = 3;
    s.prepare(48000, 768000);
    sp.floor = 0;
    s.clear(); s.setup(sp);
    pm::HammerParams h; h.mass = 0.008; h.a = 3500; h.p = 2.25; h.tilt = 0.15;
    h.uneven[0] = -0.2; h.uneven[1] = 0.05; h.uneven[2] = 0.15;
    const double v = 3.0;
    s.strike(h, v);
    std::vector<float> buf(64);
    while (s.hammerActive()) s.process(buf.data(), 64, 0);
    const double eIn = 0.5 * h.mass * v * v, eOut = 0.5 * h.mass * s.stats().exitSpeed * s.stats().exitSpeed;
    const double err = std::abs(s.energy() + eOut - eIn) / eIn;
    const double a0 = s.modeAmplitude(0, 0), a2 = s.modeAmplitude(0, 2), hz = s.componentAmplitude(0, 1) / s.componentAmplitude(0, 0);
    CHECK(err < 1e-3 && a2 > a0 * 1.05 && hz > 0.05 && hz < 0.3,
          "tilted uneven blow: energy error %.1e; softest string %.1f dB below the hardest; horizontal %.0f dB", err,
          20 * std::log10(a2 / a0), 20 * std::log10(hz));
  }
  {
    // 15b. a reactive bridge moves the summed motion's frequency by -N c X and takes no energy
    pm::StringParams sp; sp.f0 = 261.6; sp.B = 0; sp.Ms = 0.03; sp.b1 = 0; sp.b3 = 0; sp.strings = 3; sp.Xv = 2e-4; sp.promptTuned = false;
    setupStrike(sp, 2.0);
    double r0, i0, r1, i1;
    s.partialOutput(0, r0, i0);
    const double e0 = s.energy();
    run(0.5);
    s.partialOutput(0, r1, i1);
    // phase advance over 0.5 s against the unloaded string's
    const double w0 = 2 * pm::kPi * sp.f0, c = 4 * sp.f0 * sp.f0 * (sp.Ms / 3);
    double dph = std::atan2(i1, r1) - std::atan2(i0, r0) - w0 * 0.5;
    dph = std::remainder(dph, 2 * pm::kPi);
    const double shift = dph / 0.5, want = -3 * c * sp.Xv;
    CHECK(std::abs(shift / want - 1) < 1e-3 && std::abs(s.energy() / e0 - 1) < 1e-9,
          "reactive bridge: tuned trichord shifted %.4f rad/s (expect %.4f), energy kept", shift, want);
  }
  {
    // 15. one string: the cross-admittance hands the vertical motion to the horizontal, which then
    //     outlasts it (the bass's two-stage decay from polarisation alone)
    pm::StringParams sp; sp.f0 = 55; sp.B = 2e-4; sp.Ms = 0.2; sp.b1 = 0.2; sp.b3 = 0; sp.strings = 1;
    sp.Xh = -1e-4; sp.Gv = 1.5e-4; sp.Gh = 2e-5; sp.Gvh = 4e-5;
    setupStrike(sp, 3.0);
    const double v0 = s.componentAmplitude(1, 0), h0 = s.componentAmplitude(1, 1);
    run(4.0);
    const double v1 = s.componentAmplitude(1, 0), h1 = s.componentAmplitude(1, 1);
    CHECK(h0 < 1e-3 * v0 && h1 > 0.3 * v1, "one string: horizontal %.0f dB below vertical at the strike, %.0f dB after 4 s",
          20 * std::log10(h0 / v0 + 1e-30), 20 * std::log10(h1 / v1));
  }

  {
    // 16. a damper's loss per polarisation: each decays at its own added rate, frequencies unchanged
    pm::StringParams sp; sp.f0 = 110; sp.B = 1.2e-4; sp.Ms = 0.1; sp.b1 = 0.3; sp.b3 = 0; sp.strings = 1;
    pm::HammerParams hh; hh.mass = 0.009; hh.a = 2500; hh.p = 2.25; hh.tilt = 0.1;
    s.prepare(48000);
    sp.floor = 0;
    s.clear(); s.setup(sp);
    s.strike(hh, 2.0);
    std::vector<float> buf(4800);
    while (s.hammerActive()) s.process(buf.data(), 64, 0);
    const double v0 = s.componentAmplitude(2, 0), h0 = s.componentAmplitude(2, 1);
    s.setExtraLoss(12.0, 3.0);
    s.process(buf.data(), 4800, 0);   // 0.1 s
    const double v1 = s.componentAmplitude(2, 0), h1 = s.componentAmplitude(2, 1);
    const double rv = std::log(v0 / v1) / 0.1, rh = std::log(h0 / h1) / 0.1;
    CHECK(std::abs(rv - 12.3) < 1e-6 && std::abs(rh - 3.3) < 1e-6, "damper per polarisation: vertical %.4f /s, horizontal %.4f /s (expect 12.3, 3.3)", rv, rh);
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
    bool dampers = true;
    for (int i = 0; i < 88; ++i) {
      const bool damped = 21 + i <= 90;   // F#6
      dampers = dampers && (damped ? T::kDamperRate[i] > 1 && T::kDamperRate[i] < 40 : T::kDamperRate[i] == 0) &&
                T::kDamperDelay[i] >= 0.003 && T::kDamperDelay[i] <= 0.04;
    }
    CHECK(dampers, "dampers to F#6 (1-40 /s, landing 3-40 ms after key-up), none above");
    bool strike = true;
    for (int i = 0; i < 88; ++i) strike = strike && T::kStrikePoint[i] >= 1.0 / 12 && T::kStrikePoint[i] <= 1.0 / 7;
    CHECK(strike, "strike points %.3f (A0) to %.3f (C8), within 1/12-1/7 (KB §3.2: 1/7-1/9, the treble set per piano)",
          T::kStrikePoint[0], T::kStrikePoint[87]);
    double top = 0;
    for (int m = 96; m <= 108; ++m) top = std::max(top, tc[m - 21][2]);
    CHECK(top < 1.0, "top octave (C7-C8) ff contact under 1 ms (longest %.2f ms; KB §3.2)", top);
  }

  std::printf("Soundboard\n");
  {
    static pm::Soundboard b;
    b.prepare(48000);
    const int n = b.modes();
    int below500 = 0;
    for (int m = 0; m < n; ++m) below500 += b.modeFreq(m) < 500;
    const double density = (n - below500) / (1100.0 - 500.0);
    CHECK(b.modeFreq(0) > 40 && b.modeFreq(0) < 110, "lowest mode %.0f Hz (a grand's board: ≈ 50-100 Hz)", b.modeFreq(0));
    CHECK(density > 0.01 && density < 0.05, "modal density 500-1100 Hz %.3f /Hz (KB §4.2: 0.01-0.05)", density);
    bool loss = true;
    for (int m = 0; m < n; ++m) {
      const double eta = b.modeSigma(m) / (3.14159265358979 * b.modeFreq(m));
      loss = loss && eta > 0.01 && eta < 0.15;
    }
    CHECK(loss, "every mode's loss factor within 1-15 %% (the strung board: 5 %%, MODEL.md; the bare board 1-3 %%, KB §4.2)");
    double e = 0;
    int G = 0;
    for (int s_ = 0; s_ < 8; ++s_)
      for (double f = 150; f < 1000; f += 7, ++G) e += std::norm(b.transfer(s_, 0, f)) + std::norm(b.transfer(s_, 1, f));
    const double mob = std::sqrt(e / (2 * G));
    CHECK(mob > 0.5e-3 && mob < 3e-3, "mean mobility at the bridges %.2e s/kg, 150-1000 Hz (Ege: 1.3e-3)", mob);
    // the response to a force impulse: passive (decays), as transfer() says (DC to the mean band)
    float f0[32] = {}, z[32] = {}, l[32] = {}, r[32] = {}, hl[32] = {}, hr[32] = {};
    const float* nodes[pm::kBoardNodes];
    for (auto& p_ : nodes) p_ = z;
    nodes[3] = f0;
    f0[0] = 48000.f;   // 1 N s
    b.clear();
    b.process(nodes, l, r, hl, hr, z, z, 32);
    const double e0 = b.energy();
    f0[0] = 0;
    for (int i = 0; i < 48000 / 32; ++i) { for (int k = 0; k < 32; ++k) l[k] = r[k] = 0; b.process(nodes, l, r, hl, hr, z, z, 32); }
    CHECK(b.energy() < e0 * 1e-3, "an impulse's ring has fallen %.0f dB after 1 s (passive)", 10 * std::log10(b.energy() / e0));
    // the voices' share of the mean-value band at each microphone is the modal part's own rms level
    bool hi = true;
    for (int s_ = 0; s_ < pm::kBoardNodes; ++s_) {
      auto c = b.coupling(s_ < 2 ? 21 + 19 * s_ : 41 + (s_ - 2) * 67 / 5);
      hi = hi && c.hi[0] > 0.3e-3 && c.hi[0] < 4e-3 && c.hi[1] > 0.3e-3 && c.hi[1] < 4e-3;
    }
    CHECK(hi, "every key's mean-value band at both microphones within 0.3-4e-3 s/kg");
    // the radiation filter does what its gain says (what tools/fit_path.py fits)
    pm::Radiation rad;
    pm::RadiationParams rp;
    namespace T = pm::tables;
    rp.hpHz = T::kRadHpHz; rp.hpStages = T::kRadHpStages; rp.shelfHz = T::kRadShelfHz; rp.shelfDb = T::kRadShelfDb;
    rad.prepare(48000, rp);
    double worst = 0;
    for (double f : {60.0, 150.0, 400.0, 1500.0, 5000.0}) {
      rad.clear();
      static float x[48000], y[48000];
      for (int i = 0; i < 48000; ++i) x[i] = y[i] = float(std::sin(2 * 3.14159265358979 * f * i / 48000));
      rad.process(x, y, 48000);
      double a = 0;
      for (int i = 24000; i < 48000; ++i) a += double(x[i]) * x[i];
      worst = std::max(worst, std::abs(10 * std::log10(a / 12000) - rad.gainDb(f, 48000)));
    }
    CHECK(worst < 0.05, "the radiation filter's gain as fitted (worst %.3f dB, 60 Hz-5 kHz)", worst);
    // the ringing board as heard: each key's level as fitted for the mean-value band, and it rings, then dies
    {
      double worst = 0;
      for (int key = 21; key <= 108; ++key) {
        const auto c = b.coupling(key);
        worst = std::max(worst, std::fabs(20 * std::log10(double(c.ring))));
      }
    {   // each partial brought to the mean-value band's level through the modes: even, but not where the plate has a null
      double worst = 0;
      int all = 0, off = 0;
      for (int key = 24; key <= 96; key += 3) {
        const auto c = b.coupling(key);
        for (int n = 1; n <= 12; ++n) {
          const double f = n * 440 * std::pow(2.0, (key - 69) / 12.0), g = b.heardGain(c, f);
          if (f > 4900) break;
          double got = 0, want = 0;
          for (int m = 0; m < 2; ++m) {
            got += std::norm(g * c.ring * (double(c.w0) * b.ringTransfer(c.n0, m, f) + double(c.w1) * b.ringTransfer(c.n1, m, f)));
            want += double(c.hi[m]) * double(c.hi[m]);
          }
          const double d = std::fabs(10 * std::log10(got / want));
          ++all;
          if (d > 1.5) ++off;
          worst = std::max(worst, d);
        }
      }
      CHECK(off <= all / 20, "partials through the ringing board at their fitted level (%d of %d more than 1.5 dB off, worst %.1f dB)", off, all, worst);
    }
      CHECK(b.ringModes() > 100 && b.ringModes() < 224, "the ringing board has %d modes to 5 kHz", b.ringModes());
      CHECK(worst < 19.9, "each key's level trim within the clamp (largest %.1f dB)", worst);
    }
    // the strings feel the board: each partial's conductance ratio averages 1 over the modal range
    bool ratio = true;
    for (int key : {30, 45, 60, 75}) {
      const auto c = b.coupling(key);
      double m = 0, lo = 1e9;
      for (int i = 0; i < 400; ++i) {
        const double r = b.conductanceRatio(c, 150 + (1100.0 - 150) * (i + 0.5) / 400);
        m += r / 400;
        lo = std::min(lo, r);
      }
      ratio = ratio && std::abs(m - 1) < 0.01 && lo > 0;
    }
    CHECK(ratio, "each key's bridge conductance ratio averages 1 over 150-1100 Hz and stays positive");
    b.setConductanceSlope(0.5);
    CHECK(std::abs(b.highRatio(4400) - 0.5) < 1e-12 && b.highRatio(1000) == 1.0,
          "above the modal range the conductance falls as (f / 1.1 kHz)^-slope");
  }
  std::printf("Unison inharmonicity\n");
  {
    s.prepare(48000);
    pm::StringParams sp;
    sp.f0 = 200; sp.B = 1e-3; sp.strings = 3; sp.Gv = 0; sp.Gh = 0; sp.Gvh = 0; sp.Xv = 0; sp.Xh = 0;
    sp.bDev[0] = 0.02; sp.bDev[1] = 0; sp.bDev[2] = -0.02;
    s.clear();
    s.setup(sp);
    bool grows = true;
    for (int n : {1, 3, 6, 10}) {
      const double k = n, f = s.modeFreq(n - 1);
      const double want = f * (std::sqrt((1 + 1.02e-3 * k * k) / (1 + 1e-3 * k * k)) - 1);
      grows = grows && std::abs((s.componentFreq(n - 1, 0) - f) - want) < 1e-9 * f && s.componentFreq(n - 1, 2) == f;
    }
    CHECK(grows, "a string's inharmonicity offset detunes partial n by f_n (sqrt((1+B_j n^2)/(1+B n^2)) - 1): ∝ B n^2");
  }

  std::printf("Free strings (the pedal)\n");
  {
    static pm::FreeStrings fs;
    static pm::FreeStrings::Key keys[pm::FreeStrings::kKeys];
    const double sr = 48000;
    fs.prepare(sr);
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) {
      auto& K = keys[k];
      K.f0 = 440.0 * std::pow(2.0, (k + 21 - 69) / 12.0); K.B = 0; K.b1 = 0.5; K.b3 = 0; K.Ms = 0.01; K.strings = 1;
      K.damper = 20; K.n0 = K.n1 = 3; K.w0 = 1; K.w1 = 0;
    }
    fs.build(keys);
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) fs.setKey(k, false, 1.0);   // the pedal down
    static float drive[32], zero[32], out[pm::FreeStrings::kKeys][32];
    const float* nodeF[8];
    for (int s_ = 0; s_ < 8; ++s_) nodeF[s_] = zero;
    nodeF[3] = drive;
    float* outp[pm::FreeStrings::kKeys];
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) outp[k] = out[k];
    double G[8] = {3e-4, 3e-4, 3e-4, 3e-4, 3e-4, 3e-4, 3e-4, 3e-4};
    long t = 0;
    for (int b = 0; b < 1500; ++b) {   // 1 s of a 1 N force at A4 into the bridge
      for (int i = 0; i < 32; ++i, ++t) drive[i] = float(std::sin(2 * 3.14159265358979 * 440 * t / sr));
      fs.process(nodeF, G, 8, 32, outp);
    }
    const double a4 = fs.amplitude(69 - 21, 0), a3 = fs.amplitude(57 - 21, 1), bb4 = fs.amplitude(70 - 21, 0);
    CHECK(a4 > 30 * bb4 && a3 > 30 * bb4,
          "a bridge force at A4 rings A4 (%.1e m) and A3's partial 2 (%.1e m), not B♭4 (%.1e m)", a4, a3, bb4);
    for (int i = 0; i < 32; ++i) drive[i] = 0;
    for (int b = 0; b < 1500; ++b) fs.process(nodeF, G, 8, 32, outp);
    CHECK(fs.amplitude(69 - 21, 0) < a4, "with the drive gone they decay (A4 %.1e -> %.1e m)", a4, fs.amplitude(69 - 21, 0));
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) fs.setKey(k, false, 0.0);   // the pedal up: the dampers land
    const double before = fs.amplitude(69 - 21, 0);
    for (int b = 0; b < 1500; ++b) fs.process(nodeF, G, 8, 32, outp);
    CHECK(fs.amplitude(69 - 21, 0) < before * 1e-4, "the dampers land and silence them (%.1e -> %.1e m in 1 s)", before,
          fs.amplitude(69 - 21, 0));
  }


  // The string's stretching (milestone 7): its tension's bridge force sits at exactly 2 f_n, apart
  // from the inharmonic partial 2n, and grows as the square of the transverse amplitude (KB §2.5).
  {
    std::printf("Stretching (phantom partials)\n");
    const double sr = 48000, fA = 55, bA = 0.01;   // a large B so 2 f_1 and f_2 stand 1.6 Hz apart
    auto run = [&](double v, double phantom, std::vector<double>& y) {
      s.prepare(sr);
      pm::StringParams sp;
      sp.f0 = fA; sp.B = bA; sp.x0 = 0.12; sp.Ms = 0.1; sp.b1 = 0.3; sp.b3 = 0; sp.floor = 0; sp.phantom = phantom;
      s.clear();
      s.setup(sp);
      pm::HammerParams h;
      h.mass = 0.01; h.a = 1e9; h.p = 2.5;
      s.strike(h, v);
      y.assign(int(2.5 * sr), 0.0);
      static float buf[480];
      for (size_t i = 0; i < y.size(); i += 480) {
        for (float& b : buf) b = 0;
        s.process(buf, 480, 1.0);
        for (int k = 0; k < 480; ++k) y[i + k] = buf[k];
      }
    };
    auto tone = [&](const std::vector<double>& y, double f) {   // amplitude at f over 0.5-2.5 s (Hann)
      double re = 0, im = 0, w = 0;
      const int a = int(0.5 * sr), n = int(y.size()) - a;
      for (int i = 0; i < n; ++i) {
        const double hw = 0.5 - 0.5 * std::cos(2 * 3.14159265358979 * i / n);
        re += hw * y[a + i] * std::cos(2 * 3.14159265358979 * f * (a + i) / sr);
        im += hw * y[a + i] * std::sin(2 * 3.14159265358979 * f * (a + i) / sr);
        w += hw;
      }
      return 2 * std::hypot(re, im) / w;
    };
    std::vector<double> off1, on1, off2, on2;
    run(1.0, 0, off1); run(1.0, 1e4, on1); run(2.0, 0, off2); run(2.0, 1e4, on2);
    std::vector<double> d1(off1.size()), d2(off2.size());
    for (size_t i = 0; i < d1.size(); ++i) { d1[i] = on1[i] - off1[i]; d2[i] = on2[i] - off2[i]; }
    s.prepare(sr);
    pm::StringParams sp;
    sp.f0 = fA; sp.B = bA; sp.x0 = 0.12; sp.Ms = 0.1; sp.b1 = 0.3; sp.b3 = 0; sp.floor = 0;
    s.clear();
    s.setup(sp);
    const double f1 = s.modeFreq(0), f2 = s.modeFreq(1);
    const double ph = tone(d1, 2 * f1), atF2 = tone(d1, f2);
    CHECK(ph > 10 * atF2, "the stretching rings at 2 f_1 = %.2f Hz, %.0f dB above f_2 = %.2f Hz", 2 * f1,
          20 * std::log10(ph / atF2), f2);
    const double up = 20 * std::log10(tone(off2, f1) / tone(off1, f1));
    const double phUp = 20 * std::log10(tone(d2, 2 * f1) / ph);
    CHECK(std::abs(phUp - 2 * up) < 1.0, "twice the blow: partial 1 up %.2f dB, its phantom up %.2f dB (2x: %.2f)", up,
          phUp, 2 * up);
  }

  // The longitudinal modes (milestone 10): after a blow they ring at k f_L, and well below f_L they
  // add nothing to the quasi-static stretching (which stays the phantoms' source).
  {
    std::printf("Longitudinal modes\n");
    const double sr = 48000, fA = 55, ratio = 15;
    auto run = [&](double lr, std::vector<double>& y, double blow = 2.0) {
      s.prepare(sr);
      pm::StringParams sp;
      sp.f0 = fA; sp.B = 2e-4; sp.x0 = 0.12; sp.Ms = 0.1; sp.b1 = 0.3; sp.b3 = 0; sp.floor = 0;
      sp.phantom = 1e4; sp.longRatio = lr; sp.longQ = 20;
      s.clear();
      s.setup(sp);
      pm::HammerParams h;
      h.mass = 0.01; h.a = 1e9; h.p = 2.5;
      s.strike(h, blow);
      y.assign(int(1.0 * sr), 0.0);
      static float buf[480];
      for (size_t i = 0; i < y.size(); i += 480) {
        for (float& b : buf) b = 0;
        s.process(buf, 480, 1.0);
        for (int k = 0; k < 480; ++k) y[i + k] = buf[k];
      }
    };
    auto band = [&](const std::vector<double>& y, double t0, double t1, double f) {   // amplitude near f
      double best = 0;
      for (double g = f * 0.97; g <= f * 1.03; g += 1) {
        double re = 0, im = 0;
        const int a = int(t0 * sr), n = int((t1 - t0) * sr);
        for (int i = 0; i < n; ++i) {
          const double w = 0.5 - 0.5 * std::cos(2 * 3.14159265358979 * i / n);
          re += w * y[a + i] * std::cos(2 * 3.14159265358979 * g * i / sr);
          im += w * y[a + i] * std::sin(2 * 3.14159265358979 * g * i / sr);
        }
        best = std::max(best, std::hypot(re, im));
      }
      return best;
    };
    std::vector<double> off, on;
    run(0, off); run(ratio, on);
    bool finite = true;
    std::vector<double> d(on.size());
    for (size_t i = 0; i < d.size(); ++i) { d[i] = on[i] - off[i]; finite = finite && std::isfinite(on[i]); }
    CHECK(finite, "the output stays finite");
    const double fl = ratio * fA, ring = band(d, 0.0, 0.06, fl), low = band(d, 0.0, 0.06, 0.3 * fl);
    CHECK(ring > 10 * low, "they ring at f_L = %.0f Hz, %.0f dB above 0.3 f_L", fl, 20 * std::log10(ring / (low + 1e-30)));
    // quadratic in the motion: half the blow, the ring falls twice as many dB as the note
    std::vector<double> off1, on1;
    run(0, off1, 1.0); run(ratio, on1, 1.0);
    std::vector<double> d1(on1.size());
    for (size_t i = 0; i < d1.size(); ++i) d1[i] = on1[i] - off1[i];
    const double note = 20 * std::log10(band(off, 0.0, 0.06, fA) / band(off1, 0.0, 0.06, fA));
    const double rung = 20 * std::log10(ring / band(d1, 0.0, 0.06, fl));
    CHECK(std::abs(rung - 2 * note) < 1.5, "twice the blow: the note up %.1f dB, the ring up %.1f (2x: %.1f)", note,
          rung, 2 * note);
  }

  std::printf(failures ? "FAILED: %d\n" : "OK\n", failures);
  return failures ? 1 : 0;
}
