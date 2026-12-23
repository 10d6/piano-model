// The soundboard: a generated modal plate, driven at the bridges, heard at two microphones.
//
// No grand's bridge admittance or board modes are open data (KB §4.1), so the board is generated
// from published statistics (KB §4.2), not measured or recorded:
//   - an orthotropic plate (stiffer along the grain and ribs than across), simply supported, on an
//     elastic foundation (the rim, crown and the strings' down-bearing) that lifts its lowest mode
//     to ≈ 85 Hz; its stiffness set so that it has the KB's modal density, ≈ 0.035 modes/Hz;
//   - mass 10 kg (Ege's upright board 9 kg; a grand's is larger and ribbed);
//   - loss factor ≈ 2 % per mode (1-3 %, seeded, KB §4.2);
//   - as heard (the Resonant body), modes on to kRingTop, 5 kHz, at an even mean level, so the strike
//     rings between the partials as five real pianos' does (MODEL.md, *The ringing board*);
//   - as the strings feel it (conductanceRatio), modes up to fTop ≈ 1.1 kHz: above it the board's waves are confined between the ribs (KB
//     §4.2), modal overlap passes 100 %, and Skudrzyk's mean value is enough: a smooth band whose
//     level is the modal part's own mean, crossed over at fTop (the voices add each key's share of
//     it to the output, Synth.cpp; this class gives the weights).
// The strings drive it at nodes along the bass and treble bridges, the keys' knocks (Synth.cpp) at two
// nodes by the keybed (the belly rail, near the board's keyboard edge); the outputs are the board's
// velocity under two microphones (one over the bass strings, one over the treble, like Iowa's).
// The board doesn't load the strings back: their bridge drain is fitted from their decays
// (MODEL.md), and the board here is what that motion sounds like.
//
// Per mode the velocity response to a force impulse is (psi_drive psi_mic / M) e^{-sigma t} cos(w t),
// with psi = 2 sin(m pi x / a) sin(n pi y / b) (modal mass M), run as a complex one-pole per mode.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>
#include <cstdint>

namespace pm {

inline constexpr int kBoardNodes = 10;      // drive points: 2 on the bass bridge, 6 on the treble, 2 at the keybed
inline constexpr int kBoardMaxModes = 96;
inline constexpr int kScatterMax = 224;       // the smooth board's all-pass sections: the plate's modes to kScatterTop
inline constexpr int kRingMax = 224;          // the ringing board's modes, to kRingTop
inline constexpr double kRingTop = 5000;      // Hz: above it the mean-value band
inline constexpr double kScatterTop = 5000;   // Hz: as far as the strings' partials go (FreeStrings::kTopHz)
inline constexpr int kBassBridgeLastKey = 40;   // MIDI: keys up to E2 cross over to the bass bridge

struct BoardParams {
  double mass = 10.0;        // kg
  double a = 1.55, b = 1.25; // m: plate (along the grain, across)
  double anisotropy = 2.5;   // D along the grain / D across (ribs make it nearer isotropic than wood)
  double fLift = 50.0;       // Hz: the foundation's lift (the lowest mode)
  double density = 0.035;    // modes per Hz, asymptotic
  double fTop = 1100.0;      // Hz: the modal part; the mean-value band above
  double eta = 0.05;         // loss factor: the strung board (MODEL.md: the bare board 1-3 %, KB §4.2)
  double etaRing = 0.02;     // loss factor of the ringing board's modes as heard (KB §4.2: 1-3 %; tools/realism.py)
  double etaSpread = 0.3;    // log-normal spread of eta across modes
  bool modal = true;         // false: the mean-value band at every frequency (no modes, no crossover); setModal
  uint32_t seed = 12345;
};

class Soundboard {
 public:
  struct Coupling { int n0 = 0, n1 = 0; float w0 = 1, w1 = 0; float hi[2] = {0, 0}; float ring = 1; };
  void prepare(double sampleRate, const BoardParams& p = {}) {
    sr_ = sampleRate;
    p_ = p;
    // the plate's modes at unit stiffness scale: f ∝ sqrt(Dx (m/a)^4 + 2H (mn/ab)^2 + Dy (n/b)^4)
    struct M { double f; int m, n; };
    M cand[40 * 40];
    int nc = 0;
    const double dx = std::sqrt(p.anisotropy), dy = 1.0 / dx, hh = 1.0;   // H = sqrt(Dx Dy)
    for (int m = 1; m <= 40; ++m)
      for (int n = 1; n <= 40; ++n) {
        const double km = m / p.a, kn = n / p.b;
        cand[nc++] = {std::sqrt(dx * km * km * km * km + 2 * hh * km * km * kn * kn + dy * kn * kn * kn * kn), m, n};
      }
    std::sort(cand, cand + nc, [](const M& x, const M& y) { return x.f < y.f; });
    // scale the stiffness so the plate alone has `density` modes per Hz up to fTop
    const int want = std::clamp(int(p.density * p.fTop + 0.5), 2, nc - 1);
    const double scale = p.fTop / cand[want].f;
    uint32_t rng = p.seed;
    auto uniform = [&rng]() { rng = rng * 1664525u + 1013904223u; return (rng >> 8) * (1.0 / 16777216.0); };
    nModes_ = 0;
    nScatter_ = 0;
    nRing_ = 0;
    for (int i = 0; i < nc && nScatter_ < kScatterMax; ++i) {
      const double fp = cand[i].f * scale;
      const double f = std::sqrt(fp * fp + p.fLift * p.fLift);   // the plate on its foundation
      if (f >= kScatterTop || f >= 0.45 * sr_) break;
      const double g = std::sqrt(-2 * std::log(uniform() + 1e-12)) * std::cos(2 * kPiB * uniform());
      const double eta = p.eta * std::exp(p.etaSpread * g);
      const double sigma = kPiB * f * eta;
      const std::complex<double> pole = std::exp(std::complex<double>(-sigma, 2 * kPiB * f) / sr_);
      // every mode to fTop, and every other one above it to kScatterTop (one section every ≈ 57 Hz,
      // closer than a bass key's partials: enough to scatter them, at half the cost), scatters the
      // smooth board's phase; those below fTop are also the resonant board's modes
      if (f < kRingTop && nRing_ < kRingMax) {
        // heard modes: each microphone weight x sqrt(f eta_m), so that modes of any frequency and loss
        // give the same mean level (the mean of |H|^2 goes as 1 / (f eta)): the even mean the path is fitted with
        const double er = p.etaRing * eta / p.eta;
        const std::complex<double> q = std::exp(std::complex<double>(-kPiB * f * er, 2 * kPiB * f) / sr_);
        rpr_[nRing_] = q.real();
        rpi_[nRing_] = q.imag();
        const double even = std::sqrt(f * er);
        for (int s = 0; s < kBoardNodes; ++s) ringDrive_[s][nRing_] = shape(cand[i].m, cand[i].n, kNodeX[s], kNodeY[s]) / sr_;
        for (int c = 0; c < 2; ++c) ringMic_[c][nRing_] = even * shape(cand[i].m, cand[i].n, kMicX[c], kMicY[c]);
        ++nRing_;
      }
      if (f < p.fTop || (i & 1)) {
        apA1_[nScatter_] = -2 * pole.real();
        apA2_[nScatter_] = std::norm(pole);
        ++nScatter_;
      }
      if (f >= p.fTop || nModes_ >= kBoardMaxModes) continue;
      pr_[nModes_] = pole.real();
      pi_[nModes_] = pole.imag();
      freq_[nModes_] = f;
      sig_[nModes_] = sigma;
      for (int s = 0; s < kBoardNodes; ++s)
        drive_[s][nModes_] = shape(cand[i].m, cand[i].n, kNodeX[s], kNodeY[s]) / p.mass / sr_;
      for (int c = 0; c < 2; ++c) mic_[c][nModes_] = shape(cand[i].m, cand[i].n, kMicX[c], kMicY[c]);
      ++nModes_;
    }
    // the mean-value band above fTop: per node and microphone, the modal part's rms transfer over
    // the top octave of the modal range, so the two meet at the same mean level
    for (int s = 0; s < kBoardNodes; ++s)
      for (int c = 0; c < 2; ++c) {
        double e = 0;
        const int G = 64;
        for (int g = 0; g < G; ++g) {
          const double f = p.fTop * (0.5 + 0.5 * (g + 0.5) / G);
          const double v = std::abs(transfer(s, c, f));
          e += v * v;
        }
        hi_[s][c] = std::sqrt(e / G);
      }
    // each node's ringing modes at the smooth board's level there: rms over both microphones, 200 Hz to 4 kHz
    for (int s = 0; s < kBoardNodes; ++s) {
      double e = 0;
      const int G = 512;
      for (int g = 0; g < G; ++g) {
        const double f = 200 * std::pow(20.0, (g + 0.5) / G);
        for (int c = 0; c < 2; ++c) e += std::norm(ringTransfer(s, c, f));
      }
      const double k = std::sqrt((hi_[s][0] * hi_[s][0] + hi_[s][1] * hi_[s][1]) / (e / G));
      for (int m = 0; m < nRing_; ++m) ringDrive_[s][m] *= k;
    }
    // the crossover: 2nd-order Butterworth high-pass at kRingTop on the mean-value band
    const double w = std::tan(kPiB * kRingTop / sr_), k = 1.0 / (1.0 + std::sqrt(2.0) * w + w * w);
    hb0_ = k; hb1_ = -2 * k; hb2_ = k;
    ha1_ = 2 * (w * w - 1) * k; ha2_ = (1 - std::sqrt(2.0) * w + w * w) * k;
    // the smooth board's phase (milestone 9): each of the plate's modes as an all-pass section, its pole the mode's
    // own (r e^{i theta}): the mean magnitude, but the partials' phases scattered as the modes scatter
    // them on the way to a microphone. The smooth board's output passed the strike through as one
    // phase-coherent pulse a period, which in the bass (two or three partials to a critical band,
    // beating at f0) measured 4-25x Iowa's roughness: the buzz the owner heard. Milestone 12: only the
    // bass's voices go through it (scL/scR in process): in the owner's blind tests it cost the middle
    // and treble ≈ 10 points (of 100) while curing the bass.
    // (the sections are set with the modes above, continuing the plate's modes up to kScatterTop)
    clear();
    // the ringing modes' response at the microphones, every hertz, for heardGain
    std::vector<std::complex<double>> q(nRing_);
    grid_.assign(size_t(kBoardNodes) * 2 * kGrid, {});
    for (int g = 0; g < kGrid; ++g) {
      const std::complex<double> e = std::exp(std::complex<double>(0, -2 * kPiB * (g + 1) / sr_));
      for (int m = 0; m < nRing_; ++m) {
        const std::complex<double> p(rpr_[m], rpi_[m]);
        q[m] = 0.5 * (1.0 / (1.0 - p * e) + 1.0 / (1.0 - std::conj(p) * e));
      }
      for (int s = 0; s < kBoardNodes; ++s)
        for (int c = 0; c < 2; ++c) {
          std::complex<double> v = 0;
          for (int m = 0; m < nRing_; ++m) v += ringDrive_[s][m] * ringMic_[c][m] * q[m];
          grid_[(size_t(s) * 2 + c) * kGrid + g] = std::complex<float>(v);
        }
    }
    // between two nodes the modes' shares partly cancel: each key's broadband level (200 Hz to 4 kHz) made good
    for (int k = 0; k < 88; ++k) {
      ringTrim_[k] = bedTrim_[k] = 1;
      ringTrim_[k] = broadbandTrim(coupling(21 + k));
      bedTrim_[k] = broadbandTrim(keybed(21 + k));
    }
  }

  // The gain that brings a partial at f (Hz) through the ringing modes, summed over the microphones, to the
  // level of the mean-value band, which the path is fitted with. The plate is one random draw; a real board and
  // its voicer leave a key's partials far more even (tools/realism.py: 5-6 dB about a smooth curve, not 9-10).
  // The strike's ring, the partials' phases and the microphones' difference stay the board's own.
  double heardGain(const Coupling& c, double f) const {
    if (f >= kGrid - 1 || f < 20) return 1;
    double got = 0, want = 0;
    for (int m = 0; m < 2; ++m) {
      got += std::norm(at(c.n0, m, f) * double(c.w0) + at(c.n1, m, f) * double(c.w1));
      want += std::pow(double(c.hi[m]), 2);
    }
    return std::clamp(std::sqrt(want / (got * std::pow(double(c.ring), 2) + 1e-300)), 0.2, 5.0);
  }

  // Resonant (the ringing modes to kRingTop and the mean-value band above) or smooth (the mean-value band at every
  // frequency). Switching clears the modes, so a resonant board starts at rest.
  void setModal(bool on) {
    if (on != p_.modal) clear();
    p_.modal = on;
  }
  bool modal() const { return p_.modal; }

  void clear() {
    for (int m = 0; m < kRingMax; ++m) zr_[m] = zi_[m] = 0;
    for (int c = 0; c < 2; ++c) hx1_[c] = hx2_[c] = hy1_[c] = hy2_[c] = 0;
    for (int c = 0; c < 2; ++c)
      for (int m = 0; m < kScatterMax; ++m) ap1_[c][m] = ap2_[c][m] = 0;
  }

  // Where key (MIDI) drives the board: two neighbouring nodes on its bridge and their weights, and
  // its share of the mean-value band at each microphone.
  Coupling coupling(int key) const {
    Coupling c;
    double pos;   // a fractional node index along the key's bridge
    if (key <= kBassBridgeLastKey) pos = std::clamp((key - 21) / double(kBassBridgeLastKey - 21), 0.0, 1.0);
    else pos = 2 + std::clamp((key - kBassBridgeLastKey - 1) / double(108 - kBassBridgeLastKey - 1), 0.0, 1.0) * 5;
    c.n0 = std::min(int(pos), kTrebleLast);
    c.n1 = std::min(c.n0 + 1, key <= kBassBridgeLastKey ? 1 : kTrebleLast);
    c.w1 = float(pos - c.n0);
    c.w0 = 1 - c.w1;
    for (int m = 0; m < 2; ++m) c.hi[m] = float(c.w0 * hi_[c.n0][m] + c.w1 * hi_[c.n1][m]);
    c.ring = float(ringTrim_[std::clamp(key - 21, 0, 87)]);
    return c;
  }

  // Where key's knock enters: the keybed's two nodes, by its place along the keyboard.
  Coupling keybed(int key) const {
    Coupling c;
    c.n0 = kBoardNodes - 2;
    c.n1 = kBoardNodes - 1;
    c.w1 = float(std::clamp((key - 21) / 87.0, 0.0, 1.0));
    c.w0 = 1 - c.w1;
    for (int m = 0; m < 2; ++m) c.hi[m] = float(c.w0 * hi_[c.n0][m] + c.w1 * hi_[c.n1][m]);
    c.ring = float(bedTrim_[std::clamp(key - 21, 0, 87)]);
    return c;
  }

  // n samples: forces (N) at each node in, the modal velocity (m/s) at each microphone added to
  // outL/outR; hiL/hiR (the voices' mean-value band, in place) high-passed at kRingTop.
  // hiL/hiR pass straight to the microphones (the smooth board) and scL/scR through the modes' phase
  // (scatter); the resonant board takes both through its crossover.
  void process(const float* const* node, float* outL, float* outR, float* hiL, float* hiR, const float* scL,
               const float* scR, int n) {
    if (!p_.modal) {
      for (int i = 0; i < n; ++i) {
        double xl = scL[i], xr = scR[i];
        scatter(xl, xr);
        outL[i] += float(xl + hiL[i]);
        outR[i] += float(xr + hiR[i]);
      }
      return;
    }
    // the nodes in use this block (a few of the ten, usually)
    int used[kBoardNodes], nu = 0;
    for (int s = 0; s < kBoardNodes; ++s)
      for (int i = 0; i < n; ++i)
        if (node[s][i] != 0) { used[nu++] = s; break; }
    const int M = nRing_;
    double in[kRingMax];
    for (int i = 0; i < n; ++i) {
      for (int m = 0; m < M; ++m) in[m] = 0;
      for (int u = 0; u < nu; ++u) {
        const double f = node[used[u]][i];
        const double* __restrict d = ringDrive_[used[u]];
        for (int m = 0; m < M; ++m) in[m] += d[m] * f;
      }
      double l = 0, r = 0;
      for (int m = 0; m < M; ++m) {
        const double zr = rpr_[m] * zr_[m] - rpi_[m] * zi_[m] + in[m];
        zi_[m] = rpr_[m] * zi_[m] + rpi_[m] * zr_[m];
        zr_[m] = zr;
        l += ringMic_[0][m] * zr;
        r += ringMic_[1][m] * zr;
      }
      outL[i] += float(l + crossover(0, hiL[i] + scL[i]));
      outR[i] += float(r + crossover(1, hiR[i] + scR[i]));
    }
  }

  // The smooth board's output path: the modes' all-pass cascade (transposed direct form II per
  // section: H = (a2 + a1 z^-1 + z^-2) / (1 + a1 z^-1 + a2 z^-2)), the same at both microphones.
  // Both microphones in one loop: independent chains, so their latencies overlap.
  void scatter(double& xl, double& xr) {
    double* __restrict l1 = ap1_[0];
    double* __restrict l2 = ap2_[0];
    double* __restrict r1 = ap1_[1];
    double* __restrict r2 = ap2_[1];
    for (int m = 0; m < nScatter_; ++m) {
      const double a1 = apA1_[m], a2 = apA2_[m];
      const double yl = a2 * xl + l1[m], yr = a2 * xr + r1[m];
      l1[m] = a1 * (xl - yl) + l2[m];
      r1[m] = a1 * (xr - yr) + r2[m];
      l2[m] = xl - a2 * yl;
      r2[m] = xr - a2 * yr;
      xl = yl;
      xr = yr;
    }
  }

  // The ringing board's transfer from node s to microphone c at f (Hz): what process does.
  std::complex<double> ringTransfer(int s, int c, double f) const {
    const std::complex<double> e = std::exp(std::complex<double>(0, -2 * kPiB * f / sr_));
    std::complex<double> v = 0;
    for (int m = 0; m < nRing_; ++m) {
      const std::complex<double> p(rpr_[m], rpi_[m]);
      v += ringDrive_[s][m] * ringMic_[c][m] * 0.5 * (1.0 / (1.0 - p * e) + 1.0 / (1.0 - std::conj(p) * e));
    }
    return v;
  }
  int ringModes() const { return nRing_; }

  // The modal part's velocity at microphone c per newton at node s, at f (Hz): what process does.
  std::complex<double> transfer(int s, int c, double f) const {
    const std::complex<double> e = std::exp(std::complex<double>(0, -2 * kPiB * f / sr_));
    std::complex<double> v = 0;
    for (int m = 0; m < nModes_; ++m) {
      const std::complex<double> p(pr_[m], pi_[m]);
      v += drive_[s][m] * mic_[c][m] * 0.5 * (1.0 / (1.0 - p * e) + 1.0 / (1.0 - std::conj(p) * e));
    }
    return v;
  }

  // The real part of the board's driving-point admittance (s/kg) at key's place on its bridge, at f
  // (Hz), over its mean in the modal range: what each partial's bridge conductance is scaled by, so
  // the strings feel the board's modes (milestone 5) and the fitted conductance stays their mean.
  // Above fTop, the mean value: 1.
  double conductanceRatio(const Coupling& c, double f) const {
    if (f >= p_.fTop) return highRatio(f);
    return conductance(c, f) / meanConductance(c);
  }
  // Above the modal range the bridge's admittance turns reactive (spring-like, KB §4.1: Wogram's
  // phase near -90° above 1 kHz), so its real part falls: (f / fTop)^-gSlope (fitted, milestone 5).
  double highRatio(double f) const { return f <= p_.fTop ? 1.0 : std::pow(f / p_.fTop, -gSlope_); }
  void setConductanceSlope(double s) { gSlope_ = s; }
  double conductance(const Coupling& c, double f) const {
    const double w = 2 * kPiB * f;
    double g = 0;
    for (int m = 0; m < nModes_; ++m) {
      const double psi = (c.w0 * drive_[c.n0][m] + c.w1 * drive_[c.n1][m]) * p_.mass * sr_;
      const double wm = 2 * kPiB * freq_[m], d = 2 * sig_[m];   // d = w_m eta
      const double a = wm * wm - w * w;
      g += psi * psi / p_.mass * w * w * d / (a * a + w * w * d * d);
    }
    return g;
  }
  double meanConductance(const Coupling& c) const {
    double g = 0;
    const int G = 256;
    for (int i = 0; i < G; ++i) g += conductance(c, 150 + (p_.fTop - 150) * (i + 0.5) / G);
    return g / G;
  }

  double topHz() const { return p_.fTop; }
  int modes() const { return nModes_; }
  double modeFreq(int m) const { return freq_[m]; }
  double modeSigma(int m) const { return sig_[m]; }
  double hiWeight(int s, int c) const { return hi_[s][c]; }
  double energy() const {
    double e = 0;
    for (int m = 0; m < nRing_; ++m) e += zr_[m] * zr_[m] + zi_[m] * zi_[m];
    return e;
  }

 private:
  static constexpr double kPiB = 3.14159265358979323846;
  static constexpr int kTrebleLast = 7;   // the treble bridge's last node
  // drive nodes (fractions of a, b): the bass bridge near the board's far edge, the treble bridge
  // a long curve across it; the microphones above the bass and the treble strings
  static constexpr double kNodeX[kBoardNodes] = {0.80, 0.70, 0.62, 0.53, 0.44, 0.35, 0.27, 0.20, 0.09, 0.09};
  static constexpr double kNodeY[kBoardNodes] = {0.22, 0.38, 0.30, 0.42, 0.53, 0.63, 0.72, 0.80, 0.25, 0.80};
  static constexpr double kMicX[2] = {0.58, 0.33};
  static constexpr double kMicY[2] = {0.31, 0.66};

  double shape(int m, int n, double x, double y) const { return 2 * std::sin(m * kPiB * x) * std::sin(n * kPiB * y); }

  double crossover(int c, double x) {
    const double y = hb0_ * x + hb1_ * hx1_[c] + hb2_ * hx2_[c] - ha1_ * hy1_[c] - ha2_ * hy2_[c];
    hx2_[c] = hx1_[c]; hx1_[c] = x; hy2_[c] = hy1_[c]; hy1_[c] = y;
    return y;
  }

  double sr_ = 48000;
  double gSlope_ = 0;
  BoardParams p_;
  int nModes_ = 0;
  double pr_[kBoardMaxModes] = {}, pi_[kBoardMaxModes] = {}, freq_[kBoardMaxModes] = {}, sig_[kBoardMaxModes] = {};
  double drive_[kBoardNodes][kBoardMaxModes] = {};   // psi at the node / M / sr: one sample's impulse
  double mic_[2][kBoardMaxModes] = {};
  std::complex<double> at(int s, int c, double f) const {   // grid_ at f, linear between hertz
    const int g = std::clamp(int(f) - 1, 0, kGrid - 2);
    const std::complex<float>* t = &grid_[(size_t(s) * 2 + c) * kGrid + g];
    const double w = f - 1 - g;
    return std::complex<double>(t[0]) * (1 - w) + std::complex<double>(t[1]) * w;
  }
  double broadbandTrim(const Coupling& c) const {
    double got = 0, want = 0;
    for (int i = 0; i < 256; ++i) {
      const double f = 200 * std::pow(20.0, (i + 0.5) / 256);
      for (int m = 0; m < 2; ++m) {
        got += std::norm(at(c.n0, m, f) * double(c.w0) + at(c.n1, m, f) * double(c.w1));
        want += std::pow(double(c.hi[m]), 2);
      }
    }
    return got > 0 ? std::sqrt(want / got) : 1.0;
  }
  static constexpr int kGrid = int(kRingTop);
  std::vector<std::complex<float>> grid_;
  int nRing_ = 0;
  double ringTrim_[88] = {}, bedTrim_[88] = {};
  double rpr_[kRingMax] = {}, rpi_[kRingMax] = {}, ringDrive_[kBoardNodes][kRingMax] = {}, ringMic_[2][kRingMax] = {};
  double zr_[kRingMax] = {}, zi_[kRingMax] = {};
  double apA1_[kScatterMax] = {}, apA2_[kScatterMax] = {};       // the smooth board's all-pass sections
  double ap1_[2][kScatterMax] = {}, ap2_[2][kScatterMax] = {};   // their state, per microphone
  int nScatter_ = 0;
  double hi_[kBoardNodes][2] = {};
  double hb0_ = 1, hb1_ = 0, hb2_ = 0, ha1_ = 0, ha2_ = 0;
  double hx1_[2] = {}, hx2_[2] = {}, hy1_[2] = {}, hy2_[2] = {};
};

}  // namespace pm
