// C entry points to the synth's own string and hammer (src/model/PianoString.h), for the Python
// tools (tools/fit_hammer.py, tools/check_hammer.py) through ctypes. Built natively only, as
// libpiano_model_strike.so.
//
// pm_strike uses hammer_fit.py's units: forces per unit hammer mass, r = hammer mass / struck
// strings' mass, a = the felt's force per unit hammer mass at 0.5 mm. No string loss.
#include "../src/model/Soundboard.h"
#include "../src/model/PianoString.h"

static double g_loss = 0;   // the felt's loss (s/m) for pm_strike and pm_note_env
static double g_feltMass = 0, g_feltHz = 0;   // the felt layer (HammerParams), likewise

extern "C" {

// Set the felt's loss (HammerParams::loss, s/m) the following strikes use.
void pm_set_hammer_loss(double loss) { g_loss = loss; }
// Set the felt layer (HammerParams::feltMass, feltHz) the following strikes use (0: a rigid head).
void pm_set_felt_layer(double mass, double hz) { g_feltMass = mass; g_feltHz = hz; }

// Strike a string at rest and integrate until the hammer has left. Writes the first nOut modes'
// displacement amplitudes (m, per unit hammer mass scaling) to amp, and to stats: contact time (s),
// number of contacts, exit speed (m/s), modes simulated. fs: the integration rate (Hz).
int pm_strike(double f0, double B, double x, double r, double a, double p, double v, double fs,
              double fmax, int nOut, double* amp, double* stats) {
  static pm::PianoString s;   // ~16 kB of state: keep it off the ctypes caller's stack
  s.prepare(fs, fs);
  pm::StringParams sp;
  sp.f0 = f0; sp.B = B; sp.x0 = x; sp.Ms = 1.0 / r; sp.b1 = 0; sp.b3 = 0; sp.floor = 0;
  sp.fMax = std::min(fmax, 0.45 * fs);
  s.clear();
  s.setup(sp);
  pm::HammerParams h;
  h.mass = 1.0; h.p = p; h.a = a; h.loss = g_loss; h.feltMass = g_feltMass; h.feltHz = g_feltHz;
  s.strike(h, v);
  float sink[64];
  const int maxSamples = int(0.031 * fs) + 1;
  for (int i = 0; i < maxSamples && s.hammerActive(); i += 64) {
    for (int j = 0; j < 64; ++j) sink[j] = 0;
    s.process(sink, 64, 0.0);
  }
  for (int k = 0; k < nOut; ++k) amp[k] = k < s.modes() ? s.modeAmplitude(k) : 0.0;
  stats[0] = s.stats().contactSec;
  stats[1] = s.stats().contacts;
  stats[2] = s.stats().exitSpeed;
  stats[3] = s.modes();
  return s.modes();
}

}

extern "C" {

// Render one key and write each of its first nPart partials' output envelopes (N, |complex
// amplitude|, beats included) every `hop` seconds for `seconds`, into env[n * frames + i].
// k: f0, B, x0, Ms, b1, b3, strings, detune0, detune1, detune2, Xh, Gv, Gh, Gvh, fMax, Xv, bDev0, bDev1, bDev2,
//    midi (> 0: each partial's bridge conductance follows the board's Re Y at the key, as the synth's),
//    the conductance's slope above the modal range
// h: hammer mass, p, a, speed, tilt, uneven0, uneven1, uneven2, felt layer's mass share, its resonance (Hz).
// d (may be null): damper landing time (s; <= 0: none), its rate on the vertical and on the horizontal
// polarisation.  Returns frames written.
int pm_note_env(const double* k, const double* h, double sr, double seconds, double hop, int nPart,
                double* env, const double* d) {
  static pm::PianoString s;
  s.prepare(sr);
  pm::StringParams sp;
  sp.f0 = k[0]; sp.B = k[1]; sp.x0 = k[2]; sp.Ms = k[3]; sp.b1 = k[4]; sp.b3 = k[5];
  sp.strings = int(k[6]); sp.detune[0] = k[7]; sp.detune[1] = k[8]; sp.detune[2] = k[9];
  sp.Xh = k[10]; sp.Gv = k[11]; sp.Gh = k[12]; sp.Gvh = k[13]; sp.fMax = k[14]; sp.Xv = k[15]; sp.floor = 0;
  sp.bDev[0] = k[16]; sp.bDev[1] = k[17]; sp.bDev[2] = k[18];
  static pm::Soundboard board;
  static double boardRate = 0;
  static double gr[pm::kMaxModes];
  if (k[19] > 0) {
    if (boardRate != 48000) { board.prepare(48000); boardRate = 48000; }
    board.setConductanceSlope(k[20]);
    const auto c = board.coupling(int(k[19]));
    const double meanG = board.meanConductance(c);
    for (int n = 0; n < pm::kMaxModes; ++n) {
      const double kk = n + 1, f = kk * sp.f0 * std::sqrt(1 + sp.B * kk * kk);
      gr[n] = f >= board.topHz() ? board.highRatio(f) : board.conductance(c, f) / meanG;
    }
    sp.gRatio = gr;
  }
  s.clear();
  s.setup(sp);
  pm::HammerParams hp;
  hp.mass = h[0]; hp.p = h[1]; hp.a = h[2]; hp.tilt = h[4];
  hp.uneven[0] = h[5]; hp.uneven[1] = h[6]; hp.uneven[2] = h[7];
  hp.loss = g_loss; hp.feltMass = h[8]; hp.feltHz = h[9];
  s.strike(hp, h[3]);
  const int step = std::max(1, int(hop * sr + 0.5));
  const int frames = int(seconds / hop);
  float buf[4096];
  for (int f = 0; f < frames; ++f) {
    if (d && d[0] > 0 && std::abs(f * hop - d[0]) < 0.5 * hop) s.setExtraLoss(d[1], d[2]);
    for (int n = 0; n < nPart; ++n) {
      double re = 0, im = 0;
      if (n < s.modes()) s.partialOutput(n, re, im);
      env[n * frames + f] = std::hypot(re, im);
    }
    for (int done = 0; done < step;) {
      const int c = std::min(step - done, 4096);
      s.process(buf, c, 0.0);
      done += c;
    }
  }
  return frames;
}

}
