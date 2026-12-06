// C entry points to the synth's own string and hammer (src/model/PianoString.h), for the Python
// tools (tools/fit_hammer.py, tools/check_hammer.py) through ctypes. Built natively only, as
// libpiano_model_strike.so.
//
// pm_strike uses hammer_fit.py's units: forces per unit hammer mass, r = hammer mass / struck
// strings' mass, a = the felt's force per unit hammer mass at 0.5 mm. No string loss.
#include "../src/model/PianoString.h"

extern "C" {

// Strike a string at rest and integrate until the hammer has left. Writes the first nOut modes'
// displacement amplitudes (m, per unit hammer mass scaling) to amp, and to stats: contact time (s),
// number of contacts, exit speed (m/s), modes simulated. fs: the integration rate (Hz).
int pm_strike(double f0, double B, double x, double r, double a, double p, double v, double fs,
              double fmax, int nOut, double* amp, double* stats) {
  static pm::PianoString s;   // ~16 kB of state: keep it off the ctypes caller's stack
  s.prepare(fs, fs);
  pm::StringParams sp;
  sp.f0 = f0; sp.B = B; sp.x0 = x; sp.Ms = 1.0 / r; sp.b1 = 0; sp.b3 = 0;
  sp.fMax = std::min(fmax, 0.45 * fs);
  s.clear();
  s.setup(sp);
  pm::HammerParams h;
  h.mass = 1.0; h.p = p; h.a = a;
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
