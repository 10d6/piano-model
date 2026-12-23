// Piano Model: a physically modelled piano on synthkit. docs/PLAN.md is the plan; docs/MODEL.md
// says what is modelled so far and how it was checked.
//
// Each key is 1-3 stiff, lossy strings in two polarisations, coupled through the bridge and struck
// by a felt hammer, with the tuning, inharmonicity, losses, bridge and hammer of the Iowa MIS
// Steinway B (src/PianoTables.h, made by tools/make_tables.py), and the measured dampers. The strings'
// force on the bridge drives a generated soundboard (model/Soundboard.h) heard at two microphones,
// through a radiation filter fitted to the recordings (model/Radiation.h), then an optional room.
// Not yet: pedal resonance (milestone 5).
#include <synthkit/synth.h>

#include "PianoTables.h"
#include "model/FreeStrings.h"
#include "model/PianoString.h"
#include "model/Radiation.h"
#include "model/Soundboard.h"

using namespace sk;

namespace {

constexpr int kKeys = 88;
constexpr double kSpeedFF = 4.0;       // m/s: ff on the Iowa recordings (the hammer fit's convention)
constexpr double kVelFF = 110.0 / 127; // the key velocity that plays ff
constexpr double kTouchExp = 1.7;      // speed = 4 m/s (vel / ff)^1.7: pp (vel 30) 0.44, mf (64) 1.6 m/s
constexpr double kVelPP = 30.0 / 127;  // the key velocity that plays pp (Iowa's): the power law holds from here up
constexpr double kSpeedSoftest = 0.25; // m/s at velocity 1: below pp the speed falls log-linearly to this
                                       // (milestone 9: the power law went to zero, so velocity 10 played
                                       // 47 dB under ff and the bottom of the touch was silent; now 1-127
                                       // spans ≈ 30 dB in the middle)
constexpr double kHammerKeyRatio = 5;  // the hammer moves ≈ 5x faster than the key (KB §3.3)
constexpr double kUndampedReturn = 0.02;  // s: an undamped key's return to its rail after key-up
constexpr double kDamperMass = 0.025;  // kg: a damper head, its wire and lead (grands: ≈ 20-30 g)
constexpr double kDamperSpeed = 0.31;
constexpr double kLongitudinalRatio = 15;   // the first longitudinal mode over f0 (KB §2.5: 12.7-20; E1 14.6): EA = r^2 T
constexpr double kPhantomTopHz = 523;       // stretching computed below C5 (the phantoms are the bass's, KB §10.7)
// The bridge's reactance from partial to partial, re its conductance (RMS): the generated plate's own is 1.7 below
// 500 Hz at a 2 % loss factor; at 2 (and 1 between a unison's strings) neighbouring partials beat as
// independently as real pianos' do (tools/realism.py)
constexpr double kReactanceSpread = 2.0, kReactancePerString = 1.0;
// The bridge drains the treble's low partials (below ~1.5 kHz) harder than the fitted table has it, which follows
// each key's first eight partials together and left the fundamental falling at 20 dB/s at C6, where five real pianos
// fall at 40-87 and then settle: x1 at F#4, 1.8 at D5, 3 at G#5, 4 from E6. The unisons there are twice as far apart.
constexpr double kTrebleDrainHz = 1500;
inline double trebleDrain(int key) {
  constexpr double at[4] = {66, 74, 80, 88}, x[4] = {1, 1.8, 3, 4};
  if (key <= at[0]) return 1;
  for (int i = 0; i < 3; ++i)
    if (key < at[i + 1]) return x[i] + (x[i + 1] - x[i]) * (key - at[i]) / (at[i + 1] - at[i]);
  return x[3];
}
// s: the strike's knock. Real ones are thuds, mostly 63-500 Hz and 20 dB down by 1 kHz (KB §10.13); the 0.5 ms
// pulse fitted below 700 Hz only was a click to 16 kHz, and grew with the touch.
constexpr double kKnockPulse = 0.002;
// How much of a key's sound goes through the smooth board's scatter (milestone 12): all of it up to F3,
// half at F#3, none from G3 (the owner's blind tests: it cures the bass's buzz and costs the middle and treble;
// with the crossfade at E3-A3, G3 pp kept 40 % of it and rated 52 against milestone 7's 94; without it
// E3 and F3 buzz, 0.3 asper against Iowa's 0.05-0.08, while G3 up is near Iowa's).
double scatterShare(int key) { return std::clamp((55.0 - key) / 2.0, 0.0, 1.0); }

// The hammer's speed (m/s) for a key velocity (0-1): Iowa's pp, mf and ff at 30, 64 and 110 by the
// power law, and below pp log-linear down to the softest touch at velocity 1.
double hammerSpeed(double vel) {
  const double vpp = kSpeedFF * std::pow(kVelPP / kVelFF, kTouchExp);
  if (vel >= kVelPP) return kSpeedFF * std::pow(vel / kVelFF, kTouchExp);
  const double t = std::clamp((vel * 127 - 1) / (kVelPP * 127 - 1), 0.0, 1.0);
  return kSpeedSoftest * std::pow(vpp / kSpeedSoftest, t);
}
// A nominal grand's speaking length (m): 0.62 at C4, x 2^(-0.95/12) a semitone up, the bass foreshortened
// to 1.65 at A0 (its shape along the keyboard is what matters: the bridge's share is fitted)
double speakingLength(int key) {
  if (key >= 48) return 0.62 * std::pow(2.0, -(key - 60) * 0.95 / 12);
  const double l48 = 0.62 * std::pow(2.0, 12 * 0.95 / 12);
  return l48 + (1.65 - l48) * (48 - key) / 27.0;
}  // m/s: it lands at a free fall's speed from 5 mm
constexpr double kKeyReturnSpeed = 0.15;  // m/s: an undamped key back against its rail
constexpr double kSilentLevel = 1e-5;  // output level (full scale = 1, -100 dB) below which a voice is done
constexpr double kCullLevel = 5.6e-6;  // output level (-105 dB) below which a partial is culled (milestone 12:
                                       // both were absolute, 2e-5 and 1 mN at the bridge, so a quiet note met
                                       // them early: G#6 pp, peaking at -64 dBFS, was culled to silence by 1.25 s,
                                       // and the listening test, at its reference's level, heard it cut short)
constexpr double kNominalMobility = 1.5e-3;   // s/kg: the board's mean (Soundboard.h), for a voice's level
constexpr double kWet = 0.1062;        // the room's level (synthkit's piano's)

int keyIndex(int note) { return std::clamp(note - pm::tables::kFirstKey, 0, kKeys - 1); }

}  // namespace

struct PianoModel;

struct PianoVoice : Voice {
  explicit PianoVoice(PianoModel& s) : synth(s) {}
  void prepare(const PrepareInfo& info) override {
    sr = info.sampleRate;
    str.prepare(sr);
    str.clear();
  }
  void start(const NoteOn& n, const StartInfo& s) override;
  void render(VoiceContext& ctx, Buffer& out) override;
  bool active() const override {
    return str.hammerActive() || str.level() * gain * kNominalMobility * pm::tables::kOutGain > kSilentLevel;
  }

  PianoModel& synth;
  pm::PianoString str;
  double sr = 48000;
  int key = 60;
  double vel = 0.5;
  bool pending = false;          // a strike to start at the next render
  double releasedFor = 0;        // seconds since key-up (and pedal up)
  double damperLoss = -1;        // the extra loss last set (1/s)
  double gain = 1;               // this key's path gain to the microphones
  pm::Soundboard::Coupling cp;   // where it drives the board
  double gRatio[pm::kMaxModes] = {};   // each partial's bridge conductance re the mean: the board's Re Y
  pm::Soundboard::Coupling kb;   // where its knock enters (the keybed)
  // knocks, half-sine force pulses into the board: the key bottoming on the keybed (with the strike,
  // through the keybed: kKnockMass is its momentum's effective share); at key-up the damper's felt
  // landing on the strings, which carry it to the bridge (or, above the dampers, the key back on its rail)
  const pm::Soundboard::Coupling* kc = &kb;
  double knockF0 = 0;            // N (x output gain)
  int knockAt = 0, knockLen = 1; // samples into the pulse (negative: still to come)
  bool knocking = false, wasReleased = false;
  void knock(const pm::Soundboard::Coupling& c, double momentum, double tau, double level, int delay = 0) {
    kc = &c;
    knockLen = std::max(2, int(tau * sr + 0.5));
    knockF0 = level * 1.5707963267948966 * momentum / tau * pm::tables::kOutGain;
    knockAt = -delay;
    knocking = knockF0 != 0;
  }
  float buf[kControlBlock] = {};
  float raw[kControlBlock] = {};   // the bridge force before the key's shelf (the board's and strings' drive)
  float vext[kControlBlock] = {};
  double tb0 = 1, tb1 = 0, tb2 = 0, ta1 = 0, ta2 = 0, tz1 = 0, tz2 = 0;   // the key's shelf (RBJ, milestone 11)
  double kz1 = 0, kz2 = 0;                                                  // its state for the knocks
};

struct PianoModel : Synth {
  Param hardness, strikePoint, hammerMass, keyNoise, stretch, stiffness, unison, bridge, body, roomMix, roomSpace, roomDecay;

  pm::Soundboard board;
  pm::Radiation radiation;
  dsp::Reverb reverb;
  float node[pm::kBoardNodes][kControlBlock] = {};   // the voices' forces at the bridge nodes (x kOutGain)
  float rawF[pm::kBoardNodes][kControlBlock] = {};   // the same in newtons, unscaled: what moves the bridge
  // the strings no hammer struck (model/FreeStrings.h)
  pm::FreeStrings freeStrings;
  float keyF[pm::FreeStrings::kKeys][kControlBlock] = {};
  pm::Soundboard::Coupling keyCp[pm::FreeStrings::kKeys];
  double keyGain[pm::FreeStrings::kKeys] = {};
  double nodeG[pm::kBoardNodes] = {};
  long block = 0;
  // the bridge's velocity at each key from every other string, kRing samples of it: the struck strings
  // are driven by it kDriveDelay samples late (each partial's drive turned forward to match)
  static constexpr int kRing = 64, kDriveDelay = kControlBlock + pm::FreeStrings::kDecimate;   // + a bank step: its share is done by then
  float vRing[pm::FreeStrings::kKeys][kRing] = {};
  float keyRaw[pm::FreeStrings::kKeys][kControlBlock] = {};   // each voiced key's own force (N)
  float vNode[pm::kBoardNodes][kControlBlock] = {};
  long sampleTime = 0;
  long voicedBlock[pm::FreeStrings::kKeys] = {};
  double pedalDepth = 0;
  long pedalBlock = -1;
  double builtStretch = -1, builtStiffness = -1, builtBridge = -1, builtUnison = -1;
  // the pedal's own knock (KB §10.15): a half-sine force into the bridge along its length when the
  // damper rail lifts (press) and when it lands (release), so the press sets the free strings ringing
  double lastDepth = 0;
  int pedalKnockAt = 0, pedalKnockLen = 1;
  double pedalKnockF = 0;   // N
  float hiL[kControlBlock] = {}, hiR[kControlBlock] = {};
  float scL[kControlBlock] = {}, scR[kControlBlock] = {};   // the bass's sound, through the board's scatter
  float revL[kControlBlock] = {}, revR[kControlBlock] = {}, wetL[kControlBlock] = {}, wetR[kControlBlock] = {};

  void defineParams(ParamBuilder& b) override {
    hardness = b.add("hammer.hardness").name("Hardness").range(25, 400).log().def(100).unit("%").group("Hammer");
    hammerMass = b.add("hammer.mass").name("Hammer mass").range(50, 200).log().def(100).unit("%").group("Hammer");
    strikePoint = b.add("hammer.strike").name("Strike point").range(50, 150).def(100).unit("%").group("Hammer");   // of the piano's own, per key
    keyNoise = b.add("key.noise").name("Key noise").range(0, 400).def(100).unit("%").group("Hammer");
    stretch = b.add("string.stretch").name("Stretch").range(0, 200).def(100).unit("%").group("Strings");
    stiffness = b.add("string.stiffness").name("Stiffness").range(0, 400).def(100).unit("%").group("Strings");
    unison = b.add("string.unison").name("Unison").range(0, 400).def(100).unit("%").group("Strings");
    bridge = b.add("bridge.coupling").name("Bridge").range(0, 400).def(100).unit("%").group("Strings");
    body = b.add("board.body").name("Body").choices({"Smooth", "Resonant"}).def(1).group("Soundboard");
    roomMix = b.add("room.mix").name("Room").range(0, 100).def(0).unit("%").group("Room");
    roomSpace = b.add("room.space").name("Space").choices({"Room", "Chamber", "Hall", "Cathedral", "Plate"}).def(2).group("Room");
    roomDecay = b.add("room.decay").name("Decay").range(25, 400).log().def(100).unit("%").group("Room");
  }

  double sampleRate = 48000;
  double meanHi[2] = {0, 0};
  static constexpr double kPedalKnockTau = 0.006;   // s: its energy at 63-125 Hz (KB §10.15)

  void prepare(const PrepareInfo& info) override {
    sampleRate = info.sampleRate;
    board.prepare(info.sampleRate);
    board.setConductanceSlope(pm::tables::kBridgeGSlope);
    pm::RadiationParams rp;
    rp.hpHz = pm::tables::kRadHpHz;
    rp.hpStages = pm::tables::kRadHpStages;
    rp.shelfHz = pm::tables::kRadShelfHz;
    rp.shelfDb = pm::tables::kRadShelfDb;
    radiation.prepare(info.sampleRate, rp);
    reverb.prepare(info.sampleRate);
    for (auto& n : node) std::fill(n, n + kControlBlock, 0.f);
    for (auto& n : rawF) std::fill(n, n + kControlBlock, 0.f);
    freeStrings.prepare(info.sampleRate);
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) {
      keyCp[k] = board.coupling(21 + k);
      keyGain[k] = std::pow(10.0, pm::tables::kPathGainDb[k] / 20) * pm::tables::kOutGain;
      voicedBlock[k] = -1;
      meanHi[0] += keyCp[k].hi[0] / 88.0;
      meanHi[1] += keyCp[k].hi[1] / 88.0;
    }
    lastDepth = 0;
    pedalKnockAt = pedalKnockLen = 0;
    builtStretch = builtStiffness = builtBridge = -1;
    block = 0;
    sampleTime = 0;
    for (auto& r : vRing) std::fill(r, r + kRing, 0.f);
  }

  // (Re)build the free strings for the current stretch, stiffness and bridge (not while playing).
  void buildFreeStrings(double stretchPct, double stiffPct, double bridgePct, double unisonPct) {
    namespace T = pm::tables;
    pm::FreeStrings::Key keys[pm::FreeStrings::kKeys];
    double gs[pm::kBoardNodes] = {}, ws[pm::kBoardNodes] = {};
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) {
      auto& K = keys[k];
      K.B = T::kB[k] * 0.01 * stiffPct;
      const double f1 = 440.0 * std::pow(2.0, (k + 21 - 69 + 0.01 * stretchPct * 0.01 * T::kStretchCents[k]) / 12);
      K.f0 = f1 / std::sqrt(1 + K.B);
      K.b1 = T::kB1[k];
      K.b3 = T::kB3[k];
      K.Ms = T::kStringMass[k];
      K.strings = T::kStrings[k];
      for (int j = 0; j < 3; ++j) {
        K.detune[j] = T::kUnisonCents[k] * 0.01 * unisonPct * T::kUnisonPattern[k][j];
        K.bDev[j] = T::kBSpread * T::kBPattern[k][j];
      }
      K.damper = T::kDamperRate[k] * T::kDamperVFraction;
      K.n0 = keyCp[k].n0; K.n1 = keyCp[k].n1; K.w0 = keyCp[k].w0; K.w1 = keyCp[k].w1;
      const double G = T::kBridgeG[k] * 0.01 * bridgePct;
      gs[K.n0] += K.w0 * G; ws[K.n0] += K.w0;
      gs[K.n1] += K.w1 * G; ws[K.n1] += K.w1;
    }
    for (int s = 0; s < pm::kBoardNodes; ++s) nodeG[s] = ws[s] > 0 ? gs[s] / ws[s] : 0;
    freeStrings.build(keys);
    builtStretch = stretchPct; builtStiffness = stiffPct; builtBridge = bridgePct; builtUnison = unisonPct;
  }

  // The voices have added their mean-value band into io and their forces into node[] (and rawF[]):
  // the free strings, the board's modes, the crossover, the radiation, then the room (or the multi's
  // shared one).
  void processGlobal(GlobalContext& ctx, Buffer& io) override {
    const int n = std::min(io.frames, kControlBlock);
    board.setModal(ctx.choice(body) == 1);
    for (int i = 0; i < n; ++i) { hiL[i] = io.left[i]; hiR[i] = io.right[i]; io.left[i] = io.right[i] = 0; }
    runFreeStrings(ctx, n);
    const float* nodes[pm::kBoardNodes];
    for (int s = 0; s < pm::kBoardNodes; ++s) nodes[s] = node[s];
    board.process(nodes, io.left, io.right, hiL, hiR, scL, scR, n);
    std::fill(scL, scL + n, 0.f);
    std::fill(scR, scR + n, 0.f);
    for (auto& b : node) std::fill(b, b + n, 0.f);
    for (auto& b : rawF) std::fill(b, b + n, 0.f);
    ++block;
    sampleTime += n;
    radiation.process(io.left, io.right, n);
    if (ctx.bus().shared) return;   // the kit sends this output to the multi's room
    Ramp mix = ctx.ramp(roomMix);
    bool on = false;
    for (int i = 0; i < n; ++i) { revL[i] = io.left[i]; revR[i] = io.right[i]; wetL[i] = wetR[i] = 0; on = on || mix.at(i) > 0; }
    dsp::Reverb::Settings st{ctx.choice(roomSpace), 0.01f * ctx.get(roomDecay), 1.f, 50.f, 0.f, 0.f, 20.f, 20000.f, on};
    if (reverb.process(st, revL, revR, wetL, wetR, n))
      for (int i = 0; i < n; ++i) {
        io.left[i] += mix.at(i) * 0.01f * float(kWet) * wetL[i];
        io.right[i] += mix.at(i) * 0.01f * float(kWet) * wetR[i];
      }
  }

  // The free strings this block: which keys are voiced, how far the dampers are lifted, the bridge's
  // motion driving them, and their forces into the board through each key's path.
  void runFreeStrings(GlobalContext& ctx, int n) {
    const double st = ctx.get(stretch), sf = ctx.get(stiffness), br = ctx.get(bridge), un = ctx.get(unison);
    if (st != builtStretch || sf != builtStiffness || br != builtBridge || un != builtUnison) buildFreeStrings(st, sf, br, un);
    double depth = pedalDepth;
    if (pedalBlock != block) {   // no voice reported it: the kit's half-pedal mapping of CC64
      double x = ctx.cc(64);
      if (x > 1) x /= 127;
      depth = std::clamp((x - 0.10) / 0.75, 0.0, 1.0);
    }
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) freeStrings.setKey(k, voicedBlock[k] == block, depth);
    if ((lastDepth < 0.5) != (depth < 0.5)) {   // the rail lifts or lands
      const double p = depth >= 0.5 ? pm::tables::kPedalPress : pm::tables::kPedalRelease;
      pedalKnockLen = std::max(2, int(kPedalKnockTau * sampleRate + 0.5));
      pedalKnockF = 1.5707963267948966 * p / kPedalKnockTau;
      pedalKnockAt = 0;
    }
    lastDepth = depth;
    if (pedalKnockAt < pedalKnockLen) {
      const int nb = pm::kBoardNodes - 2;
      for (int i = 0; i < n && pedalKnockAt < pedalKnockLen; ++i, ++pedalKnockAt) {
        const float f = float(pedalKnockF * std::sin(3.141592653589793 * (pedalKnockAt + 0.5) / pedalKnockLen) / nb);
        for (int s = 0; s < nb; ++s) {
          rawF[s][i] += f;
          node[s][i] += float(f * pm::tables::kOutGain);
        }
        const float h = float(f * pm::tables::kOutGain * nb);
        hiL[i] += h * float(meanHi[0]);
        hiR[i] += h * float(meanHi[1]);
      }
    }
    const float* f[pm::kBoardNodes];
    for (int s = 0; s < pm::kBoardNodes; ++s) f[s] = rawF[s];
    float* out[pm::FreeStrings::kKeys];
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) out[k] = keyF[k];
    freeStrings.process(f, nodeG, pm::kBoardNodes - 2, n, out);
    for (int s = 0; s < pm::kBoardNodes - 2; ++s)   // the voices' share of the bridge's velocity (the bank's is its own)
      for (int i = 0; i < n; ++i) vNode[s][i] = float(nodeG[s] * rawF[s][i]);
    // each key's bridge velocity from the voices, less its own strings' share (their own coupling is
    // in PianoString); the free strings' share is added as the voices read it
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) {
      const auto& c = keyCp[k];
      const bool voiced = voicedBlock[k] == block;
      const double w0 = c.w0, w1 = c.w1;   // in double: the weights and velocities are floats
      const double self = w0 * w0 * nodeG[c.n0] + w1 * w1 * nodeG[c.n1];
      for (int i = 0; i < n; ++i) {
        const double v = w0 * vNode[c.n0][i] + w1 * vNode[c.n1][i] - (voiced ? self * keyRaw[k][i] : 0.0);
        vRing[k][(sampleTime + i) & (kRing - 1)] = float(v);
      }
    }
    for (int k = 0; k < pm::FreeStrings::kKeys; ++k) {
      if (!freeStrings.active(k)) continue;
      const auto& c = keyCp[k];
      const float g = float(keyGain[k]);
      const float sc = float(scatterShare(k + 21)), dr = 1 - sc;
      for (int i = 0; i < n; ++i) {
        const float b = g * keyF[k][i];
        node[c.n0][i] += c.w0 * c.ring * b;
        node[c.n1][i] += c.w1 * c.ring * b;
        hiL[i] += dr * c.hi[0] * b;
        hiR[i] += dr * c.hi[1] * b;
        scL[i] += sc * c.hi[0] * b;
        scR[i] += sc * c.hi[1] * b;
      }
    }
  }

  std::unique_ptr<Voice> makeVoice() override { return std::make_unique<PianoVoice>(*this); }

  // The piano's stretch tuning (cents re its own A4), scaled by Stretch; sk.a4 sets concert pitch.
  double tune(int note, const NoteContext& n) override {
    return note + 0.01 * n.get(stretch) * 0.01 * pm::tables::kStretchCents[keyIndex(note)];
  }

  // One voice per key: a key struck again while its string rings strikes that string.
  int allocateVoice(const NoteOn& n, VoicePool& pool) override {
    for (int i = 0; i < pool.size(); ++i)
      if (pool.state(i) != VoicePool::State::Free && pool.state(i) != VoicePool::State::Fading && pool.note(i) == n.note)
        return i;
    return pool.defaultAllocate(n);
  }
};

void PianoVoice::start(const NoteOn& n, const StartInfo& s) {
  key = n.note;
  vel = n.vel;
  if (!s.sounding) str.clear();   // a ringing string (a restrike) is struck as it is
  pending = true;                 // the strike needs the voice's pitch and parameters: first render
  releasedFor = 0;
  damperLoss = -1;
  wasReleased = false;
}

void PianoVoice::render(VoiceContext& ctx, Buffer& out) {
  namespace T = pm::tables;
  const int i = keyIndex(key);
  if (pending) {
    pending = false;
    const double B = T::kB[i] * 0.01 * ctx.get(synth.stiffness);
    pm::StringParams sp;
    sp.f0 = ctx.pitchHz() / std::sqrt(1.0 + B);   // pitchHz is the fundamental, f1 = f0 sqrt(1 + B)
    sp.B = B;
    sp.x0 = std::clamp(T::kStrikePoint[i] * 0.01 * ctx.get(synth.strikePoint), 0.03, 0.4);
    sp.Ms = T::kStringMass[i];
    sp.b1 = T::kB1[i];
    sp.b3 = T::kB3[i];
    sp.strings = T::kStrings[i];
    const double spread = T::kUnisonCents[i] * 0.01 * ctx.get(synth.unison);
    for (int j = 0; j < 3; ++j) {
      sp.detune[j] = spread * T::kUnisonPattern[i][j];
      sp.bDev[j] = T::kBSpread * T::kBPattern[i][j];
    }
    sp.Gv = T::kBridgeG[i] * 0.01 * ctx.get(synth.bridge);
    sp.Gh = sp.Gv * T::kGhRatio;
    sp.Gvh = sp.Gv * T::kGvhRatio;
    sp.Xv = sp.Gv * T::kXRatio;
    sp.Xh = sp.Gv * T::kXhRatio;
    cp = synth.board.coupling(key);
    // the strings feel the board's modes: each partial's conductance follows its Re Y (milestone 5)
    const double meanG = synth.board.meanConductance(cp);
    for (int n = 0; n < pm::kMaxModes; ++n) {
      const double k = n + 1, f = k * sp.f0 * std::sqrt(1 + B * k * k);
      gRatio[n] = f >= synth.board.topHz() ? synth.board.highRatio(f) : synth.board.conductance(cp, f) / meanG;
    }
    // the treble's bridge and unisons (MODEL.md, *The treble's two-stage decay*)
    const double drain = trebleDrain(key), apart = 1 + std::clamp((key - 66) / 10.0, 0.0, 1.0);
    for (int n = 0; n < pm::kMaxModes; ++n) gRatio[n] *= 1 + (drain - 1) / (1 + std::pow((n + 1) * sp.f0 / kTrebleDrainHz, 2));
    for (int j = 0; j < 3; ++j) sp.detune[j] *= apart;
    sp.gRatio = gRatio;
    if (ctx.choice(synth.body) == 1) {   // the board's modes pull each partial its own way (MODEL.md, *The ringing board*)
      sp.xSpread = kReactanceSpread;
      sp.xString = kReactancePerString;
    }
    sp.seed = uint32_t(key);
    gain = std::pow(10.0, T::kPathGainDb[i] / 20);
    sp.floor = kCullLevel / (gain * kNominalMobility * T::kOutGain);   // the cull, as a force at this key's bridge
    // the stretching's tension on the bridge: beta r^2 pi^2 f0^2 m_s / L per sum of n^2 q^2 (per string)
    sp.phantom = sp.f0 < kPhantomTopHz
                     ? T::kPhantomBridge * kLongitudinalRatio * kLongitudinalRatio * 9.869604401089358 * sp.f0 * sp.f0 *
                           (sp.Ms / sp.strings) / speakingLength(key)
                     : 0.0;
    sp.longRatio = sp.phantom != 0 ? kLongitudinalRatio : 0.0;   // milestone 10
    sp.longQ = T::kLongQ;
    str.setDriveDelay(PianoModel::kDriveDelay);
    str.setup(sp);
    if (ctx.choice(synth.body) == 1)
      for (int n = 0; n < str.modes(); ++n) str.setHeard(n, synth.board.heardGain(cp, str.modeHz(n)));
    {   // the key's high shelf to the microphones, at the radiation's corner (tools/fit_path.py --tilt)
      const double w = 2 * 3.141592653589793 * T::kRadShelfHz / ctx.sampleRate();
      const double cw = std::cos(w), al = std::sin(w) / (2 * 0.7071), A = std::pow(10.0, T::kPathTiltDb[i] / 40);
      const double sa = 2 * std::sqrt(A) * al, a0 = (A + 1) - (A - 1) * cw + sa;
      tb0 = A * ((A + 1) + (A - 1) * cw + sa) / a0;
      tb1 = -2 * A * ((A - 1) + (A + 1) * cw) / a0;
      tb2 = A * ((A + 1) + (A - 1) * cw - sa) / a0;
      ta1 = 2 * ((A - 1) - (A + 1) * cw) / a0;
      ta2 = ((A + 1) - (A - 1) * cw - sa) / a0;
      tz1 = tz2 = kz1 = kz2 = 0;
    }
    pm::HammerParams h;
    h.mass = T::kHammerMass[i] * 0.01 * ctx.get(synth.hammerMass);
    h.p = T::kFeltP[i];
    h.a = T::kFeltA[i] * 0.01 * ctx.get(synth.hardness) * T::kHammerMass[i] / h.mass;  // same felt, heavier head
    h.tilt = T::kTilt;
    h.feltMass = T::kFeltLayerMass;
    h.feltHz = T::kFeltLayerHz[i];
    for (int j = 0; j < 3; ++j) h.uneven[j] = T::kUneven * T::kStrikePattern[i][j];
    double soft = ctx.cc(67);
    if (soft > 1) soft /= 127;
    if (soft >= 0.5 && T::kStrings[i] >= 2) h.uneven[T::kStrings[i] - 1] = -1;   // una corda: the action shifted,
                                                                                  // the hammer misses a string
    const double v = hammerSpeed(vel);
    str.strike(h, v);
    kb = synth.board.keybed(key);
    // the key's speed at the bottom: the hammer's / 5 at ff, less in proportion at softer touches,
    // where the key is eased down rather than struck (KB §3.3); the exponent is fitted
    const double keySpeed = v / kHammerKeyRatio * std::pow(v / kSpeedFF, T::kKnockExp - 1);
    knock(kb, T::kKnockMass * keySpeed, kKnockPulse, 0.01 * ctx.get(synth.keyNoise));
  }
  double loss = 0;
  // dampers (KB §10.13-10.14): after key-up (and with the pedal up), once the felt has landed, one
  // added loss on every mode, no change of frequency
  const int ki = keyIndex(key);
  if (ctx.released() && !wasReleased) {   // key-up: the damper lands (or the key reaches its rail)
    wasReleased = true;
    const double level = 0.01 * ctx.get(synth.keyNoise);
    if (T::kDamperRate[ki] > 0)
      knock(cp, kDamperMass * kDamperSpeed, T::kReleaseTau, level, int(T::kDamperDelay[ki] * sr));
    else
      knock(kb, T::kKnockMass * kKeyReturnSpeed, T::kReleaseTau, level, int(kUndampedReturn * sr));
  }
  if (ctx.released() && pm::tables::kDamperRate[ki] > 0) {
    releasedFor += out.frames / sr;
    if (releasedFor >= pm::tables::kDamperDelay[ki]) {
      const double lift = 1.0 - ctx.pedal();                                     // half pedal: partly lifted
      loss = lift * lift * pm::tables::kDamperRate[ki];
    }
  } else {
    releasedFor = 0;
  }
  if (loss != damperLoss) {
    str.setExtraLoss(pm::tables::kDamperVFraction * loss, pm::tables::kDamperHFraction * loss);
    damperLoss = loss;
  }
  // the bridge force (x the key's path gain and the output gain) into the board at the key's two
  // nodes, and the key's share of the board's mean-value band straight to the output
  synth.voicedBlock[i] = synth.block;    // its strings are this voice's: the free-string bank skips them
  synth.pedalDepth = ctx.pedal();
  synth.pedalBlock = synth.block;
  std::fill(buf, buf + out.frames, 0.f);
  for (int k = 0; k < out.frames; ++k) {  // the bridge's motion from the other strings, kDriveDelay samples ago
    const long t = synth.sampleTime + k - PianoModel::kDriveDelay;
    vext[k] = synth.vRing[i][t & (PianoModel::kRing - 1)] +
              float(cp.w0 * synth.freeStrings.bankVelocity(cp.n0, t) + cp.w1 * synth.freeStrings.bankVelocity(cp.n1, t));
  }
  // the force on the bridge (N), and the same with each partial as the ringing board passes it on
  const bool ringing = ctx.choice(synth.body) == 1;
  std::fill(raw, raw + out.frames, 0.f);
  str.process(raw, out.frames, 1.0, vext, ringing ? buf : nullptr);
  std::copy(raw, raw + out.frames, synth.keyRaw[i]);
  // the key's own path to the microphones (milestone 11): its shelf on the sound, not the force
  for (int k = 0; k < out.frames; ++k) {
    const double x = ringing ? buf[k] : raw[k];
    const double y = tb0 * x + tz1;
    tz1 = tb1 * x - ta1 * y + tz2;
    tz2 = tb2 * x - ta2 * y;
    buf[k] = float(y);
  }
  const float g = float(gain * T::kOutGain);
  const float sc = float(scatterShare(key)), dr = 1 - sc;   // the bass's sound through the scatter
  float* n0 = synth.node[cp.n0];
  float* n1 = synth.node[cp.n1];
  float* r0 = synth.rawF[cp.n0];
  float* r1 = synth.rawF[cp.n1];
  for (int k = 0; k < out.frames; ++k) {
    r0[k] += cp.w0 * raw[k];
    r1[k] += cp.w1 * raw[k];
    const float b = g * buf[k];
    n0[k] += cp.w0 * cp.ring * b;
    n1[k] += cp.w1 * cp.ring * b;
    out.left[k] += dr * cp.hi[0] * b;
    out.right[k] += dr * cp.hi[1] * b;
    synth.scL[k] += sc * cp.hi[0] * b;
    synth.scR[k] += sc * cp.hi[1] * b;
  }
  if (knocking) {
    const pm::Soundboard::Coupling& c = *kc;
    float* k0 = synth.node[c.n0];
    float* k1 = synth.node[c.n1];
    const bool bridge = c.n0 < pm::kBoardNodes - 2;   // the damper's landing (the keybed isn't the bridge)
    const float toRaw = float(1.0 / pm::tables::kOutGain);
    for (int k = 0; k < out.frames && knockAt < knockLen; ++k, ++knockAt) {
      if (knockAt < 0) continue;
      const double hs = std::sin(3.141592653589793 * (knockAt + 0.5) / knockLen);
      const float f = float(knockF0 * 1.2732395447351628 * hs * hs);   // the half-sine's impulse, without its corners
      if (bridge) { synth.rawF[c.n0][k] += c.w0 * f * toRaw; synth.rawF[c.n1][k] += c.w1 * f * toRaw; }
      // the knock is under the same key: the key's own path to the microphones (its shelf) too
      const double y = tb0 * f + kz1;
      kz1 = tb1 * f - ta1 * y + kz2;
      kz2 = tb2 * f - ta2 * y;
      k0[k] += c.w0 * c.ring * float(y);
      k1[k] += c.w1 * c.ring * float(y);
      out.left[k] += dr * c.hi[0] * float(y);
      out.right[k] += dr * c.hi[1] * float(y);
      synth.scL[k] += sc * c.hi[0] * float(y);
      synth.scR[k] += sc * c.hi[1] * float(y);
    }
    if (knockAt >= knockLen) knocking = false;
  }
}

SK_SYNTH(PianoModel)
