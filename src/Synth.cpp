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
#include "model/PianoString.h"
#include "model/Radiation.h"
#include "model/Soundboard.h"

using namespace sk;

namespace {

constexpr int kKeys = 88;
constexpr double kSpeedFF = 4.0;       // m/s: ff on the Iowa recordings (the hammer fit's convention)
constexpr double kVelFF = 110.0 / 127; // the key velocity that plays ff
constexpr double kTouchExp = 1.7;      // speed = 4 m/s (vel / ff)^1.7: pp (vel 30) 0.44, mf (64) 1.6 m/s
constexpr double kMinSpeed = 0.05;     // m/s
constexpr double kHammerKeyRatio = 5;  // the hammer moves ≈ 5x faster than the key (KB §3.3)
constexpr double kUndampedReturn = 0.02;  // s: an undamped key's return to its rail after key-up
constexpr double kDamperMass = 0.025;  // kg: a damper head, its wire and lead (grands: ≈ 20-30 g)
constexpr double kDamperSpeed = 0.31;  // m/s: it lands at a free fall's speed from 5 mm
constexpr double kKeyReturnSpeed = 0.15;  // m/s: an undamped key back against its rail
constexpr double kSilentLevel = 2e-5;  // output level (full scale = 1) below which a voice is done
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
};

struct PianoModel : Synth {
  Param hardness, strikePoint, hammerMass, keyNoise, stretch, stiffness, unison, bridge, body, roomMix, roomSpace, roomDecay;

  pm::Soundboard board;
  pm::Radiation radiation;
  dsp::Reverb reverb;
  float node[pm::kBoardNodes][kControlBlock] = {};   // the voices' forces at the bridge nodes (x kOutGain)
  float hiL[kControlBlock] = {}, hiR[kControlBlock] = {};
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
    body = b.add("board.body").name("Body").choices({"Smooth", "Resonant"}).def(0).group("Soundboard");
    roomMix = b.add("room.mix").name("Room").range(0, 100).def(0).unit("%").group("Room");
    roomSpace = b.add("room.space").name("Space").choices({"Room", "Chamber", "Hall", "Cathedral", "Plate"}).def(2).group("Room");
    roomDecay = b.add("room.decay").name("Decay").range(25, 400).log().def(100).unit("%").group("Room");
  }

  void prepare(const PrepareInfo& info) override {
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
  }

  // The voices have added their mean-value band into io and their forces into node[]: the board's
  // modes, the crossover, the radiation, then the room (or the multi's shared one).
  void processGlobal(GlobalContext& ctx, Buffer& io) override {
    const int n = std::min(io.frames, kControlBlock);
    board.setModal(ctx.choice(body) == 1);
    for (int i = 0; i < n; ++i) { hiL[i] = io.left[i]; hiR[i] = io.right[i]; io.left[i] = io.right[i] = 0; }
    const float* nodes[pm::kBoardNodes];
    for (int s = 0; s < pm::kBoardNodes; ++s) nodes[s] = node[s];
    board.process(nodes, io.left, io.right, hiL, hiR, n);
    for (auto& b : node) std::fill(b, b + n, 0.f);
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
    sp.gRatio = gRatio;
    str.setup(sp);
    gain = std::pow(10.0, T::kPathGainDb[i] / 20);
    pm::HammerParams h;
    h.mass = T::kHammerMass[i] * 0.01 * ctx.get(synth.hammerMass);
    h.p = T::kFeltP[i];
    h.a = T::kFeltA[i] * 0.01 * ctx.get(synth.hardness) * T::kHammerMass[i] / h.mass;  // same felt, heavier head
    h.tilt = T::kTilt;
    h.feltMass = T::kFeltLayerMass;
    h.feltHz = T::kFeltLayerHz[i];
    for (int j = 0; j < 3; ++j) h.uneven[j] = T::kUneven * T::kStrikePattern[i][j];
    const double v = std::max(kMinSpeed, kSpeedFF * std::pow(vel / kVelFF, kTouchExp));
    str.strike(h, v);
    kb = synth.board.keybed(key);
    // the key's speed at the bottom: the hammer's / 5 at ff, less in proportion at softer touches,
    // where the key is eased down rather than struck (KB §3.3); the exponent is fitted
    const double keySpeed = v / kHammerKeyRatio * std::pow(v / kSpeedFF, T::kKnockExp - 1);
    knock(kb, T::kKnockMass * keySpeed, T::kKnockTau, 0.01 * ctx.get(synth.keyNoise));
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
  std::fill(buf, buf + out.frames, 0.f);
  str.process(buf, out.frames, gain * T::kOutGain);
  float* n0 = synth.node[cp.n0];
  float* n1 = synth.node[cp.n1];
  for (int k = 0; k < out.frames; ++k) {
    n0[k] += cp.w0 * buf[k];
    n1[k] += cp.w1 * buf[k];
    out.left[k] += cp.hi[0] * buf[k];
    out.right[k] += cp.hi[1] * buf[k];
  }
  if (knocking) {
    const pm::Soundboard::Coupling& c = *kc;
    float* k0 = synth.node[c.n0];
    float* k1 = synth.node[c.n1];
    for (int k = 0; k < out.frames && knockAt < knockLen; ++k, ++knockAt) {
      if (knockAt < 0) continue;
      const float f = float(knockF0 * std::sin(3.141592653589793 * (knockAt + 0.5) / knockLen));
      k0[k] += c.w0 * f;
      k1[k] += c.w1 * f;
      out.left[k] += c.hi[0] * f;
      out.right[k] += c.hi[1] * f;
    }
    if (knockAt >= knockLen) knocking = false;
  }
}

SK_SYNTH(PianoModel)
