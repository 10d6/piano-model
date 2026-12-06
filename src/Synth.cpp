// Piano Model: a physically modelled piano on synthkit. docs/PLAN.md is the plan; docs/MODEL.md
// says what is modelled so far and how it was checked.
//
// Each key is 1-3 stiff, lossy strings in two polarisations, coupled through the bridge and struck
// by a felt hammer, with the tuning, inharmonicity, losses, bridge and hammer of the Iowa MIS
// Steinway B (src/PianoTables.h, made by tools/make_tables.py). The output is the bridge's vertical
// motion (as a force). Not yet: the measured dampers (milestone 3), soundboard and radiation (4),
// pedal resonance (5).
#include <synthkit/synth.h>

#include "PianoTables.h"
#include "model/PianoString.h"

using namespace sk;

namespace {

constexpr int kKeys = 88;
constexpr double kSpeedFF = 4.0;       // m/s: ff on the Iowa recordings (the hammer fit's convention)
constexpr double kVelFF = 110.0 / 127; // the key velocity that plays ff
constexpr double kTouchExp = 1.7;      // speed = 4 m/s (vel / ff)^1.7: pp (vel 30) 0.44, mf (64) 1.6 m/s
constexpr double kMinSpeed = 0.05;     // m/s
constexpr double kOutGain = 0.002;     // bridge force (N) to full scale: ff C4 peaks near -16 dBFS, 88 pedalled keys near -6
// Dampers, for now one broadband loss per key (KB §10.14, §11: grands 10-18 /s x (f0/100)^0.15),
// landing 10-30 ms after key-up; none above F#6. The measured per-key values come in milestone 3.
constexpr double kDamperA = 14.0, kDamperBeta = 0.15;
constexpr int kLastDamped = 90;        // F#6
constexpr double kSilentLevel = 2e-5;  // output level (full scale = 1) below which a voice is done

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
  bool active() const override { return str.hammerActive() || str.level() * kOutGain > kSilentLevel; }

  PianoModel& synth;
  pm::PianoString str;
  double sr = 48000;
  int key = 60;
  double vel = 0.5;
  bool pending = false;          // a strike to start at the next render
  double releasedFor = 0;        // seconds since key-up (and pedal up)
  double damperLoss = -1;        // the extra loss last set (1/s)
  float buf[kControlBlock] = {};
};

struct PianoModel : Synth {
  Param hardness, strikePoint, hammerMass, stretch, stiffness, unison, bridge;

  void defineParams(ParamBuilder& b) override {
    hardness = b.add("hammer.hardness").name("Hardness").range(25, 400).log().def(100).unit("%").group("Hammer");
    hammerMass = b.add("hammer.mass").name("Hammer mass").range(50, 200).log().def(100).unit("%").group("Hammer");
    strikePoint = b.add("hammer.strike").name("Strike point").range(4, 25).def(12).unit("%").group("Hammer");
    stretch = b.add("string.stretch").name("Stretch").range(0, 200).def(100).unit("%").group("Strings");
    stiffness = b.add("string.stiffness").name("Stiffness").range(0, 400).def(100).unit("%").group("Strings");
    unison = b.add("string.unison").name("Unison").range(0, 400).def(100).unit("%").group("Strings");
    bridge = b.add("bridge.coupling").name("Bridge").range(0, 400).def(100).unit("%").group("Strings");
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
    sp.x0 = 0.01 * ctx.get(synth.strikePoint);
    sp.Ms = T::kStringMass[i];
    sp.b1 = T::kB1[i];
    sp.b3 = T::kB3[i];
    sp.strings = T::kStrings[i];
    const double spread = T::kUnisonCents[i] * 0.01 * ctx.get(synth.unison);
    for (int j = 0; j < 3; ++j) sp.detune[j] = spread * T::kUnisonPattern[i][j];
    sp.hDetune = T::kHDetuneCents;
    sp.Gv = T::kBridgeG[i] * 0.01 * ctx.get(synth.bridge);
    sp.Gh = sp.Gv * T::kGhRatio;
    sp.Gvh = sp.Gv * T::kGvhRatio;
    sp.Xv = sp.Gv * T::kXRatio;
    str.setup(sp);
    pm::HammerParams h;
    h.mass = T::kHammerMass[i] * 0.01 * ctx.get(synth.hammerMass);
    h.p = T::kFeltP[i];
    h.a = T::kFeltA[i] * 0.01 * ctx.get(synth.hardness) * T::kHammerMass[i] / h.mass;  // same felt, heavier head
    h.tilt = T::kTilt;
    for (int j = 0; j < 3; ++j) h.uneven[j] = T::kUneven * T::kStrikePattern[i][j];
    const double v = std::max(kMinSpeed, kSpeedFF * std::pow(vel / kVelFF, kTouchExp));
    str.strike(h, v);
  }
  // dampers: after key-up (and with the pedal up), one added loss on every mode
  double loss = 0;
  if (ctx.released() && key <= kLastDamped) {
    const double delay = 0.030 - 0.020 * std::clamp((key - 21) / 69.0, 0.0, 1.0);   // 30 ms bass -> 10 ms
    releasedFor += out.frames / sr;
    if (releasedFor >= delay) {
      const double lift = 1.0 - ctx.pedal();                                     // half pedal: partly lifted
      loss = lift * lift * kDamperA * std::pow(ctx.pitchHz() / 100.0, kDamperBeta);
    }
  } else {
    releasedFor = 0;
  }
  if (loss != damperLoss) {
    str.setExtraLoss(loss);
    damperLoss = loss;
  }
  std::fill(buf, buf + out.frames, 0.f);
  str.process(buf, out.frames, kOutGain);
  for (int k = 0; k < out.frames; ++k) out.add(k, buf[k]);
}

SK_SYNTH(PianoModel)
