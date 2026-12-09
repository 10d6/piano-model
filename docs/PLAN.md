# Piano Model: plan

*Written 5 December 2026, before any code. This plan is the reference for the work; when a
milestone changes what comes after it, update this file in the same PR.*

Piano Model is a **physically modelled** piano on synthkit: strings, hammer, bridge, dampers and
soundboard simulated from their physics, with every parameter taken from measurements of real
pianos in [10d6/instrument-research](https://github.com/10d6/instrument-research) (the
"research repo" below; KB = its `docs/piano/piano_physical_modeling_kb.md`).

## 1. Decisions

| Question | Decision |
|---|---|
| Name and identity | **Piano Model**, id `piano-model`, plugin code `Pnmd`, vendor `Tend` (permanent) |
| How strict is "physically modelled"? | **Strict.** No recorded audio in the signal path: no samples, no recorded strike or soundboard response, no noise shaped from recordings. Recordings are used only to **fit parameters** and to **score** the result. Everything audible comes from a physical model. If the evaluation finds a weakness physics can't close, revisit this with the owner, never quietly. |
| Reference piano | The **Iowa MIS Steinway B** (KB §10.1–10.8): the only open set with all 88 keys at three dynamics recorded at fixed gain, which is what pins the hammer (KB §10.12). The **VCSL** pianos (CC0) are second targets and the source for what Iowa lacks (dampers, release, pedal). Iowa has no formal licence ("may be used for any projects, without restrictions"); get written confirmation before any commercial release (KB §1). |
| Kit changes | When the synth needs something synthkit lacks, it goes to synthkit as its own PR, and this repo moves its submodule in a following PR. (WebAssembly SIMD for the browser build is being handled in a separate conversation.) |
| Performance | **The plugin is what counts.** The browser is a demo: for quick development and for players to preview sounds before installing the plugin. Performance is always worth improving, but no decision about the model, its tools or its accuracy is made to suit the browser's speed. Speed targets are set and measured natively (§6); browser speed is reported, not a gate. **No rewriting code to chase a benchmark:** write the model the clearest way, and change code for speed only when the native target needs it; free wins (a compiler flag) are fine. |
| Relation to 10d6/piano | A separate instrument. 10d6/piano is a measured sine bank of the Salamander Grand; this repo is physics. Its tools and findings (one voice per key, restrike handover, sympathetic bank, culling, `tools/measure/perceptual.py`, `docs/TESTING.md`) are reused freely; its data (Salamander, CC BY) is not shipped here. |

## 2. Architecture

```
key velocity ─► hammer speed ─► hammer: mass on felt F = K δ^p, oversampled during contact
                                   │ force at the strike point x0 ≈ 0.12 L
                                   ▼
        unison: 1–3 strings × 2 polarisations, stiff and lossy (modal), coupled at the bridge
        └── per partial: coupled modes solved at note start (eigenproblem, below)
                                   │ force on the bridge
   dampers (+σ_d per mode)         ▼
   sustain / sostenuto / una corda ── free strings (sympathetic), driven through the bridge
                                   │
                         soundboard (modal < ~1 kHz, statistical above)
                                   │
                         radiation / microphone filter per register ─► stereo ─► kit reverb
```

### 2.1 Strings: coupled modes [KB §2, §4.3, §5.1, §8]
- Each string is a set of transverse modes at f_n = n f0 √(1 + B n²), with B per key (KB §10.3)
  and f0 from the tuning (stretch curve, KB §2.3). Each mode has two polarisations: vertical
  (couples strongly to the bridge) and horizontal (weakly).
- **The unison's strings and polarisations are coupled through the bridge admittance Y_b.** For
  each partial n this is a small linear system (at most 3 strings × 2 polarisations = 6
  components): free decay σ_string(f) from the string's own loss, plus a bridge term that drains
  the strings' summed motion. The two-stage decay (in-phase motion loads the bridge and decays
  fast; the antisymmetric motion lasts) and the beating then come **from the physics**
  (Weinreich), not from fitted envelopes. *Done in milestone 2* — integrated directly every sample
  rather than eigen-solved at note start (same cost, no eigensolver, well-behaved near the
  exceptional points, and parameters can change mid-note); with a reactive part X (exact, unitary)
  as well as the conductances; the strings tuned so their summed motion lands on the measured f_n.
- String loss: σ(f) = b1 + b3 (2πf)², the string's own being the **aftersound's**, and the bridge
  supplying the rest of the prompt (KB §4.3, §11). *Done*, per key from the recordings: the bridge
  conductance comes out 0.4–6 × 10⁻⁴ s/kg, inside the KB's estimate, with nothing fitted.
- Unison detuning: the KB suggested ≈ 0.5–2 cents (§10.6). *Fitted in milestone 2* to the two-stage
  decay: **0.2 cents**, the unisons locked by the bridge, most beating from the two polarisations
  (0.6 cents apart), the aftersound started by a 5 % uneven blow as well as by mistuning. Seeded
  per-key patterns (in the tables), so renders repeat. MODEL.md has the fit and how it got there.

### 2.2 Hammer [KB §3, §10.12]
- A lumped mass on a power-law felt, F = K δ^p (p ≈ 2.25), meeting the string at x0. While in
  contact (≈ 0.8–4 ms) the hammer and the string's modes are integrated together, **oversampled**
  (the fitting tool uses 192 kHz with the modes' exact rotation; reuse its scheme, and keep it
  energy-consistent). Once the hammer leaves, the modes run free.
- Mass per register ≈ 11–12 g (bass) to 3.5–6 g (top) (KB §3.2). *Done in milestone 1:* p, the
  felt's stiffness and the hammer/string mass ratio as smooth curves along the keyboard, fitted to
  all of Iowa's keys at once (`tools/fit_hammer.py`; MODEL.md has the results), since the per-key
  fits trade stiffness against mass and scatter tenfold.
- Velocity → hammer speed: ≈ 1–6 m/s, with ff ≈ 9× pp and ≈ 2.8× mf (KB §10.12), so pp → ff spans
  22–31 dB and partial n brightens ≈ 10 log2(n) dB (KB §10.5). *Done:* 4 m/s × (velocity / 110)^1.7.
- A key struck while its string rings strikes the **ringing** string: the same contact solve with
  the modes' current state (what commuted or sample-based pianos can't do).
- Una corda: the hammer meets only some of the unison's strings; the coupled-mode solve already
  carries energy to the unstruck one (KB §5.2).
- Milestone 5: Stulov hysteresis (the felt's own loss), fitted to the absolute spectra the path
  (§2.5) now makes measurable; the strike point per key (measured at milestone 4). Later: the shank
  mode near 260 Hz (KB §3.1–3.2). *Done in milestone 4:* the key's knock at the keybed (KB §3.3) as an
  impact into the board, not recorded.

### 2.3 Dampers and pedals [KB §5.3, §10.11, §10.13–10.15]
- **Dampers**: after the damper's delay (grands 10–40 ms after key-up), add one rate σ_d to every
  mode of the key, with no change of frequency: σ_d ≈ A (f0 / 100 Hz)^β, A ≈ 10–18 /s, β ≈ 0.15
  (KB §10.14, which rejects a point contact on both branches). Return to the residual (≈ 20–30
  dB/s) once a partial is 20–50 dB down. No dampers above ≈ F♯6. *Done in milestone 3* with the VCSL
  Steinway B's measured fall per key (its rate law above E5) and landing; the fast fall matches. The
  residual doesn't come out of the strings (MODEL.md): not faked with a level-triggered rate switch
  (not physics). Looked for in the board at milestone 4: not there (its modes ring out far faster);
  the free strings and duplex segments are next (milestone 6).
- **Half pedal**: σ_d scaled by the pedal depth (`ctx.pedal()`), a physical half-pedal that
  10d6/piano doesn't have.
- **Sustain**: free strings (keys whose dampers are up and that aren't sounding) are driven by
  the **bridge**: the force all sounding strings put on it, through Y_b, at each free string's own
  modes. The target is KB §10.11: with the pedal down the aftersound lasts ×1.1 (bass) to ×2
  (treble), and nearly every partial decays in two stages. Start one-way (bridge drives free
  strings), then two-way if it stays stable and cheap.
- **Sostenuto** and pedal depth come from the kit (`ctx.sostenuto()`, `ctx.pedal()`, API.md §4).
- **Pedal sound**: the damper rail's knock modelled as an impact into the bridge (63–125 Hz, levels
  of KB §10.15), so the sympathetic ringing it sets off comes from the strings. Target: that
  ringing fades at 10–25 dB/s.
- **Key and damper noise** on release: an impact through the key frame and bridge, shaped to KB
  §10.13 (a 125–500 Hz thump, −20 dB at 1 kHz, −40 above 2 kHz).

### 2.4 Bass nonlinearity [KB §2.5, §10.7]
- Phantom partials from the string's stretching (Bank & Sujbert's one-way transverse →
  longitudinal coupling: components at f_m ± f_n driven by amplitude squared), below ≈ 220 Hz.
  Target: ≈ 3 resolvable phantoms at pp, 7.5 at mf, 15 at ff on the lowest keys.
- The first longitudinal mode at ≈ 12.7–20× f0, ≈ 20 dB below its neighbours.
- *Milestone 7, first part*: the stretching is in (MODEL.md, *Phantom partials*); EA from the
  longitudinal mode at 15 f0, the bridge's share fitted by `tools/check_phantoms.py`. The
  longitudinal mode as a resonance of its own is next.

### 2.5 Soundboard, radiation and space [KB §4, §6] — *done in milestone 4*
- No open grand-soundboard admittance or radiation data exists (KB §4.1, §6), so the board is
  **generated from published statistics**: a modal plate below ≈ 1.1 kHz (0.037 modes/Hz, lowest mode
  62 Hz, mean mobility 1.6 × 10⁻³ s/kg as Ege's) and Skudrzyk's mean value above. Measured against
  the recordings, the generated modes cost more than they add: a generated board can't put its peaks
  where the real one has them. So the default is the **smooth** board (its mean value at every
  frequency) and the **resonant** one is an option (the Body parameter). MODEL.md has the numbers.
- The **radiation/microphone filter** is the one stage fitted directly to the recordings, through
  the synth (`tools/measure_path.py`, `tools/fit_path.py`): a 97 Hz high-pass (24 dB/octave), a −1 dB
  shelf above 3.1 kHz, and a smooth gain per key (±3 dB) matched to each key's whole partial power.
- **The path showed the source's errors** (MODEL.md): sorted by partial number, the treble's partials
  2–8 are 6–22 dB too strong at the hammer, and the strike point moves toward the string's end above
  C4. Both are milestone 5's.
- Stereo: two microphones like the Iowa pair (one over the bass strings, one over the treble). Room:
  synthkit's `dsp::Reverb` (API.md §8b), off by default: the dry, close-miked piano the recordings are.

### 2.6 Voices and the engine (synthkit)
- `features.voices` ≈ 128 slots, `voiceModes: ["poly"]`, `standardEnvelopes: 0` (the strings
  decay by their own physics, so no amp envelope), one voice per key via `allocateVoice`
  (API.md §4: a slot in use restarts with `StartInfo::sounding`, which is the restrike).
- `active()` returns false when a key's total level falls below ≈ −90 dBFS.
- The soundboard, the free strings and the reverb run in `processGlobal`; voices report what
  they're sounding to it each block (as 10d6/piano does).
- Piano types (Steinway B grand, Kawai grand, Knight upright) are table sets chosen by a
  parameter: B curve, stretch, unison breaks, damper rates and delays (KB §9, §10.10).

## 3. Data: from the research repo to the synth

- A generator, `tools/make_tables.py` (Python with numpy), reads the research repo's CSVs and
  writes **`src/PianoTables.h`**, which is checked in, with the research repo's commit hash and
  the source files in its header comment. The audio is never copied here. Run it again when the
  research repo's measurements change.
- What it takes, per key and piano type: f0 and stretch, B (fitted to partials 2–16, smoothed
  along the keyboard where a key is missing or noisy; KB §2.2, §10.3), the loss filter b1/b3 for
  prompt and aftersound, the hammer's p and contact times (`*_hammer.csv`), the damper's σ_d,
  delay and residual (`*_damper*.csv`, `dampers.md`), levels and brightening at each dynamic.
- Values that aren't measured (hammer mass, strike point, unison breaks, Z0) come from the KB's
  literature values (§2.1, §3.2), marked as such in the table.
- Licence: the derived data is CC0 except where the KB says otherwise; nothing CC BY-NC is used
  (KB §1 tiers). Credit the research repo and the Iowa MIS and VCSL in the README.

## 4. How it's judged

- **Physics tests** (`tests/` scenarios plus a small C++ test executable): partial frequencies
  against f_n = n f0 √(1 + B n²); the hammer's contact times and pp → ff change of tone against
  KB §10.12; energy in the hammer solve; two-stage decay (prompt drop 15–18 dB, knee 0.5–1.7 s,
  aftersound 3–9 dB/s, KB §10.4); beats 0.2–0.7 Hz (§10.6); damper falls (§10.13); the pedal's
  aftersound ratios (§10.11).
- **Against the recordings**: render each Iowa key at pp, mf and ff the way it was recorded (dry,
  aligned to the attack) and score it with the ear-model distance (10d6/piano's
  `tools/measure/perceptual.py`, validated against the owner's ears; research repo
  `docs/evaluation/`), with per-band signed breakdowns and per-partial level/decay comparisons.
  Keep the previous build and run the same measurements on both; keep a change only if the
  aggregate improves, and report anything that got worse.
- **The yardstick**: how far the **VCSL Steinway B is from the Iowa Steinway B** (two instruments of
  the same model, KB §10.10), and the distance between adjacent dynamics. "As close to Iowa as
  another Steinway B is" is the goal.
- **The owner's ears** through each PR's preview, with listening rounds at milestones.
- **synthkit's checks** on every PR: `--check`, `tools/stress.py` (balanced and overlap, keys below
  the undamped treble), and native speed on the worst case (browser speed reported too, not a gate).

## 5. Milestones

Each is a PR (or a few) with a browser preview (a demo of the sound; the plugin builds come with every PR too); each ends with its tests passing and the
measurements in its PR description.

| # | Milestone | Done when |
|---|---|---|
| 0 | **Scaffold and plan** — *done* (PR #1) | Template builds and passes `--check`; plan agreed |
| 1 | **One string, physically right** — *done*: modal stiff lossy string, hammer with oversampled contact, velocity → speed, one polarisation, one string. Pulled forward from 3: `tools/make_tables.py` for all 88 keys, an interim damper. Added: **one smooth hammer for the keyboard** (`tools/fit_hammer.py`), because the per-key fits are too scattered to play (MODEL.md) | Done: the strike matches hammer_fit.py to 5 × 10⁻⁷ dB; energy 10⁻¹⁰; contact times within ×1.6 of KB §10.12 per register; the pp → ff change of tone 3.6 dB RMS from Iowa as played, better than a free level per dynamic on 42 of 49 keys |
| 2 | **Unisons and the bridge** — *done*: two polarisations, 1–3 strings coupled through the bridge (G, X, cross term), integrated directly; string and bridge losses split per key from the recordings (the KB's next step 4: worth reporting back to the research repo); unison spread, polarisations, an uneven, slightly tilted blow fitted to Iowa's two-stage decay (`tools/fit_unison.py`), checked through the synth with the research repo's own `piano_partials.py` (`tools/check_decay.py`); culling below −114 dBFS | Done: middle and treble prompt, knee and aftersound within ≈ 1–5 dB and dB/s of Iowa's, beats 0.46–0.51 Hz against 0.44–0.64; the bass still loses energy too quickly (MODEL.md); the pedalled glissando ≈ 2× natively |
| 3 | **The whole keyboard, measured** — *done*: the measured dampers (rate and landing per key from the VCSL Steinway B's releases); the bass's too-quick decay (the polarisations split by the bridge's horizontal reactance, the measured bridge scaled per register, every partial to n = 40 scored); the perceptual score against Iowa on every key (`tools/score.py`, 10d6/piano's ear model) | Done: the bass's partials' first 20 dB and aftersound within ≈ 0.5 dB/s of Iowa's; the damper's fall within ≈ 10 % through E5; the score's baseline (MODEL.md). Not done: the damper's residual (no physical carrier in the strings; milestones 4–5); key/damper noise (needs the soundboard: milestone 4) |
| 4 | **Soundboard, radiation, space** — *done*: a generated board (smooth by default, resonant as an option: the generated modes cost more in the score than they add, MODEL.md), the path from strings to microphones measured through the synth (`tools/measure_path.py`) and fitted (`tools/fit_path.py`: a 97 Hz high-pass, a −1 dB treble shelf, a gain per key), two microphones, the kit's room, the keys' knocks (the strike's fitted to Iowa's treble, the damper's landing from physics). The path showed what's left is at the source: the strike point moves to ≈ 0.105 / 0.09 in the treble (measured, not yet applied) and the treble hammer is 6–22 dB too bright | Done: the balance across the keyboard within ≈ 1 dB to B6 (was −2.3 to +1.0), the top octave −10.5 → −5.1 dB (better on 32 of 36 cases); overall 48.3 → 47.6 % as played, 46.4 → 45.8 % level-matched. Not met: better in every register (timbre and decay barely moved), the top octave within 3 dB; the damper's residual not in the board (milestone 6) |
| 5 | **The source, absolutely** — *first and second parts done*: (2) the hammer's felt layer, a mass on its underfelt, fitted to the absolute envelope with the change of tone (the middle's tinny attack gone; the score 49.3 → 48.2 % level-matched); (1) the sustain (the unison's spread of inharmonicity, the strings feeling the board's Re Y per partial, the bridge's conductance falling above 1.1 kHz; decays targeted by partial number), the hammer's absolute spectrum measured (`fit_hammer.py --absolute`), the strike points (measured). Left: the treble's brightness from C6 (partials 2–4 10–14 dB strong; MODEL.md); the middle's partials 2–3 still decay ≈ 3× fast | The path by partial number flat within ≈ 3 dB in every register; check_tone no worse; `score.py --compare` against milestone 4 better in C5–C8, the top octave's level within ≈ 3 dB. First part: the sustain's energy back (mid band −22 → −3 % in the middle) but the score 45.8 → 49.3 % level-matched: for the owner's ears |
| 6 | **Pedals** — *first part done*: every key's free strings in a bank driven by the bridge (all partials to 5 kHz, each unison's strings apart as the struck ones), the struck strings driven back by the bridge (two-way, a 32-sample delay turned out per partial), the half pedal, una corda, the pedal's knock (KB §10.15: its ringing fades at 14.9 dB/s, unfitted). Left: the middle's and treble's aftersound doesn't lengthen with the pedal as VCSL's does (1.07 / 0.91 against 1.41 / 1.62) and the bass's does where VCSL's doesn't (1.44 against 0.99); the damper's residual (the duplex segments next); sostenuto is the kit's and untested by ear | `tools/check_pedal.py` against VCSL's pedal sets; KB §10.15 ringing decay; the damper's residual |
| 7 | **Bass and variants** — *first part done*: phantom partials from the string's stretching (below C5, every string and polarisation, the bridge's share fitted to Iowa: mf and ff within 2 dB). Left: the longitudinal mode's resonance (the fitted share of 1.7 suggests it), Iowa's pp phantoms (as strong as ff's, which a square law can't give), Kawai grand and Knight upright tables, tuning presets | Phantom counts per KB §10.7; upright inharmonicity per KB §10.10 |
| 8 | **The sustain, and judging it** — *first part done*: the bridge trimmed key by key through the synth against Iowa's decays (`tools/check_decay.py --write`), the bass left as it was, the conductance's slope above 1.1 kHz refitted, the path and knock refitted. Next: the treble's brightness (partials 2–4 10–14 dB strong, more exposed now), the unison's upper-partial beating, then the score itself (below) | The sustain's mid band within ≈ 5 % of Iowa's at ff in every register (bass −11 %: left, see MODEL.md); the owner hears a fuller sustain |
| 9 | **The attack** — *first part done* (the owner: buzzy from E3 down, little change of tone with velocity, soft velocities silent): the smooth board takes the generated plate's phase (attack roughness 4.1× Iowa's → 1.0×, `tools/check_roughness.py`); below pp the hammer's speed falls log-linearly to 0.25 m/s, not to zero. Found and next: **the bass's longitudinal modes** (KB §2.5; Bank & Sujbert): Iowa's attack gains 25–29 dB of share at 1–4 kHz from pp to ff in the bass, the synth's 7–12, while the partials' own change matches to n = 24; the stretching (milestone 7) rings them at k·f_L for tens of ms, as the square of the blow. Then A2–B2's spectral balance (partials 4–7 strong, the fundamental weak) | Attack roughness within ≈ 1.5× Iowa's E1–E4; the attack's pp → ff change at 1–4 kHz within ≈ 5 dB of Iowa's in every register; velocity 1 audible |
| 10 | **The bass's longitudinal modes** — *done*: the stretching drives each string's longitudinal modes (Bank & Sujbert's projection, k·f_L, f_L = 15 f0), only their departure from the quasi-static stretching added; the shared bridge share 1.7 → 0.45 (phantoms within ≈ 1.5 dB at mf and ff, pp 5 dB closer); Q not pinned (40). They don't close the attack's pp → ff brightening (bass ≈ 4 dB short at 1–4 kHz, F3–E4's 1–2 kHz 8 dB); found the key's knock lifting the tenor's low band at ff | Phantoms per KB §10.7 at a physical share; the ring at f_L (physics checks) |
| 11 | **The treble's brightness** — *done*: the key's own path to the microphones (a high shelf per key, 0 below A3 to −6.4 dB at C8; its knocks through it too); then, **by the owner's decision, a fitted voicing** of the hammer's excitation (partial n × 10^(v log2 n / 20), v 0 below A3 to −5 dB/octave at A6, 0 at C8: a fit, not physics, MODEL.md): the treble's attack at ff, 2–8 kHz, from +8 to +12 dB over Iowa's to +2 to +7; score better on 170 of 249 (median 52.7 → 50.5 %), C7 up worse. Tried, not kept: the measured strike points with the hammer refitted; a tilt along the whole keyboard; the knock refitted after it. Left: C5–B5's partial 2 (+7 dB at 1–2 kHz) | The treble's attack at 2–8 kHz within ≈ 5 dB of Iowa's; the owner hears the treble right |
| 12 | **The score, and a listening test** — *first test done* (`tools/listen/make_cross_test.py`, 16 trials, seed 1, the owner; ratings and distances in `tools/data/listen/`): the hidden recording found in every trial, the anchor 44. **10d6/piano 98.8 against its recordings' 99.8** (not told apart on 8 notes); **piano-model main 66.5, its milestone-7 build 77.4**: the owner preferred milestone 7 on G4 pp (83 / 51), C4 ff (84 / 58) and G#6 pp (70 / 23), main on A7 mf (45 / 28), level on the other four. The distance: rank correlation −0.64 over piano-model's builds, 3 of the 4 pairs rated differently ordered right (not G#6 pp); over 10d6/piano it can't order (all ≈ 99, distances 4–42 %). Next: find what since milestone 7 lost G4 pp, C4 ff and G#6 pp (C4 ff's sustain is 20 % loud in the mid band, milestone 7's 10 %; G#6 pp's early mid band −55 %, milestone 7's −37 %); then the score's terms by what the ratings show | Each term's agreement with the owner's ratings reported; how close each synth sounds to its recordings, by ear |
| 13 | **Release**: tuning pass, listening rounds, presets, docs (`docs/MODEL.md`, `docs/TESTING.md`), **v0.1.0** plugin release; Iowa's licence settled for it (§1) | Owner signs off; scores against the yardstick reported |
| later | Extended techniques: harmonics, silent keys, preparations (research repo `piano_extended_techniques.md` has the point-contact model and Werner's prepared grand); creative controls (stiffness, felt, bridge, string material beyond a real piano) | — |

## 6. Speed budget

The plugin's speed is the target; the browser is a demo and preview, and its speed is reported but
never decides how the model is built (§1).

- **Measured at milestone 10** (the longitudinal modes; a different, slower machine, best of
  three, main against the branch, two sessions): the demo 0–7 % slower, the pedalled glissando
  5–12 % (1.6–1.8× → 1.45–1.65×). On this machine main was already under the 2× glissando target
  (other machines measured 2–2.5×); to watch.
- **Measured at milestone 9** (the smooth board's all-pass phase, on the shared output): the demo
  8.5× → 8×, the glissando 2×.
- **Measured at milestone 7** (the stretching): ≈ 5 % on the demo (9.0× → 8.5× on that session's
  machine, where the milestone-6 build measured 9×); the glissando 2×.
- **Measured at milestone 6**: 2.5× on the pedalled glissando, 10× on the demo, 12.5× on one note let go
  into the pedal (the free strings' worst case, stepped at a quarter rate, the bridge solved implicitly;
  at the full rate 6.2×). Browser demo 1.5× (1.0× at the full rate).
- **Measured at milestone 4**: the board, smooth or resonant, the radiation, the knocks and the
  room cost a few per cent: 3.2–3.4× on the pedalled glissando, 27× on the demo, ≈ 20× over the
  checks.
- **After the layout PR** (stacked on milestone 3): the modes are laid out by component across
  partials, so the compiler vectorises the loop over partials, and the loop stops at the highest
  partial still sounding. Renders are bit-identical. On one machine in one session, the pedalled
  glissando went from 1.7× to **2.9–3.5×** and the demo from 14× to 28×; 22× over the checks: **at
  the target with margin**, so single precision isn't needed. Milestone 4 (soundboard) starts here.
- **Measured at milestone 3**: 1.3–1.4× on the pedalled glissando, below the target; 11× on the
  demo. The bass rang as long as the recordings', so more partials were alive at once.
- **Measured at milestone 2** (1–3 strings × 2 polarisations per partial, the bridge between them),
  one core, native: ≈ 15× over the checks, 18× on the demo, **≈ 2× (1.9–2.0) on the pedalled
  glissando**: at the target, with no margin. Kept there by culling partials below ≈ −114 dBFS and
  making the string count a compile-time constant in the inner loop (neither audible). ≈ 80 % of
  the time is the free-running modes. Next levers if a later milestone needs them: lay the modes
  out by component across partials so the compiler vectorises the loop over partials, or single
  precision for the free modes.
- **Measured at milestone 1** (one string per key, ≤ 180 modes in the bass, double precision), one
  core, native: ≈ 45× realtime over the checks, 330× on a chord, **4–6× on a pedalled glissando over
  all 88 keys** (`tests/glissando-pedal.json`, the worst case; it varies from run to run). The
  browser (Chromium, 6 Dec 2026): 3.7× on the glissando, 27–30× on `tests/demo.json`. (A first
  browser measurement of 0.9× on 5 Dec didn't repeat.) Milestone 2 multiplies the components by up
  to six.
- **WebAssembly SIMD** (synthkit's opt-in `SYNTHKIT_WASM_SIMD`, API.md §11): **on** since milestone
  1. One CMake line, no code written for it, the same sound bit for bit, and the browser ≈ 1.5×
  faster (glissando 3.7× → 5.0–5.5×, demo 27–30× → 43×). It asks for simd128 in the browser and in
  the plugin window's web view (macOS: WebKit 16.4+), which the owner is fine with.
- **Target** (native, one core, the render tool's figure): the pedalled glissando ≥ 2× realtime with
  the full model, ordinary playing (`tests/demo.json`) ≥ 10×.
- Levers when the target needs them, cheapest first: drop modes the hammer barely excited (most of
  the bass's modes above a few kHz are 60–90 dB down after the strike) and modes that have decayed
  below a floor; fewer components for high partials (their beating is inaudible: 2 instead of 6
  above a few kHz); single precision for the free modes (keep double for the strike), in lanes of 4
  so the compiler vectorises them; run the free-string bank at half rate (as 10d6/piano does).
  Each must leave the renders unchanged to the ear and the scores within noise, and is done only
  when the native target needs it (no rewriting for a benchmark, §1).

## 7. Risks and open questions

- **The score is the wrong shape for a modelled piano** (instrument-research `docs/evaluation/`,
  §1.2, §8.1, §8.5): it compares the sustain frame by frame, which suits a synth fitted to the
  recording, not a model whose beats fall at other times; it counts added and missing sound alike
  (the owner's complaints have been added sound); its yardstick (the recording one dynamic away)
  is loose. The guide recommends the attack frame by frame, decays as rates (check_decay.py), and
  a blind listening test with the owner to check which terms agree. Milestone 8 met it: a change
  that fixed the sustain's measured shortfall scored level. To do after the treble: weight added
  sound, score decays as rates, and run a short listening test (10d6/piano's page).
- **Fitted, not physics (milestone 11, the owner's decision)**: the hammer's voicing per register
  (`tools/fit_voicing.py`, MODEL.md). The first place the tone is set by a correction; keep it the
  only one unless the owner decides another, and keep looking for the physics it stands in for.
- **Hybrids** (instrument-research `docs/methods/`, G1): the methods guide models physically what
  the player touches and measures the linear rest (the board's response, the recording chain, the
  attack's noise), as string-model and commercial physical pianos do. This project's strict-physics
  decision rules that out. No gap so far has needed it; if one does, raise it with the owner.

- **The damper's residual** (KB §10.13: 20–33 dB down, then 20–30 dB/s) has no carrier in the strings
  alone. If the soundboard and the free strings don't supply it either, that is a weakness to raise
  with the owner rather than paper over with a level-triggered rate change.
- **The soundboard is generated, not measured.** Milestone 4 measured what that costs: its modes
  can't fall where the real board's do, and the score prefers the smooth (mean-value) board, which is
  the default. The treble's shortfall turned out to be at the hammer, not the board (MODEL.md), so
  strictness isn't what limits the treble yet. If, with the source right (milestone 5), the treble
  still lacks the body's ring that 10d6/piano found keeps high notes from sounding like bells, the
  resonant board and then the strictness decision are the places to look, with the owner.
- **The hammer's absolute stiffness and mass** trade against each other in the fits (KB §10.12);
  only their ratio and p are pinned. Literature masses are used until a measured set exists.
- **Grand bridge admittance** has no open data; milestone 2 fits its real part per register from
  the decays, and §2.5 supplies its frequency shape.
- **Cost of the coupled solve at note start** for very fast repeats and glissandi: if it's too much
  for one block, spread a key's solve over its first blocks (low partials first) or precompute the
  untuned parts in `prepare`.
- **Iowa's licence** for a commercial release (§1).
