# How the piano is modelled

What is in the synth today, where every number comes from, and how it was checked. The plan for
what comes next is [`PLAN.md`](PLAN.md). "KB" is instrument-research's
[`docs/piano/piano_physical_modeling_kb.md`](https://github.com/10d6/instrument-research/blob/main/docs/piano/piano_physical_modeling_kb.md);
"Iowa" is the University of Iowa MIS Steinway B it measures (KB §10).

*Milestone 6, first part (December 2026): the pedals (below, "Pedals and the free strings"). Milestone 5, second part: a felt layer on the hammer's core (below, "The hammer's felt layer"). First part: the strings' decay against the board (below, "Milestone 5: the sustain"). Milestone 4: each key's 1–3 strings in two polarisations, coupled through the bridge, struck by a felt hammer and stopped by its measured damper; the bridge's force through a soundboard and a fitted radiation to two microphones, the keys' knocks, a room; scored against every Iowa key.*

## Signal path

```
key velocity ─► hammer speed ─► mass on a power-law felt ─► 1–3 strings × 2 polarisations (modes)
       │                          (oversampled while near     │   ▲
       │                           the strings; uneven,        ▼   │ bridge admittance G + iX:
       │                           slightly tilted blow)     bridge ┘ drains the strings' summed motion
       │                                          dampers: + one loss on every mode after key-up
       │                                                       │ force at the key's place on its bridge
       ▼                                                       ▼
 key's knock (keybed) ── key-up: damper lands (bridge) ─► soundboard: smooth (mean value) or resonant
                                                         (generated modes) ─► two microphones
                                                               │
                                              radiation (fitted high-pass and shelf) ─► room ─► out
```

The strings' stretching adds a force at 2 f_n below C5 (phantom partials, milestone 7). Not yet: the
damper's residual, the longitudinal mode's own resonance, the treble hammer's absolute brightness (below: *The board's path, and what it showed*).

## The strings (`src/model/PianoString.h`)

Each key has 1 (A0–F1), 2 (F♯1–E2) or 3 strings (F2 up), each a stiff, lossy string as its
transverse modes, f_n = n f0 √(1 + B n²), every mode up to 16 kHz (and below 0.45 × the sample
rate), in two polarisations: vertical (toward the soundboard) and horizontal. Each component decays
by itself at the strings' own loss σ_n = b1 + b3 (2π f_n)² and is one exact damped rotation per
sample. Partials whose every component has fallen below ≈ −114 dBFS at the output stop being
computed.

### The bridge

Each mode pushes on the bridge with F = κ_n q (κ_n = T nπ/L), and the bridge moves with velocity
Y F, Y its admittance; the moving bridge drives every string's mode n in turn. For a weak coupling,
with z = q − i q'/ω (so q = Re z), each partial's components obey

  dz_jp/dt = (iω_jp − σ) z_jp − c_n Σ_k Σ_q Y_pq z_kq,   c_n = 4 f0² m_s / (1 + B n²)

so the bridge drains the strings' **summed** motion: N strings in step decay at σ + N c G
(Weinreich's prompt sound), any motion whose sum is zero isn't drained (the aftersound), and anything
that makes the strings differ (their tuning, an uneven blow, the other polarisation) moves energy
from one to the other. One string on a bridge decays at c G = 2 f0 Z0 G, KB §4.3's
σ = 2 f0 Z0 Re(Y_b). Y has a conductance G_v (vertical), G_h (horizontal), a cross term G_vh (which
hands the vertical motion to the horizontal), and reactances X_v and X_h (spring-like X > 0 lowers
the summed motion's frequency by N c X, pulling the unison together). The two polarisations are split
by N c (X_v − X_h): the same rad/s on every partial (over 1 + B n²), as a bridge that yields
differently up-and-down and sideways would split them, not a fixed number of cents (milestone 2's
fixed 0.6 cents made the bass's upper partials decouple and die early). The strings are tuned so their
vertical summed motion (the prompt sound, from which the tuning and B were measured) lands on f_n. The
output is the bridge's vertical motion over G_v: Σ κ_n (Σ_j q_jv + (G_vh/G_v) Σ_j q_jh).

Every sample, each component rotates exactly; then the reactive part is applied exactly (it acts on
the summed motion only, so its exponential is closed-form and unitary) and the conductances as an
explicit drain (c N G / sample rate ≈ 10⁻⁴: passive and far inside stability). The plan had an
eigen-solve per partial at note start instead; integrating directly costs the same, needs no
eigensolver, stays well-behaved near the exceptional points where detuning ≈ coupling (Weinreich's
interesting regime, where eigenvectors are ill-conditioned), and lets dampers, una corda and the
pedal change things mid-note.

### What's measured and what's fitted

**From the recordings, per key** (`tools/make_tables.py`; ff; smoothed along the keyboard; where a
key has no loss-filter fit, its fundamental's own prompt and aftersound slopes stand in):

- the strings' own loss: the aftersound's loss filter, b1 ≈ 0.13 /s (A0) to 0.4–0.5 (middle) to 3.2
  (C8), b3 ≈ 1–10 × 10⁻⁹ s;
- the bridge: N strings in step lose the prompt's b1 less the aftersound's, ≈ 0.5 /s (A0) to 3–5 /s
  (middle) to 2.5–9 (top); with the hammer fit's string mass that is a conductance
  **G_v ≈ 0.4–6 × 10⁻⁴ s/kg**, ≈ 3 × 10⁻⁴ through the middle: inside the KB's 2–10 × 10⁻⁴ estimate
  from upright bridges (§4.3). The fit then scales it by 0.80 (bass and middle) to 1.13 (top): the
  prompt's b1 comes only from the partials whose decay has two stages, which in the bass are the
  minority the bridge loads most, so the measured split overstates the bridge there.

**Fitted to the two-stage decay and beating** (`tools/fit_unison.py`): the synth's own model and
tables, every third key B♭0–G7 at ff, partials up to n = 40, measured like `piano_partials.py`
measures a recording (each partial's noise floor at its Iowa twin's SNR, the same hinge fit,
two-stage test, s20 and beat finder), against Iowa per register (two-stage share, drop, knee, prompt,
aftersound, every partial's first 20 dB, beats); Nelder–Mead.

| | Fitted | |
|---|---|---|
| unison spread | **0.23–0.48 cents RMS** | a seeded zero-mean pattern per key (`kUnisonPattern`) |
| polarisation split | **X_h = 1.07 G_v**, with X_v | the same rad/s on every partial |
| bridge, horizontal / vertical conductance | **0.16** | |
| bridge, cross term | **0.32 × G_v** | |
| bridge reactance | **X_v = 0.32 G_v** (spring-like) | |
| bridge conductance, re measured | **× 0.77** (A0), **0.68** (C4), **1.55** (C7) | log-interpolated (bounded to × 0.5–2 since milestone 5) |
| the blow's tilt | **5.2 %** of its force horizontal | |
| felt unevenness between a unison's strings | **5.0 %** RMS | a seeded pattern per key (`kStrikePattern`) |
| the unison's spread of inharmonicity | **0.3 %** RMS of B | a seeded pattern per key (`kBPattern`): milestone 5 |
| the bridge's conductance above 1.1 kHz | **∝ (f / 1.1 kHz)^−0.16** | below, each partial follows the board's Re Y: milestone 5 |

(Milestone 5's refit; milestone 4's values are in git history: spread 0.23–0.33 cents, bridge × 0.80 / 0.80 / 1.13.)

The 0.2–0.3-cent spread is tighter than the KB's 0.5–2 cents (§10.6), which was inferred from beat rates
on the assumption that the beats are the unison's; here most of the beating is the two
polarisations', and the unisons stay locked by the bridge.

How the fit got there, because it says something about the piano:

1. **A spread of ~1 cent decouples the strings.** Where a partial's detuning exceeds the bridge's
   coupling, the unison's strings decay independently (at a third of the prompt rate) and drift out of
   phase. The first fit (spread 0.76 cents in the middle) gave too few two-stage partials (0.33
   against 0.54) and prompts that steepened with partial number (C4: −31 dB/s at n = 1, −101 at
   n = 9: the first trough of a beat read as a fast decay); Iowa's stay flat (−25 to −45) and its
   drop before the knee is about the same, ≈ 20 dB, on partials 1–8.
2. **So the aftersound is started at the strike, not only by mistuning.** A drop that doesn't depend
   on n can't come from a constant-in-cents detuning (it grows with n). Weinreich names the other
   source: the hammer's uneven contact. With the unisons locked (0.2 cents) and a 5 % uneven felt,
   the cost fell from 99.6 to 45.
3. **A bridge that turns spring-like with frequency** (KB §4.1: |Y| rising ~6 dB/octave above
   ≈ 1 kHz) was tried as X ∝ f, to lock the high partials. It locked them so hard that the aftersound
   vanished (cost 99.6 → 120–970), so it isn't in the model.
4. Scales on the measured string and bridge losses settled within 7 % of 1: the measured split
   stands.
5. The fit put the lowest anchor of the spread at 5.4 cents. A0–F1 have one string, so that anchor
   only set the 2-string keys' spread by interpolation (≈ 2.7 cents at C2), which drew regular beat
   arches across their partials that the recording doesn't have. It is set to 0.2 by hand: slightly
   worse on the fit's cost (52.8 against 49.9) through the bass's two-stage fraction alone, closer on
   everything else there.
6. **Milestone 3: the bass's bridge.** Scored out to partial 40, every bass partial's first 20 dB fell
   at −12.4 dB/s against Iowa's −7.1 (C2, F♯1: Iowa's partials 4–36 fall at only −1 to −6 dB/s from the
   start). Three changes, refitted together (cost on the wider score 1020 → 52): every partial's s20 in
   the score, a fitted scale on the measured bridge per register, and the polarisations split by the
   horizontal reactance instead of a fixed number of cents.

7. **Milestone 5: the sustain.** You could hear it: notes thin, the sustain weak against the attack.
   The score's signed loudness agreed (the sustain's mid band 17–25 % short in every register, the
   attack's 11 % loud), and sorting the decays by partial number showed why: Iowa's decays are
   bimodal (two-stage partials fall at the prompt's ≈ −49 dB/s, the rest at −10 to −20), and the
   synth's partials 1–3 were mostly the fast kind (A3–A♭5: −34 against −18 dB/s) while a median over
   partials to 40 hid it. Three things went in, refitted together with the s20 of partials 1–3 and
   4–8 as targets of their own:
   - **The unison's strings differ in inharmonicity** (B ∝ d²/L⁴ at a fixed pitch: a string's
     ≈ 0.5 % in diameter and a few mm in length give 1–3 %), so partial n's detuning between them
     grows as B n² and the upper partials come apart. Fitted: 0.3 %.
   - **The strings feel the board's modes**: each partial's bridge conductance is the generated
     board's Re Y at the key's place over its mean (milestone 4's board; the mean, the fitted
     conductance, is unchanged). Most partials then see less than the mean, and a few, on a mode,
     much more: Iowa's long tail of very fast partials. This holds whichever Body is chosen: the
     strings feel the board either way.
   - **Above the modal range the bridge turns reactive** (KB §4.1: Wogram's phase near −90° above
     1 kHz), so its conductance falls: (f / 1.1 kHz)^−0.16, fitted.

   Through the synth (`check_decay.py`): the middle's fundamentals now fall at −23 against Iowa's
   −26 dB/s, partials 4–6 within ≈ 5 dB/s; partials 2–3 from C4 up still ≈ 3× too fast (−44 / −37
   against −10 / −15: Iowa's fall slower than its fundamental, which no bridge here does), and the
   treble too fast overall. Tried first: the spread alone (1 %: the middle right, the treble's knees
   late); a free refit (the treble's bridge × 3.3, which check_decay's wider set of keys rejected).

8. **Milestone 8: the sustain, trimmed through the synth** (`tools/check_decay.py --write`). Still
   heard as a weak sustain after milestone 5, and still in the numbers: the score's signed sustain
   was 10–35 % short in the mid band in every register (27–99 % in the treble). Sorting each key's
   first eight partials by what they lose to the bridge in their first 20 dB (s20 less the string's
   own b1 + b3 w², the same for both) showed the synth draining them about 2× too hard from F♯2 up
   (C5–B5 2–3×), and the low middle about right. The cause: the measured bridge is the prompt's rate
   less the aftersound's on the partials that decay in two stages, the partials most loaded by the
   bridge, so it overstates the typical partial; fit_unison.py's three knots (A0, C4, C7), fitted on
   a stand-in without the rest of the synth, can't follow that along the keyboard.
   - **The bridge trimmed key by key, through the synth itself**: check_decay.py renders every other
     key, measures it with piano_partials.py as before, and scales each key's conductance by Iowa's
     bridge loss over the synth's (median over partials 1–8, keys with at least 3), smoothed along
     the keyboard (loess ±12 keys), within ×0.3–3, iterated to settle (`tools/data/bridge_trim.json`).
     It comes out 0.45–0.8 from C3 to C8 (median 0.64).
   - **Not in the bass**: there the partials 1–3 already decayed as Iowa's (partial 2: −9.2 against
     −9.7 dB/s) and the excess on 4–8 follows the board's modes partial by partial, which a scale per
     key can't follow; trimmed there too, the bass's low band sustained 13–34 % too loud. The trim
     tapers in from E2 (the bass bridge's last key) to C3.
   - **The conductance's slope above 1.1 kHz** refitted in the same loop (each partial's ratio re its
     key's, against log f): 0.16 → 0.28, a board more reactive above its modal range (KB §4.1).
   - Then the path and the knock refitted (the 97 Hz two-stage high-pass is now 141 Hz, one stage).

   Bridge loss on partials 1–8 (dB/s, Iowa / synth), before → after:

   | octave from | A0 | A1 | A2 | A3 | A4 | A5 | A6 |
   |---|---|---|---|---|---|---|---|
   | before | 1.8 / 3.2 | 3.1 / 7.5 | 7.1 / 12.2 | 9.2 / 13.8 | 11.4 / 23.2 | 15.9 / 45.6 | 30.8 / 51.3 |
   | after | 1.8 / 3.2 | 3.1 / 7.5 | 7.1 / 7.1 | 9.2 / 9.5 | 11.4 / 12.5 | 15.9 / 27.6 | 50.2 / 34.8 |

   (A6's Iowa figure changed because keys with fewer than three partials now drop out.) The score's
   signed sustain, mid band, median: bass −12 → −11 % (ff), middle −12 → −1 %, treble −27 → −4 %;
   −34 → −20 % and −99 → −95 % at pp in the middle and treble. The score as a whole: better on 139 of
   249 cases, the median 49.7 → 50.5 % as played (`tools/data/score_m8.json`): the bass better on
   two thirds of its cases, the middle level, the **treble's ff worse** (55 → 60 %, its early window).
   The treble's partials 2–4 are already 10–14 dB too strong (milestone 5), and lasting as long as
   Iowa's now shows it more: the brightness is the next thing to fix there. Pedal (check_pedal.py)
   and phantoms (check_phantoms.py) unchanged; the treble's lengthening under the pedal 0.92 → 1.04
   (VCSL 1.62).

   What remains, seen by this check: the register summary's s20 over every partial reads slow in
   the middle (−21 against −36), but over different partials (the synth's 147 detected against
   Iowa's 244), and its upper partials beat fast: the unison's fitted spread of inharmonicity
   (0.3 %) puts A2's partial 22's strings 1.5 Hz apart where Iowa's beat at ≈ 0.6 Hz, and a beat's
   first dip reads as a −50 dB/s decay. Checked and ruled out on the way: the free strings, the
   two-way drive and the partial cull leave single notes' decays unchanged.

### Against the recordings

As of milestone 8. Every other key B♭0–G7, ff, rendered **through the synth** (velocity 110, key held), scaled to the
Iowa recording's peak, with white noise at its measured floor, and measured by instrument-research's
`piano_partials.py`, unmodified (`tools/check_decay.py`); medians over the same keys and partials
(n ≤ 40):

| Keys | partials (Iowa / synth) | two-stage | drop before the knee (dB) | knee (s) | prompt (dB/s) | aftersound (dB/s) | first 20 dB, every partial (dB/s) | beats, partials 1–4 (Hz) |
|---|---|---|---|---|---|---|---|---|
| A0–A♭3 | 783 / 618 | 0.51 / 0.40 | 20.2 / 21.0 | 1.73 / 1.23 | −11.9 / −15.8 | −2.9 / −2.9 | −7.1 / −7.4 | 0.16 / 0.29 |
| A3–A♭5 | 244 / 147 | 0.44 / 0.61 | 21.9 / 18.9 | 0.48 / 0.40 | −49.3 / −48.9 | −8.4 / −6.1 | −36.1 / −21.3 | 0.44 / 0.49 |
| A5–C8 | 57 / 44 | 0.37 / 0.50 | 27.4 / 27.1 | 0.41 / 0.46 | −56.6 / −55.6 | −15.6 / −10.4 | −60.6 / −48.6 | 0.64 / 0.49 |

(Milestone 2, partials to n = 16: bass prompt −15.1 against −11.3, aftersound −3.0 against −1.6, and
the bass's upper partials dying within 2–3 s.) The bass's energy now lasts as the recordings': its
partials' first 20 dB and its aftersound match. What's still off:

- **The bass's prompt is steeper** (−15.8 against −11.9 dB/s) on the partials that have one, and its
  knee earlier (1.16 against 1.73 s).
- **Two-string keys' upper partials beat too deeply.** On E2 from partial ≈ 24 its two strings
  (0.6 cents apart) beat almost to silence about once a second and the measurement reads the
  troughs as a fast fall (s20 −37 to −53 against −10 to −26); with the spread taken out, partial 28
  decays at ≈ 12 dB/s, Iowa's ≈ 10. Real two-string unisons stay locked higher up than a
  constant-in-cents spread allows; the bridge locking them harder with frequency is the obvious
  mechanism, but the simple version (X ∝ f, milestone 2) over-locked everything.
- **The middle and treble's first 20 dB are a little fast** (−43 against −36, −70 against −61).
- **Two-stage decay is too common** (0.66–0.69 against 0.37–0.51): the model's partials are cleaner
  than a real piano's, where some decay in one stage.

A C7 struck ff: 15 dB down at 0.3 s and 36 at 1 s, Iowa 13 and 34. (Above B♭6 the recordings have no
loss-filter fits; a keyboard-wide power law had put the top octave's bridge at 12–16 /s and the
synth's C7 47 dB down at 0.6 s against Iowa's 26. Each top key's fundamental's own decays now set
those keys.)

## The hammer

A mass on a felt whose force is F = K δ^p while it's compressed, meeting the string at 0.12 of its
length. While the hammer is near the string, hammer and modes are integrated together at ≥ 192 kHz
(4 sub-steps per sample at 48 kHz) with hammer_fit.py's split step: half a force kick, each mode's
exact rotation, half a kick. The felt's stiffness is carried as `a`, its force per unit hammer mass at
0.5 mm, so p and the stiffness don't trade. A key struck again while it rings strikes the moving
string. Since milestone 2 the hammer meets each string of a unison on its own contact, with its own share
of the felt's stiffness (4.8 % uneven), along a direction 2.2 % off the vertical (The strings, above).

This is exactly the model instrument-research fits its hammers with (KB §10.12,
`tools/analysis/hammer_fit.py`): the C++ reproduces its strike to 5 × 10⁻⁷ dB, its contact times to
10⁻¹¹ s and its exit speeds to 10⁻⁸ m/s (checked in CI).

### One hammer for the whole keyboard (`tools/fit_hammer.py`)

hammer_fit.py fits each key alone. Its p is well pinned (median 2.25), but the felt's stiffness and
the hammer/string mass ratio trade against each other and jump tenfold between neighbouring keys
(D1's ratio 0.010, E♭1's 0.094), with contact times either ≈ 1 ms or ≈ 5 ms. A piano needs a hammer
that changes smoothly from key to key, so `fit_hammer.py` fits the same residuals (each partial's
change of level between pp, mf and ff, the path to the microphone cancelling) to all 49 fitted keys
(D♭1–E5) at once, with smooth curves along the keyboard (t = (key − 60)/24):

| | Curve | Fitted |
|---|---|---|
| felt exponent | p = p0 + p1 t | 2.22 − 0.053 t |
| felt stiffness | log a = a0 + a1 t + a2 t² | 8.557 + 0.427 t − 0.940 t² |
| hammer / strings mass | log r = log r_prior + r0 + r1 t | r_prior × e^(−0.868 − 0.220 t) |

r_prior is hammer_fit.py's literature value: a hammer of 11 g at A0 to 3.5 g at C8 (KB §3.2) over
strings at 750 N with Bensa et al.'s lengths, 1–3 per key. Each key's pp and mf speeds are the
player's and are fitted too (ff is 4 m/s, the convention that removes the speed/stiffness scaling).

| Keys | n | RMS (dB): one level per dynamic / plain spring (p = 1) / free per key / **smooth hammer** | contact (ms) pp / mf / ff | KB §10.12 | hold-out: physics / interpolation |
|---|---|---|---|---|---|
| A0–B1 | 11 | 5.82 / 5.82 / 1.52 / **1.72** | 3.27 / 2.09 / 1.60 | 3.5 / 2.3 / 1.8 (A0–B2) | 3.05 / 5.18 |
| C2–B2 | 12 | 6.14 / 6.61 / 2.51 / **2.91** | 3.02 / 2.17 / 2.02 | | 5.10 / 6.48 |
| C3–B3 | 12 | 5.81 / 6.21 / 1.64 / **2.42** | 2.24 / 1.73 / 1.47 | 2.7 / 2.1 / 1.8 | 3.98 / 4.36 |
| C4–B4 | 12 | 5.46 / 5.35 / 1.31 / **2.40** | 1.98 / 1.43 / 1.18 | 1.5 / 1.0 / 0.8 | 5.50 / 4.07 |
| C5–E5 | 2 | 5.07 / 5.21 / 2.26 / **2.50** | 1.77 / 1.26 / 0.99 | | 6.84 / 6.13 |
| all | 49 | 5.71 / 6.15 / 1.77 / **2.39** | 2.62 / 1.84 / 1.55 | | 4.61 / 5.26 |

- The smooth hammer gives up 0.6 dB against seven free parameters per key, and keeps most of the
  felt's advantage over a plain spring or a level change.
- Hold-out (fitted to pp and ff, mf predicted from its two lowest partials' level): better than
  interpolating the measured spectra on 33 of 49 keys (the free per-key fits: 38 of 49).
- Contact times follow the measured ones register by register, ≈ 30–50 % long at C4–B4.
- Speeds: pp 0.41, mf 1.58 m/s against ff 4 (ratios 0.10 and 0.39; the KB's per-key fits 0.11 and
  0.36).
- **Beyond the fitted keys** (below D♭1, above E5) the quadratic bends the wrong way: it would make
  the top octave's contact *longer* (4 ms at C8). There, log a continues from the edge along the
  slope of a straight-line fit (`--linear`, RMS 2.63 dB inside the data: worse at C4–B4 but with the
  shape real treble hammers have), giving 0.4–0.8 ms at C8 ([T]; KB §3.2: under 1 ms at the top).
- A few bass keys' ff blows catch a second contact from the string's reflection, so their total
  contact is longer at ff than at mf (E1, F1, C2). Iowa's own per-key fits show the same (D♭1:
  4.34 ms at mf, 4.60 at ff).

## The tables (`tools/make_tables.py` → `src/PianoTables.h`)

Generated from instrument-research's `piano_iowa_keys.csv` and the hammer fit; the header records
the instrument-research commit. Each column is smoothed along the keyboard (a robust local-linear
fit over ±8 keys), because single keys are noisy and some are missing (no A0).

| Column | From | Notes |
|---|---|---|
| stretch | `cents`, re the piano's own A4 | −33 cents at A0 to +44 at C8; `sk.a4` sets concert pitch |
| B | `B216` (partials 2–16, KB §2.2), in log | 3.3 × 10⁻⁴ at A0, 1.2 × 10⁻⁴ near C3, 2.3 × 10⁻² at C8 (extrapolated above ≈ G6) |
| b1, b3 (the strings' own) | `b1_s2_ff`, `b3_s2_ff`: the aftersound's loss filter; `p1_s2_ff` where there is none | outside every measurement b1 follows a robust power law in f0, b3 holds its edge value |
| bridge rate, G_v | `b1_s1_ff` (or `p1_s1_ff`) less the strings' b1; G_v = rate / (4 f0² M_s) | above |
| strings per key | 1 below F♯1, 2 to E2, 3 from F2 | as the hammer fit's mass prior |
| unison spread, polarisations, bridge ratios, tilt, unevenness | `tools/data/unison_fit.json` | above; seeded per-key patterns |
| hammer p, a, mass, string mass | the hammer fit; masses from the literature | below |

## Velocity

Hammer speed = 4 m/s × (velocity / 110)^1.7 from velocity 30 up, so velocity 30 strikes at 0.44 m/s,
64 at 1.6 and 110 at 4: the Iowa fit's median pp, mf and ff (0.41, 1.58, 4). Velocity 127 is 5.1 m/s.

**Below pp** (milestone 9), the speed falls log-linearly to 0.25 m/s at velocity 1. The power law went
to zero there: velocity 10 played 47 dB under ff and 20 played 32 dB under, so the bottom of a MIDI
keyboard's touch came out silent (the owner: "the lower velocity values coming out silent"). Now,
peak level re velocity 127, from velocity 1 / 30 / 64 / 110: C2 −31 / −25 / −12 / −2 dB, C4 −33 / −26
/ −12 / −2.5, C6 −49 / −35 / −14 / −3 (the treble's pp → ff spans 33 dB, Iowa's 30). The pp, mf and ff
of every fit and check are unchanged.

## Dampers (`tools/fit_damper.py`)

After key-up (and with the pedal up), once the felt has landed, every mode gets the key's damper
rate added, with no change of frequency: one broadband rate per key, the kind of damper KB §10.14
finds (a point contact is rejected: it would notch or detune the partials). The pedal's depth lifts
it partly, rate × (1 − depth)², a physical half pedal. From the VCSL Steinway B's release samples
(the same model as the Iowa piano), per key, smoothed (`make_tables.py`):

- **Rate**: through E5 the key's measured fast fall (partials 1–6, median over layers) less the
  string's own loss: ≈ 5 /s at A0 (the bass's heavy strings, 49–55 dB/s) to 15–17 /s around C3–C4;
  from F5 to F♯6, where this Steinway's own dampers grip weakly (KB §10.13), its rate law over its
  damped keys, 9.9 /s (f0/100 Hz)^0.16. No dampers above F♯6.
- **Landing**: the measured "delay" is the time to fall 3 dB, which includes the fall's first 3 dB;
  the landing is that less 3 dB at the measured rate: 3–5 ms after key-up across the keyboard.

Measured from key-up as `piano_release.py` measures the recordings (partials 1–6, each partial's
floor at its recording's SNR, struck mf, released after 3 s):

| Keys | to 3 dB down (ms): recordings / synth | fast fall (dB/s) | depth at 300 ms (dB) | then (dB/s) |
|---|---|---|---|---|
| A0–E2 | 25 / 56 | −55 / −56 | 20.3 / 20.0 | −22 / −54 |
| F2–E3 | 30 / 26 | −128 / −132 | 33.3 / 42.6 | −28 / −126 |
| F3–E4 | 30 / 26 | −139 / −153 | 33.3 / 48.2 | −30 / −143 |
| F4–E5 | 20 / 33 | −112 / −101 | 27.1 / 33.6 | −29 / −98 |
| F5–C6 | 10 / 24 | −39 / −139 | 20.9 / 40.8 | −22 / −125 |

The fall matches through E5; above, the synth damps as a grand should rather than as this Steinway's
weak treble dampers do. **What's missing is the residual**: the recordings fall fast for 20–33 dB and
then something rings on at 20–30 dB/s; the synth's fall just continues. A grid over separate rates for
the two polarisations (a felt gripping up-and-down harder than sideways, or the reverse) only imitates
it by slowing the fast fall to 31–69 dB/s: the strings alone don't hold a residual that small and that
weakly damped. Its likely carriers are the soundboard and the undamped strings and duplex segments the
bridge drives (milestones 4–5); `tools/data/damper_fit.json` keeps the reasoning. Looked for again at
milestone 4, through the board: the table above is unchanged. The smooth board doesn't ring, and the
resonant board's modes ring out at ≈ 200 dB/s near 150 Hz (a 5 % loss factor), far faster than the
residual's 20–30 dB/s; the undamped strings and duplex segments (milestone 5) are what's left. The key's
and damper's own noise is the knocks (below).

## The soundboard (`src/model/Soundboard.h`)

No grand's bridge admittance or board modes are open data (KB §4.1), so the board is **generated from
published statistics** (KB §4.2), not measured: an orthotropic plate (stiffer along the grain and
ribs, 2.5:1), simply supported, 1.55 × 1.25 m, 10 kg, on an elastic foundation (the rim, crown and
down-bearing) that lifts its lowest mode; its stiffness set for the KB's modal density. It comes out
at 39 modes from **62 Hz** to 1.1 kHz, **0.037 modes/Hz** above 500 Hz (KB: 0.01–0.05) and a mean
mobility at the bridges of **1.6 × 10⁻³ s/kg** over 150–1000 Hz (Ege's upright: 1.3 × 10⁻³), with
nothing tuned to get there. Above 1.1 kHz, where the board's waves run between the ribs and the modes
overlap, Skudrzyk's mean value: a smooth band at the modal part's own mean level, crossed over at
1.1 kHz. Keys drive it at nodes along the bass bridge (A0–E2) and the treble bridge, the knocks at
two nodes by the keybed; two microphones hear its velocity, one over the bass strings and one over
the treble (Iowa's pair). The board doesn't load the strings back: their bridge drain stays the one
fitted to their decays.

Two choices were made by measurement (`tools/measure_path.py`, below):

- **The lowest mode.** The KB's ≈ 100 Hz is an upright's; with it the path left the bass's lowest
  partials 12 dB loud. A scan of the foundation's lift (85, 70, 60, 45 Hz) settled the low end at
  45–60 Hz: 50 Hz, a lowest mode of 62 Hz, plausible for a grand's larger board.
- **The loss factor**: 5 %, for the strung board (the bare board's is 1–3 %, KB §4.2; with the frame
  and strings Conklin measures the peaks ≈ 15 dB lower). At 2 % the board put single partials up to
  28 dB loud where they fell on a mode (155 Hz on the 153 Hz mode). The path's cost fell slowly from
  2 to 10 % (17.5 / 17.1 / 16.7 k).

**Smooth or resonant** (the **Body** parameter; since milestone 9 the smooth board has the modes'
phase, below): the score (below) shows the generated modes cost
more than they add. A generated board can't put its peaks where the Iowa board has its own, and the
ear model scores a peak in the wrong place against the recording. On every third key, level-matched:
milestone 3 47.5 %, the (first) resonant board 51.3 % (52.3 % at a 15 % loss factor), the smooth board
46.7 %. So the default was **Smooth** until December 2026 (*The ringing board* below: the owner's blind test, 80 against 71): the board's mean value at every frequency, which is what the
path below is fitted with. **Resonant** keeps the modes (and their ring after the strike and the
knocks) for the owner to judge by ear; its path is the smooth one's, ≈ 1–2 dB off.

### The smooth board's phase (milestone 9; `tools/check_roughness.py`)

The owner heard the bass's attack as very buzzy from about E3 down. The score has no term for that,
but roughness does (Daniel & Weber, MoSQITo's `roughness_dw`; instrument-research docs/evaluation
§6.4): at 70 dB SPL over the first 300 ms, the synth's attack measured 0.8–1.0 asper from G1 to A2
against Iowa's 0.04–0.17, a median 4.1× Iowa's over E1–E4, and C4 up equal. Switching parameters
one at a time found it: the phantoms, the felt layer, the knock, the unison, the bridge and the
hardness changed nothing; the **resonant** body brought it to Iowa's (C2 0.17 against 0.14).

The smooth board passed the bridge force to the microphones unchanged in phase, so each strike
arrived as one phase-coherent pulse a period; in the bass two or three partials share a critical
band and beat at f0 (30–100 Hz, where roughness peaks), fully modulated. A real board's transfer to
a microphone is smooth only on average: its many modes scatter the partials' phases (which is what
the resonant body's modes did). So the smooth board now keeps its mean magnitude and takes the
generated plate's **phase**: each of its modes as an all-pass section (the mode's own pole,
r e^{iθ}, η 5 % with its spread), every mode up to 1.1 kHz (the resonant board's 39) and every
other one of the plate's modes above, to 5 kHz (≈ 70 more, one every ≈ 57 Hz), the same at both
microphones. Generated, not measured: nothing recorded is in the path.

| | attack roughness, synth / Iowa (median, E1–E4 mf and ff) |
|---|---|
| before | 4.1× |
| after | 1.0× |

Left: A2 and B2 (0.39 and 0.20 against 0.11 and 0.08 at ff). There the synth's partials 4–7 are
within 5 dB of its loudest and its fundamental 8–14 dB down, where Iowa's are the other way round,
so three partials share a band at 600–800 Hz: a spectral balance (strike point, the path's low end),
not a phase. The score: the attack term better (46 → 43 %), the early and sustain terms worse
(42 → 46, 62 → 68), the median 50.5 → 52.9 % (`tools/data/score_m9.json`): scattered phases move
where each beat falls, which a frame-by-frame comparison counts against it, and the low band's group
delay moves a little of the attack's energy into the early window. The largest drops are the bass's
pp cases with the largest yardsticks (D♭2 pp). Cost: the cascade (≈ 110 sections, both microphones
in one loop, on the shared output) takes the demo from ≈ 8.5× to 8× realtime.

### The ringing board (the Resonant body; `tools/realism.py`)

December 2026, after the owner rated another real Steinway B 93 and the synth 74 (PLAN.md §9). Replaces the
first resonant body, whose modes stopped at 1.1 kHz and left a hole at the crossover (fundamentals 5-14 dB down on
most keys from C5 to E6).

- **Modes to 5 kHz** (202, the same generated plate), the mean-value band above. Each microphone's weight goes as
  sqrt(f eta), so the mean level is even, as the path was fitted with; no all-pass, so nothing is late.
- **Loss factor 2 %** as heard (KB §4.2: 1-3 %). Scanned at 1, 2, 3 and 5 %: at 2 % the ring between the partials
  at 60-160 ms comes nearest the real pianos' in most registers; at 5 % it is gone. What the strings feel (their
  conductance ratio) is unchanged.
- **Level per partial.** The plate is one random draw, and its dips at a key's own partials swung the keyboard by
  up to 14 dB. A trim per key (the first version) evened the keys but tilted them: a fundamental in a dip lifted
  everything above it (C4 by 8 dB: too bright; G#2 the reverse), and the owner rated those keys below the smooth
  board's (C4 77 / 100, G#2 60 / 83, E4 76 / 92). Now each partial is brought to the mean-value band's level summed
  over the two microphones (`Soundboard::heardGain`, within +-14 dB), on its way to the microphones only: the force
  on the board's strings is untouched. Keys sit within 0.9 dB (sd) of their fitted level. The strike's ring, the
  phases and the difference between the microphones stay the board's.
- **The bridge's reactance varies from partial to partial**, RMS 2x its conductance, and 1x between a
  unison's strings, seeded by key. The generated plate's own is 1.7x at 150-500 Hz and 0.9x at 500-1000 Hz.

| ff and mf medians, first version | smooth | ringing | real pianos |
|---|---|---|---|
| first 20 ms re the next 80, 500-1000 Hz, E1-G2 / A2-G3 (dB) | -10.1 / -17.7 | 1.5 / 0.7 | -1.4..0.4 / -2.1..-0.3 |
| neighbouring partials' beating, correlation, E1-G2 / A2-G3 | 0.68 / 0.84 | 0.33 / 0.37 | 0.01..0.18 / 0.08..0.35 |
| between the partials at 60-160 ms, 1-2 kHz, A3-G4 (dB) | -70 | -58 | -48..-43 |
| late decay, 500-1000 Hz, E1-G2 (dB/s) | +7.4 | -2.4 | -8.3..-3.3 |

Over all properties the synth lay 0.97 sd outside the real pianos (smooth 1.33; a real one 0.31); with the partials
levelled, the knock and the treble below, **0.83** (E1-G2 0.34, A2-G3 0.38, a real one there 0.30 and 0.36). Not better: the
partials' levels are a little more uneven (A2-G3 8.5 -> 9.6 dB, real 5.5-6.3), and A3-G4 now attacks 4 dB too
hard at 500-1000 Hz. Speed: as the smooth
board's (its all-pass chain cost the same). 

### The treble's two-stage decay

The owner, playing: "the notes above C5 sound very bell like". From G#5 to D#6 the fundamental fell at 20 dB/s
from the start and beat by 0.9 dB; in five real pianos it falls at 40-87, then settles to 12-24, and beats by
2.7-4.3 dB. An even decay with no beating is a bell's. The bridge table follows each key's first eight partials
together (`check_decay.py`), and the upper ones hid the fundamental.

`trebleDrain` (Synth.cpp) raises the bridge's conductance below ~1.5 kHz, x1 at F#4 to x4 from E6, and the unisons
stand up to twice as far apart (0.5 cents). ff, first 30-250 ms / 0.4-1.2 s (dB/s) and beating (dB) of the fundamental:

| keys | before | after | five real pianos and Iowa |
|---|---|---|---|
| D5-G5 | -37 / -28 / 0.5 | -71 / -25 / 1.6 | -34..-74 / +1..-22 / 1.9..3.9 |
| G#5-D#6 | -20 / -15 / 0.9 | -44 / -10 / 4.0 | -40..-87 / -12..-24 / 2.7..4.3 |
| E6-C7 | -30 / -18 / 1.1 | -62 / -17 / 2.7 | -38..-111 / -22..-40 / 2.1..4.7 |

Still off: the second partial at D5-G5 is 1-18 dB too strong, and the treble has too little between its partials.

## From the board to the microphones (`src/model/Radiation.h`, `tools/fit_path.py`)

**`tools/measure_path.py`** renders every Iowa key at pp, mf and ff through the synth as it plays,
measures both with instrument-research's `piano_partials.py` and gives, per partial, the recording's
onset level less the synth's. That is the path the hammer fit cancels out (KB §10.12), now measured.
At milestone 3, with the bridge force as the output, it was flat above ≈ 120 Hz to ±2 dB per octave,
**20–35 dB down below 100 Hz** (the board radiates poorly there, KB §6), and per register ≈ 12 dB
lower in the top two octaves.

**`tools/fit_path.py`** fits it as a radiation filter (a Butterworth high-pass and a high shelf) and
a gain per key (anchors every octave, smooth):

- **The filter**: to the partials' summed power per octave band and key (loudness follows power; a
  fit to the median partial left the bass 5 dB loud), robustly: a **97 Hz high-pass, 24 dB/octave**,
  and a **−1.0 dB shelf above 3.1 kHz**. Every band then sits within ±2.6 dB of the recordings.
- **The gain per key**: to each key's whole partial power (every partial through the filter, each
  dynamic equally), with a curvature penalty: **−1.4 to +2.7 dB** along the keyboard. Each register's
  power then matches to ≈ ±2 dB, the top four keys apart (+7 dB: few partials, and the treble hammer
  below).
- **The output gain** keeps the synth as loud as milestone 3's in the median key.

### The path, and what it showed

Sorted by **partial number** rather than frequency, the path found two errors at the source that no
filter can take out:

- **The strike point.** Iowa's own spectrum (the path with the synth's strike pattern added back)
  is missing partial 8 from A0 to C4, as a strike at 0.12 gives, but partial 9–10 at C4–B4 and
  ≈ 10.5 at C5–B5: **≈ 0.105 and 0.09** (1/9.5, 1/11; the treble set per piano, KB §3.2).
  `tools/fit_strike.py` measures it (`tools/data/strike_measured.json`). **It isn't applied yet**:
  alone it lowers the treble's fundamental against partials 3–6 by 1–2.5 dB, and the score in
  C5–B6 fell (53 → 60 %), check_tone too (3.59 → 3.97 dB); the per-key table (`kStrikePoint`) and the
  tools are ready for it, at 0.12 everywhere for now.
- **The treble is too bright at the hammer**: from A4 up, partials 2–8 are 6–22 dB too strong against
  the fundamental (worst C6–G♯6), an excess that follows the partial number, not the frequency. The
  hammer fit pins the change of tone with dynamics, not the absolute spectrum, and the hammer above
  E5 is extrapolated. The physical lever is the felt's own loss (Stulov's hysteresis, KB §2.2), which
  darkens short treble contacts; fitted together with this path and the strike point, it is the
  next step (PLAN.md).

### The treble's brightness and the hammer's felt layer (milestone 5)

The path measured at milestone 4 makes the hammer's **absolute** spectrum measurable: the hammer fit
only pinned the change of tone with dynamics. `tools/fit_hammer.py --absolute=W` adds it: at ff, every
Iowa key, partials 2–4 against the fundamental (the envelope; further up each piano's own board and
microphones colour single partials by ±8 dB), the recording less the path, weight W.

- **It's the piano, not Iowa's microphones**: the fundamental over partial 3 at ff is +12 to +16 dB at
  C4–G♯4, +20 to +28 at A4–G♯5, +25 to +37 at C♯6–G♯6 and +45 to +54 above, on Iowa and on VCSL's
  Steinway B, Kawai and Knight alike; the rigid hammer gave +0.7 / +13.6 / +21.2 / +32.1. Partials 2–4
  against the fundamental, median per register (recording less synth): −3, −3, −8, −11, −11 dB from the
  bass up: too bright from C4.
- **The point-mass, power-law hammer can't make it.** The felt's own loss (Hunt–Crossley,
  `HammerParams::loss`, kept at 0) brightens the treble at ff; Stulov's hereditary felt is stiffer for
  fast compressions, which brightens too; over felt stiffness × 0.25–2 and mass ratio × 0.5–4 a key
  darkens by 6–10 dB at most; fitted to the envelope with the change of tone, its curves (and a free
  "voicing" offset per octave, `--voicing`) traded one register's error for another's, or made the
  mass ratio jump × 3.2 at A4.
- **What it lacked: the felt's own mass.** A head is a wooden core under a thick felt layer (about a
  third of the head), on an underfelt: the layer is a mass on a spring, a mechanical low-pass between
  the core's push and the string. `HammerParams::feltMass, feltHz` (0: the rigid head, bit for bit as
  before); energy goes only into the string and the head's two masses and spring (2 × 10⁻⁸). On C4
  and E4 a layer of 0.2–0.35 resonating near 800 Hz darkens partials 2–4 by 7.5–9.5 dB and lengthens
  the contact to 1.5–1.9 ms, near Askenfelt's measured ≈ 2 ms (KB §3.3; the KB's shorter contacts are
  themselves a point-hammer fit's).
- **Fitted** (`--felt --absolute=1`, with the hammer's own curves; `tools/data/hammer_fit.json`): the
  layer is **0.31** of the head; its resonance by anchor 21: 18 kHz, 33: 20 kHz, 45: 16 kHz, 57: 657 Hz, 69: 1.3 kHz, 81: 3.2 kHz, 93: 5 kHz, 108: 6.9 kHz. The bass's stays far above
  its partials (a stiff underfelt: rigid), the middle's sits at 2–3 × its fundamental. The envelope:
  C4–B4 now within ≈ 3 dB (−4 / +1 / −3 for partials 2 / 3 / 4), C5–G♯5 partials 3–4 right but
  partial 2 10 dB strong; the change of tone's RMS 2.60 → 4.65 dB in the fit, 3.59 → 3.87 dB through
  the synth's velocity curve (`check_tone.py`; C4–B4 3.39 → 4.84).
- **Still open: the treble.** From C6 up partials 2–4 stay 10–14 dB too strong; the layer, resonating at
  2.5–3 × f0 there, leaves them alone. Tried at milestone 6: a lossy layer (damping ratio 0.3–0.7 on
  its spring, resonance 1–3 × f0) brightens every treble key it touches (a dashpot passes the core's
  sharp push straight through), so it isn't in the model. Every hammer-side mechanism tried so far
  leaves the treble too bright; what's left is outside the hammer as modelled.

### The treble's brightness, again (milestone 11)

Where it is: in the attack (`check_attack.py`'s windows at one dynamic, synth less Iowa), C4–B6 carry
8–12 dB too much of their energy at 2–8 kHz, at mf and at ff; the bass at the same frequencies is
right. So it isn't the path as a function of frequency alone. Fitting Iowa's partials (less the
synth's) as a level per key plus one frequency-only path leaves, by partial number: the fundamental
2–7 dB weak everywhere, and partials 2–6 of F4–E6 3–9 dB strong; the same before milestone 9's
all-pass (milestone 8's measurement), so not the phase. At the string the treble is dark already
(C6 ff, bridge force: partials 2–4 at −17 / −21 / −34 dB re the fundamental, contact 0.86 ms), so
it is the balance of each note's partials, at or after the source.

Tried and not kept:
- **The measured strike points** (milestone 4's `strike_measured.json`: 0.09–0.105 in the treble,
  where Iowa's partial 8 shows the synth's 0.12 node is wrong) **with the hammer refitted to them**
  (`fit_hammer.py --absolute=1 --felt`): the attack's 2–8 kHz no darker (C5–B6 +7 to +15 dB), the
  change of tone's RMS 3.87 → 4.28 dB. As milestone 5 found, the hammer can't darken the treble.
- **A tilt fitted along the whole keyboard**: +15 dB above 1 kHz at A0 to −11 at A5; the bass's pp
  attack then 19–24 dB too bright at 1–8 kHz. The partials' onset levels (the path's measure) and
  the attack's first 80 ms disagree for the bass; in the treble they agree.
- **The knock refitted after the tilt**: its exponent 1.55 → 0.75, which lifted the knock at pp and
  halved the bass's pp → ff brightening (+21 → +9 dB at 1–2 kHz).

Kept: **the key's own path** (`fit_path.py --tilt --keep-filter`): the path from the board to the
microphones depends on where on the board the key drives it (Iowa's microphones differ by up to
±15 dB on single keys, KB §6), so each key gets a high shelf at the radiation's corner (2.67 kHz), a
smooth curve on the gain anchors, 0 below A3 and fitted above with the global filter held: −0.7 dB at
A3, −2.0 at A4, −3.8 at A5, −5.2 at A6, −6.4 at C8. It is applied to the key's sound on its way to
the output only (the force on the board and on the strings is the string's), and to its knocks,
which are under the same key: so the knock's fit stands (with the knock left out of the shelf, it
stood 10 dB out of C6–B6's attack below the fundamental).

| attack share at ff, synth − Iowa (dB) | 2–4 kHz before / after | 4–8 kHz before / after |
|---|---|---|
| C4–B4 | +3.4 / +3.0 | +3.3 / +2.2 |
| C5–B5 | +10.9 / +9.5 | +12.1 / +9.4 |
| C6–B6 | +8.0 / +5.7 | +11.3 / +7.5 |
| C7+ | +0.2 / +0.3 | +1.1 / −2.2 |

The score with the path alone: better on 212 of 249 cases, the median 52.7 → 52.1 %; C6–B6
65.6 → 62.5 %, C4–B4 34 of 36 better, C5–B5 35 of 36. The attack's change of tone and the roughness
as before; the phantoms untouched (the tilt starts above them).

**Raised with the owner**: C5–B6's partials 2–6 stood 5–10 dB strong against their fundamental.
The strings, the hammer within the KB's ranges (milestone 5's mechanisms and the measured strike
points) and a path by place and frequency don't make it; what's left within strict physics is
speculative (the unison's strings struck at slightly different instants, the shank's flexibility).
The owner chose a **fitted voicing**.

### The hammer's fitted voicing (milestone 11) — removed in milestone 12

Milestone 11 added, by the owner's decision, a fitted correction to the hammer's excitation per
register (partial n × 10^(v log2 n / 20), v 0 below A3 to −5 dB/octave at A6): the one place the
tone came from a fit rather than physics. The owner's blind tests (milestone 12, below) rated the
build with it worse (F5 ff 90 → 55, G♯6 pp 49 → 32; D6 ff better, 66 → 79), and it was removed, with
its tool and table; the per-key gains were refitted without it. The per-key shelf (above) stays
until a test separates it.


## Knocks (`tools/fit_knock.py`)

Half-sine force pulses into the board, from momentum, nothing recorded:

- **The key bottoming on the keybed** with the strike (KB §3.3), entering at the keybed nodes: the
  key moving at the hammer's speed ÷ 5, × (speed / 4 m/s)^(e − 1) (the key eased down at soft
  touches, struck at loud ones), its momentum's effective share through the keybed **35.8 g** and the
  exponent **1.43**, fitted to the Iowa recordings from C6 up, where every partial is above 1 kHz and
  what lies below 700 Hz in the first 80 ms is the knock and the board (less the room's floor).
  0.5 ms (wood and hard felt: the recordings' attack is flat to rising up to 500 Hz). **Since December 2026: 2 ms and
  raised-cosine (`kKnockPulse`), the same impulse.** The owner heard loud attacks as clicky, and this was the click:
  fitted below 700 Hz only, the short pulse added 20-30 dB above 2 kHz to the bass's first 8 ms and an overshoot at
  1-2 kHz up to G4, where no real piano has one, and grew with the touch. KB §10.13: real knocks lie at 63-500 Hz,
  20 dB down by 1 kHz. With it the first 20 ms at ff are as with no knock at all above 500 Hz. The fit's
  spread between keys is ≈ 2×; it settles to within ≈ ±2 dB.
- **The damper landing** at key-up (its landing time): a 25 g damper head at a free fall's
  0.31 m/s (from 5 mm), not fitted, through the strings into the key's own bridge nodes; 2.3 ms (felt
  on strings and rail, darker: KB §10.13's release noise falls 6 dB from 250 to 500 Hz). Keys above
  the dampers knock at the keybed instead (the key on its rail, 0.15 m/s). Checked, by VCSL's own
  method, against the Steinway B's key-and-damper noise against the partials in the 60 ms after
  key-up (KB §10.13): −2.8 / −3.5 / −4.1 dB in F2–E3 / F3–E4 / F4–E5 against VCSL's +0.3 / −0.3 / +2.4,
  and −3.2 / −5.6 / −8.7 without the knock. That measure notches only ±2 % of each partial, so it
  counts each partial's own leakage from a 60 ms window as noise (most of it in the bass); it bounds
  the knock rather than measures it, which is why the damper's speed isn't fitted to it.
- **Key noise** (0–400 %) scales both.

## Room

synthkit's `dsp::Reverb` (API.md §8b) after the radiation: **Room** (mix, default 0: the dry,
close-miked piano the recordings are), **Space** (Room, Chamber, Hall, Cathedral, Plate) and
**Decay**. In a multi with the shared room on, the piano plays into it instead.

## Pedals and the free strings (`src/model/FreeStrings.h`, `tools/check_pedal.py`)

**The strings no hammer struck.** With their dampers lifted they ring in sympathy, driven by the bridge
(KB §5.3, §10.11). Every key's unison is in a bank run in the synth's global processing: its strings
apart in tuning and inharmonicity as a struck unison's are (`kUnisonPattern`, `kBPattern`), every
partial to 5 kHz (to n = 200: a treble note's partners are the bass's high partials), each string on
its own to partial 12 and the unison as one above. The bridge's velocity at a key, v = G F (the
conductance times every string's force there, the bank's own included), drives partial n exactly as
the unison's strings drive each other, c_n / κ_n = 1 / (π n (1 + B n²)); nothing new is fitted. Keys
with a voice are skipped (their strings are the voice's). Damped by each key's own damper × (1 −
depth)², the half pedal included; the keys above F♯6 (no dampers) are always free.

The bank steps at a quarter of the sample rate (12 kHz at 48: its partials stop at 5 kHz), the voices'
forces averaged over each step, its own interpolated back. Every string at a node drains through the
same bridge, and together they load it heavily (the conductance times the sum of every partial's
coupling there): stepped explicitly at that rate they diverge, so the bridge's velocity at each step's
end is solved with them, implicitly ((I + G C) v = G (F + A) over the six bridge nodes): stable and
passive at any step. The bank's share of the bridge's velocity is kept by sample time, between its
exact values at each step's two ends, for the struck strings.

**Both ways.** The struck strings feel the bridge's motion from every other string too (the bank's
return included, their own share out: their own coupling is PianoString's). The voices render a block
before the global processing does, so they get it 32 samples late, each partial's drive turned forward
by e^{iωD}: exact for what lies near a partial's frequency, which is all a mode responds to, and fixed
in time so renders don't depend on the host's block size. (36 samples: the free strings' share of it is
done by then.)

**The pedal's own knock** (KB §10.15): a half-sine force (6 ms: 63–125 Hz) into the bridge along its
length when the damper rail lifts and when it lands, its momenta calibrated to the KB's levels against
the synth's own soft notes (press −10.5 dB, release −2.5 dB re their median peak; `check_pedal.py
--knock`). Unfitted, the press then sets the free strings ringing and that fades at **14.9 dB/s** (KB:
9–27, median 14); the release lands every damper and leaves nothing (≈ 60 dB/s).

**Una corda** (CC67, the Soft button): the action shifted, the hammer misses one string of each two-
and three-string unison; that string rings only by sympathy. 1.3 dB softer and a little duller at C4.

**Against the VCSL Steinway B** (`check_pedal.py`: the key held and the pedal up, against the key let go
into the pedal; both through `piano_partials.py`, partials to 16; the VCSL side from its own sets the
same way):

| Keys | aftersound lasts, pedal down / up: VCSL / synth | first 20 dB, down / up: VCSL / synth | two-stage share, up → down: VCSL / synth |
|---|---|---|---|
| A0–G♯2 | 0.99 / 1.44 | 0.77 / 1.00 | 0.72 → 0.72 / 0.60 → 0.67 |
| A2–G♯3 | 0.98 / 1.03 | 0.91 / 1.05 | 0.87 → 0.94 / 0.62 → 0.69 |
| A3–G♯5 | **1.41** / 1.07 | 1.04 / 0.97 | 0.71 → 0.93 / 0.56 → 0.50 |
| A5–C8 | **1.62** / 0.91 | 1.06 / 0.99 | 0.47 → 0.77 / 0.73 → 0.67 |

The octave partners ring clearly (a C4 into the pedal: C5's strings at −5 dB re the note's peak), but
the middle's and treble's aftersound doesn't lengthen as VCSL's does, and the bass's lengthens where
VCSL's doesn't. Neither every partial on separate strings nor partials to 5 kHz moved the middle or the
treble: a struck partial meets few free partials within the coupling's ≈ 0.5 Hz, so most answer
weakly. Open (PLAN.md).

**The damper's residual**, looked for again: a released C4's partials 1–4 are gone by 0.6 s; with the
pedal up the only free strings are above F♯6, far from its partials. Still open: the duplex segments
(the unspeaking lengths beyond the bridge, KB §5.3) are the candidate left.

## Judged by ear (milestone 12; `tools/listen/`, `tools/data/listen/`)

Three blind MUSHRA tests by the owner (`tools/listen/make_cross_test.py`; ratings and distances, no
audio, in `tools/data/listen/`), each version at its reference's early level and with its own
recordings' background:

1. **Both pianos against their own recordings** (16 notes): 10d6/piano 98.8 against its recordings'
   99.8 (not told apart); piano-model main 66.5, its milestone-7 build 77.4; the anchor 44.
2. **A follow-up** (14 Iowa notes, milestone 7 / main / a candidate): milestone 7 73.9, main 62.7, the
   candidate (quiet notes not cut short; the scatter only below 1.5 kHz) 62.1. The owner's ratings
   of the 8 repeated notes agree with the first test's (r 0.96 for milestone 7, 0.81 for main); the
   distance's ordering of the builds doesn't (rank correlation +0.07, 23 of 39 pairs).
3. **A bisect** (10 notes, milestones 7–10 and main): over 8 middle and treble notes milestone 7
   75.5, 8 73.8, 9 63.9, 10 63.4, main 57.0; over the 2 bass notes (E2 mf, C3 ff) 38.5, 36.5, 50.0,
   52.5, 50.5. Milestone 9's scatter cost the middle ≈ 10 points and gained the bass ≈ 13;
   milestone 11 cost ≈ 6; milestones 8 and 10 ≈ neutral.

What changed for it:
- **The scatter only for the bass** (`scatterShare`): a voice's sound goes through the smooth board's
  all-pass in proportion, all of it to F3, half at F♯3, none from G3 (the board takes a direct and a
  scattered input). The attack's roughness stays near Iowa's (1.6× over C3–C4; E3 0.06–0.07 against
  0.07–0.08 asper). Without it E3 and F3 buzz (0.3 against 0.05–0.08) while G3 up is near Iowa's; a
  crossfade over E3–A3 left G3 pp 40 % scattered, and the owner rated it 52 against milestone 7's 94.

The owner's confirmation (6 notes, milestone 7 / main / the PR with the E3–A3 crossfade): C4 ff 71 /
– / 70, F4 ff 65 / 58 / 64, B♭4 pp 80 / 46 / 78, F5 ff 100 / 88 / 82 (the hidden recording rated 76:
an unreliable trial), G3 pp 94 / 52 / 52 (then moved out of the crossfade), C3 ff 43 / 58 / 58.
- **The fitted voicing removed** (above).
- **Quiet notes not cut short**: a partial was culled below 1 mN at the bridge and a voice ended
  below −94 dBFS, both absolute, so a quiet note met them early (G♯6 pp, peaking at −64 dBFS, was
  silent by 1.25 s; the test, at its reference's level, heard it cut). Now both are output levels,
  through the key's own gain: a partial culled at −105 dBFS, a voice done at −100.

Found, not fixed: the treble's pp is still weak against its mf (Iowa's step pp → mf 12–20 dB, the
synth's strings 22–33 dB, G♯6's fundamental 37 dB): at 0.44 m/s the felt stays on a G♯6 string for
1.4 ms, more than two periods, where KB §3.2 has the hammer thrown off by its first reflection; the
treble hammer above the fitted keys (E5) is next. And the attack stands ≈ 5 dB less above the
following tone than Iowa's (C4, A♯3, G4: Iowa 9–10 dB from the first 100 ms to 0.3–0.6 s), as at
milestone 7.

## Phantom partials: the string's stretching (milestone 7, `tools/check_phantoms.py`)

A struck string lengthens as it bends, so its tension rises by (EA / 2L) ∫ y'² dx, which for the modes
is EA π² / (4 L²) Σ n² q_n² (KB §2.5). The sum is quadratic in the motion, so it holds components at
exactly 2 f_n (and f_m ± f_n): the bass's *phantom partials*, which sit beside the inharmonic partial
2n rather than on it, and grow as the square of the amplitude (12 dB per 6 dB of blow). Its slow part
(the bridge's steady load) is high-passed at 20 Hz; it doesn't radiate.

The synth computes it per sample for every key below C5, over both polarisations and every string of
the unison, inside the step that already loops over the partials, and adds its bridge force to the
string's. EA is set by the first longitudinal mode at 15 × f0 (KB §2.5: 12.7–20; E1 14.6), so EA = 15²
T; the speaking length is a nominal grand's (0.62 m at C4, foreshortened to 1.65 m at A0). The one
free number is how much of the tension change reaches the bridge as a vertical force
(`kPhantomBridge`), fitted by `tools/check_phantoms.py --write` so the phantoms' median level re
partial 2n over pp/mf/ff matches Iowa's. It came out **1.7** at milestone 7: more than the whole
change, so the plain stretching undershot; with the longitudinal modes' resonance in (milestone 10,
below) it is **0.45**, a share a real bridge can pass.

The check renders Iowa's bass keys (those `piano_partials.py` counts phantoms on, below 220 Hz), adds
white noise as far below each render's peak as the recording's floor is below its own, and runs the
same analysis. Over all 35 keys:

| dynamic | phantoms: Iowa / synth (median count) | level re partial 2n, dB: Iowa / synth |
|---|---|---|
| pp | 1.0 / 0.0 | −12.2 / −21.9 |
| mf | 7.0 / 4.0 | −19.0 / −17.3 |
| ff | 12.5 / 11.0 | −13.7 / −12.8 |

Before: 0 / 1.5 / 2.5 phantoms, 35–49 dB down (on 18 keys). mf and ff now match in level; the count
stays a little low (the count needs each line 10 dB clear of the local floor, so it's sensitive to
the noise the render is given). **pp** is the open one: Iowa's quiet bass phantoms are as strong
relative to their partials as its loud ones, which a quadratic stretching can't give (it is 12 dB
weaker per 6 dB of blow). Iowa's bass pp recordings are also the score's outliers (their yardstick is
10–40× the rest), so their lines may be partly the room's; not chased. The perceptual score is
unchanged (49.7 % → 49.7 % as played over every key and dynamic, `tools/data/score_m7.json`), and the
physics checks confirm the 2 f_1 line (40 dB above f_2 on a stiff test string) and the square law.
(Milestone 10's figures, with the longitudinal modes: pp 1.0 / 0.0, −12.2 / −16.7; mf 7.0 / 4.0,
−19.0 / −20.4; ff 12.5 / 13.0, −13.7 / −13.2 dB. The pp level closer by 5 dB.)

## The longitudinal modes (milestone 10; `tools/check_attack.py`)

The stretching above is quasi-static: the tension rises along the whole string at once. In fact it
drives the string's longitudinal modes (KB §2.5; Bank & Sujbert 2005): the force along the string,
(ES/2) ∂x(y_x²), projected on longitudinal mode k (sin kπx/L) gathers the partial pairs n, n + k and
n, k − n, S_k = 2 Σ u_n u_{n+k} + Σ_{n<k} u_n u_{k−n} with u_n = n y_n (both polarisations, each string;
a unison's longitudinal modes share a frequency, so one resonator per k takes them all). Mode k's
bridge force, quasi-statically, is −(−1)^k P S_k (P the stretching's constant, the same bridge share);
so only each mode's departure from that is added: a resonator at k·f_L (f_L = 15 f0, KB §2.5) driven
to it, and its difference to the bridge. Below f_L that is ≈ 0 and the phantoms stay the stretching's;
at the blow the tension's sudden rise rings the modes for tens of ms, as the square of the blow;
near f_L the strings' own sum and difference tones keep driving them (KB's formant-like colour).
Every key below C5, the modes up to 5 kHz (8 at most: A0's 412 Hz to 3.3 kHz, C3's 1.96 and 3.9 kHz).

- **Fitted**: the shared bridge share against Iowa's phantoms (check_phantoms.py: 1.7 → 0.45), then
  the modes' Q against how the attack's tone changes from pp to ff (check_attack.py: Q 10–80 all
  land within ≈ 1 dB, so Q isn't pinned; 40 kept).
- **The physics checks**: the modes ring at f_L, 22 dB above 0.3 f_L; twice the blow, the note up
  6.1 dB and the ring up 12.2.
- **Cost**: partials 1–24 drive them (the products u_n u_{n+k} fall as 1/n²), computed every third
  sample (16 kHz: the modes stop at 5 kHz) with all lags in one pass, and stopped once their drive is
  60 dB under its peak (the strings 30 dB down: inaudible, as a partial is culled). On one (slower,
  noisy) machine, best of three, main against the branch, over two sessions: the demo 0–7 % slower
  (6.8–7.1× realtime), the pedalled glissando 5–12 % (1.6–1.8× → 1.45–1.65×).
- **Roughness** unchanged (attack median 1.0× Iowa's); score better on 171 of 249 cases, the median
  52.9 → 52.7 % (`tools/data/score_m10.json`), the worst case +1.1.

**What they don't do**: close the attack's brightening. `check_attack.py` (each key's first 80 ms,
energy share per octave, ff less pp, Iowa against the synth) before and after, at 1–4 kHz:

| keys | 1–2 kHz: Iowa / before / after | 2–4 kHz: Iowa / before / after |
|---|---|---|
| A0–E2 | +25 / +20 / +21 | +28 / +21 / +24 |
| F2–E3 | +22 / +21 / +21 | +30 / +33 / +33 |
| F3–E4 | +14 / +7 / +6 | +29 / +29 / +29 |
| F4–C6 | +15 / +14 / +14 | +17 / +20 / +20 |

(4–8 kHz isn't comparable: Iowa's pp there is its noise floor.) With the bridge share free, the
stretching at 1.7 brought the bass's 1–4 kHz within 1 dB, but put the phantoms 7 dB too loud: the
phantoms are the measurement that pins the share, so it stays at 0.45, and the bass's attack stays
≈ 4 dB short of Iowa's brightening, F3–E4's 1–2 kHz 8 dB. Found on the way: in F3–E4 the attack's
share below 125 Hz grows 11–16 dB from pp to ff where Iowa's grows ≈ 1: the **key's knock** (with
key noise off, −4 to −7); its 0.5 ms pulse is fitted on the treble's attacks (fit_knock.py) and in
the tenor its low end comes through. And the stretching's slow part (the strike's step, the
envelope) is now high-passed at f0 / 2, not 20 Hz: no measurable change, but a slow load isn't
something the board radiates.

## Output

Two microphones (left over the bass strings, right over the treble). The voices send their bridge
force × the key's path gain into the board; the board's velocity at each microphone (m/s) through
the radiation filter, × 3.04 to full scale (`kOutGain`, the median key as loud as milestone 3's).
The board's mean value differs between the two points by ≈ ±3 dB per drive point, so each key sits
a little to one side; Iowa's mics differ by up to ±15 dB on single keys with no consistent split
(KB §6), which a point on a generated board can't reproduce.

## The score (`tools/score.py`)

How different the synth sounds from the Iowa recordings, per key and dynamic, by 10d6/piano's ear
model (`tools/measure/perceptual.py`, validated there against the owner's ears; its functions are
copied unchanged): a gammatone filterbank at one band per ERB, specific loudness with the threshold of
hearing, the recordings' own room noise added under the synth, and the audible difference (less
≈ 1 dB) over the recording's loudness, in %, in three windows: attack (0–80 ms), early (80–500 ms),
sustain (0.5–3 s). Recordings aligned to their onset; the synth at velocity 30 / 64 / 110, mono on
both channels, one playback gain for everything (its median early level at mf on the recordings').

Two scores: **as played** (the balance across keys and dynamics counts) and **level-matched** (the
synth at each recording's own early level: timbre and decay only). The yardstick is the recording
against itself one dynamic away, level-matched: how different two takes of the same piano sound.
Iowa's dynamics are ≈ 10 dB apart, so unmatched that step would mostly measure the level.

**Milestone 5's second part, the felt layer** (`tools/data/score_m5b.json`, the baseline for
`--compare`), against the first part: 50.2 → **49.7 %** as played, 49.3 → **48.2 %** level-matched,
better on 128 of 249. The middle's attack is no longer loud in its mid band (C3–B4: +12 → +2 %,
"tinny"); C5–B6 gains 3 points (57.3 → 54.4 % level-matched); the bass and C3–B4 lose ≈ 1 (40.4,
42.4 %), the change of tone with dynamics' cost.

**Milestone 5's first part** (`tools/data/score_m5.json`) against milestone 4: 47.6 → **50.2 %** as
played, 45.8 → **49.3 %** level-matched, better on 81 of 249. The sustain's missing energy is back
(the signed mid band in the sustain window: A0–B2 −17 → −8 %, C3–B4 −22 → −3 %, its low band −17 →
−7 %), but the distance per band got larger, most in C3–B4 (level-matched 37.1 → 41.7 %): the energy
matches while the detail, the beating and the partial-to-partial decay, differs more. Left for the owner's
ears, which are what the ear model stands in for.

Milestone 4, all 83 keys Iowa has at all three dynamics (`tools/data/score_m4.json`, the baseline
for `--compare`; milestone 3's is `score_m3.json`), each microphone against Iowa's own:

| Keys | n | score as played (attack / early / sustain), % | level error, dB | level-matched | yardstick | level-matched closer than the yardstick |
|---|---|---|---|---|---|---|
| A0–B2 | 69 | 39.5 (40 / 34 / 47) | +0.5 | 38.8 | 27.0 | 16 / 69 |
| C3–B4 | 72 | 37.6 (33 / 30 / 52) | −0.9 | 37.1 | 18.7 | 6 / 72 |
| C5–B6 | 72 | 59.4 (61 / 54 / 63) | −0.8 | 56.6 | 27.4 | 3 / 72 |
| C7–C8 | 36 | 82.1 (83 / 71 / 91) | −5.1 | 82.0 | 45.5 | 11 / 36 |
| all, pp | 83 | 63.4 | −1.7 | 58.0 | 48.3 | 27 / 83 |
| all, mf | 83 | 45.0 | +0.1 | 43.1 | 25.4 | 5 / 83 |
| all, ff | 83 | 38.3 | −0.8 | 37.9 | 20.9 | 4 / 83 |
| **all** | 249 | **47.6** | −0.7 | **45.8** | **27.8** | 36 / 249 |

Against milestone 3 (48.3 / 46.4 %): better on 118 of 249 cases.

- **The balance across the keyboard is now the recordings'**: each register's level within ≈ 1 dB
  from A0 to B6 (milestone 3: −2.3 to +1.0), the top octave's −10.5 dB halved to −5.1 (better on 32 of
  36 cases there). The bass's low region, 10 % too loud early at milestone 3, is at +3 %.
- **Timbre and decay barely moved** (level-matched within ≈ 1.5 points per register). The milestone's
  aim, better in every register, isn't met. The reason is the path's finding above: what's left is at
  the source (the treble hammer's brightness, the strike point), not between the strings and the
  microphones. C5–B6's mid frequencies are 12 % too loud early: the treble's partials 2–8.
- **The top octave's mid frequencies are still ≈ 50 % short**: its fundamentals (1–4 kHz) against
  overtones that are too strong for the per-key gain to raise them without the whole key going loud.
- **The variants** (every third key, level-matched): the resonant board at 2–15 % loss 51.3–52.3 %
  against the smooth board's 46.7 % (above); the knocks off or on, within 0.6 points of each other.
- Milestone 3: 48.3 % as played, 46.4 % level-matched; its middle the closest (≈ 2× the yardstick),
  the top 10.5 dB too quiet. Against milestone 2 it was better on 169 of 249 cases. (B♭2 pp is an
  outlier throughout: that Iowa take is ≈ 8 dB softer than its neighbours, and even the yardstick reads
  125 %.)

## How it was checked

- **`./build/piano_model_physics`** (CI): modes at the stiff string's frequencies; the strike against
  hammer_fit.py's golden values; a plain spring's spectrum the same at every speed; the exact
  speed/stiffness trade; felt brightening (+11 dB per octave of partial number from 0.5 to 4 m/s); the
  near-rigid contact exponent −(p−1)/(p+1); convergence (192 against 768 kHz: 0.02 dB); the same strike
  at 44.1, 48 and 96 kHz (0.005 dB); energy (hammer in = string + rebound, 10⁻¹⁰); free decay at
  b1 + b3 ω² and the damper's added rate (10⁻¹¹); 20 restrikes 90 ms apart; the bridge: 1–3 tuned
  strings decay at b1 + N c G (10⁻⁵), a detuned pair's aftersound at the 2 × 2 system's eigenvalue
  (0.440 /s), a passive bridge never adds energy and without it energy stays (10⁻¹²), a tilted, uneven
  blow keeps energy (10⁻¹⁰), the reactance shifts the summed motion by −N c X exactly and keeps
  energy, the cross term hands a single string's vertical motion to the horizontal; a damper's rate per
  polarisation (exact); the tables' dampers (to F♯6, 1–40 /s, landing 3–40 ms); and the tables' hammer on
  all 88 keys: contacts 0.3–6 ms, shorter at mf and ff than pp, register medians within ×1.6 of
  KB §10.12, under 1 ms at ff in the top octave; the strike points within 1/12–1/7. The board: its
  lowest mode, modal density and loss factors in range, its mean mobility at the bridges (1.6 × 10⁻³
  s/kg against Ege's 1.3), an impulse's ring falling (passive, −62 dB in 1 s), every key's share of
  the mean-value band in range; the radiation filter's gain as the fit models it (to 0.000 dB).
- **`tools/check_tone.py`**: the change of tone with dynamics as the synth plays it (its velocity
  curve, not the fit's per-key speeds) against the Iowa recordings, key by key:

  | Keys | n | RMS (dB): one level per dynamic / synth | partials 1–4, pp → ff (dB): recording / synth |
  |---|---|---|---|
  | A0–B1 | 11 | 5.82 / 3.39 | 17.6 / 18.2 |
  | C2–B2 | 12 | 6.14 / 3.89 | 19.9 / 18.7 |
  | C3–B3 | 12 | 5.81 / 3.32 | 22.8 / 20.8 |
  | C4–B4 | 12 | 5.46 / 3.39 | 31.9 / 27.8 |
  | all | 49 | 5.71 / 3.59 | 22.6 / 19.4 |

  The synth is closer than a free level per dynamic on 42 of 49 keys. Part of what's left is the
  pianist: the recordings' "pp" isn't the same speed on every key.
- **`tools/check_decay.py`**: the two-stage decay and beating through the synth, measured by
  instrument-research's own `piano_partials.py` (above).
- **`tools/fit_damper.py`**: the damper against the VCSL Steinway B's release samples (above).
- **`tools/measure_path.py`** and **`tools/fit_path.py`**: the path from the strings to the
  microphones, measured through the synth and fitted (above); a re-measure after the fit confirms it.
- **`tools/fit_knock.py`**: the knock's level and exponent (it converges to within the keys' spread),
  and the release's knock against VCSL.
- **`tools/fit_strike.py`**: the strike point from Iowa's missing partials (measured, not applied).
- **`tools/check_pedal.py`**: the sustain pedal against the VCSL Steinway B's pedal-up and pedal-down
  sets; `--knock` the pedal's own knock against KB §10.15 (above). Physics tests: a bridge force at A4
  rings the free A4 and A3's partial 2, not B♭4; they decay once it stops; the dampers silence them.
- **`tools/score.py`**: the perceptual score on every key (above).
- **synthkit's checks** (`--check`), random playing (`stress.py`, keys up to F♯6), a sanitizer build,
  the browser against native (−69.3 dB), and spectrograms of the renders against the recordings.

## Speed

One core, native (what the plugin runs): **2.5× on a pedalled glissando over all 88 keys**
(`tests/glissando-pedal.json`, the worst case for the voices), above the 2× target (PLAN.md §6); 10× on
`tests/demo.json` and 12.5× on one note let go into the pedal (the free strings' worst case: 87 keys'
≈ 4 300 partials, stepped at a quarter rate; at the full rate it was 6.2×, and the demo 6×). Milestone 5
measured 3.0× on the glissando and 23× on the demo: the free strings and the bridge's two-way drive
(≈ a sixth of the demo's time). The free strings stop being computed once a damped key's are at rest. The strings' modes are laid out by component across partials (one array per
component and coefficient), so each step is a loop over partials with no dependence between them, which
the compiler vectorises; each partial's output goes to a scratch array summed in order, and the loop
stops at the highest partial still sounding. Partials below ≈ −114 dBFS are culled, and an undamped
string doesn't pay for the damper's factors (a compile-time variant of the step).

Milestone 7's stretching (below C5) costs ≈ 5 % on the demo (≈ 9.0× → 8.5× on the machine of that
session, which measured the milestone-6 build at 9×, not 10×); `--check` 12×, the glissando 2×.

In the browser (a demo, not a target; PLAN.md §1), Chromium, WebAssembly SIMD on: 1.5× on the demo (it
uses the pedal; 1.0× with the free strings at the full rate).
