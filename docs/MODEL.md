# How the piano is modelled

What is in the synth today, where every number comes from, and how it was checked. The plan for
what comes next is [`PLAN.md`](PLAN.md). "KB" is instrument-research's
[`docs/piano/piano_physical_modeling_kb.md`](https://github.com/10d6/instrument-research/blob/main/docs/piano/piano_physical_modeling_kb.md);
"Iowa" is the University of Iowa MIS Steinway B it measures (KB §10).

*Milestone 3 (December 2026): each key's 1–3 strings in two polarisations, coupled through the bridge, struck by a felt hammer and stopped by its measured damper; scored against every Iowa key.*

## Signal path

```
key velocity ─► hammer speed ─► mass on a power-law felt ─► 1–3 strings × 2 polarisations (modes)
                                  (oversampled while near     │   ▲
                                   the strings; uneven,        ▼   │ bridge admittance G + iX:
                                   slightly tilted blow)     bridge ┘ drains the strings' summed motion
                                                  dampers: + one loss on every mode after key-up
                                                               │
                                                     bridge's vertical motion ─► output
```

Not yet: the measured dampers (milestone 3), soundboard, radiation and stereo (4), pedal resonance
(5), phantom partials (6).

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
| unison spread | **0.23–0.33 cents RMS** | a seeded zero-mean pattern per key (`kUnisonPattern`) |
| polarisation split | **X_h = −0.12 G_v**, with X_v: N c (X_v − X_h) = 0.79 N c G_v | the same rad/s on every partial |
| bridge, horizontal / vertical conductance | **0.13** | |
| bridge, cross term | **0.29 × G_v** (0.81 of the passive limit √(G_v G_h)) | |
| bridge reactance | **X_v = 0.67 G_v** (spring-like) | |
| bridge conductance, re measured | **× 0.80** (A0), **0.80** (C4), **1.13** (C7) | log-interpolated |
| the blow's tilt | **3.6 %** of its force horizontal | |
| felt unevenness between a unison's strings | **6.3 %** RMS | a seeded pattern per key (`kStrikePattern`) |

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

### Against the recordings

Every other key B♭0–G7, ff, rendered **through the synth** (velocity 110, key held), scaled to the
Iowa recording's peak, with white noise at its measured floor, and measured by instrument-research's
`piano_partials.py`, unmodified (`tools/check_decay.py`); medians over the same keys and partials
(n ≤ 40):

| Keys | partials (Iowa / synth) | two-stage | drop before the knee (dB) | knee (s) | prompt (dB/s) | aftersound (dB/s) | first 20 dB, every partial (dB/s) | beats, partials 1–4 (Hz) |
|---|---|---|---|---|---|---|---|---|
| A0–A♭3 | 783 / 616 | 0.51 / 0.66 | 20.2 / 20.5 | 1.73 / 1.16 | −11.9 / −17.5 | −2.9 / −3.1 | −7.1 / −7.6 | 0.16 / 0.28 |
| A3–A♭5 | 244 / 147 | 0.44 / 0.69 | 21.9 / 22.4 | 0.48 / 0.45 | −49.3 / −46.0 | −8.4 / −9.5 | −36.1 / −43.2 | 0.44 / 0.45 |
| A5–C8 | 57 / 45 | 0.37 / 0.67 | 27.4 / 26.9 | 0.41 / 0.41 | −56.6 / −58.9 | −15.6 / −15.9 | −60.6 / −70.4 | 0.64 / 0.49 |

(Milestone 2, partials to n = 16: bass prompt −15.1 against −11.3, aftersound −3.0 against −1.6, and
the bass's upper partials dying within 2–3 s.) The bass's energy now lasts as the recordings': its
partials' first 20 dB and its aftersound match. What's still off:

- **The bass's prompt is steeper** (−17.5 against −11.9 dB/s) on the partials that have one, and its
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

Hammer speed = 4 m/s × (velocity / 110)^1.7, so velocity 30 strikes at 0.44 m/s, 64 at 1.6 and 110
at 4: the Iowa fit's median pp, mf and ff (0.41, 1.58, 4). Velocity 127 is 5.1 m/s; the slowest blow
is 0.05 m/s.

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
bridge drives (milestones 4–5); `tools/data/damper_fit.json` keeps the reasoning. The key's and
damper's own noise needs the soundboard to radiate through, so it moves to milestone 4.

## Output

The bridge's vertical motion (as a force) × 0.002 per newton: an ff C4 peaks near −16 dBFS, all 88
keys under the pedal near −9 dBFS. Without a soundboard and radiation (milestone 4) the balance
across the keyboard is the bridge's, not the recording's (peaks are set by the strike, so the bridge
changed them by < 0.5 dB):

| Key | Peak dBFS: pp / mf / ff | ff − pp | Iowa ff − pp (KB §10.5) |
|---|---|---|---|
| A0 | −42.1 / −30.1 / −21.0 | 21.1 | 21.8 (A0–A♭1) |
| A2 | −38.3 / −24.5 / −15.1 | 23.2 | 22.8 (A2–A♭3) |
| A4 | −43.8 / −27.1 / −16.2 | 27.5 | 23.9 (A4–A♭5) |
| A6 | −52.1 / −34.2 / −22.1 | 30.0 | 31.3 (A5–A♭6) |

The step from pp to ff comes out of the felt as the recordings have it. The loudest register is
A2–A3 here and A4–A♭5 in the recordings; radiation is what's missing.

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

Milestone 3, all 83 keys Iowa has at all three dynamics (`tools/data/score_m3.json`, the baseline
for `--compare`):

| Keys | n | score as played (attack / early / sustain), % | level error, dB | level-matched | yardstick | level-matched closer than the yardstick |
|---|---|---|---|---|---|---|
| A0–B2 | 69 | 38.6 (38 / 34 / 45) | +1.0 | 37.1 | 27.0 | 20 / 69 |
| C3–B4 | 72 | 36.9 (33 / 28 / 49) | +0.2 | 35.7 | 18.7 | 9 / 72 |
| C5–B6 | 72 | 57.9 (57 / 51 / 60) | −2.3 | 55.4 | 27.4 | 2 / 72 |
| C7–C8 | 36 | 85.0 (83 / 78 / 94) | −10.5 | 83.0 | 45.5 | 11 / 36 |
| all, pp | 83 | 62.5 | −2.0 | 54.7 | 48.3 | 33 / 83 |
| all, mf | 83 | 43.9 | +0.5 | 41.5 | 25.4 | 5 / 83 |
| all, ff | 83 | 38.0 | −0.7 | 37.1 | 20.9 | 4 / 83 |
| **all** | 249 | **48.3** | −0.4 | **46.4** | **27.8** | 42 / 249 |

- **The middle (C3–B4) is the closest**, ≈ 2× the yardstick; the bass close behind. The balance
  across the keyboard is right to ≈ 1 dB from A0 to B4, from the bridge force alone.
- **The top is the furthest**: C7–C8 10.5 dB too quiet (its mid frequencies, 0.5–4 kHz, 54 % of the
  recording's loudness short in the early window) and C5–B6 55 %: no soundboard or radiation yet
  (milestone 4's job; 10d6/piano found the body's ring is what keeps high notes from sounding like
  bells).
- Against milestone 2 (the same tool): better on 169 of 249 cases, worse on 78; the middle's sustain
  window gained most (55.8 → 48.7 %). The held 3 s the score listens to don't include a release, so
  the dampers don't show in it. (B♭2 pp is an outlier in both: that Iowa take is ≈ 8 dB softer than
  its neighbours, and even the yardstick reads 125 %.)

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
  KB §10.12, under 1 ms at ff in the top octave.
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
- **`tools/score.py`**: the perceptual score on every key (above).
- **synthkit's checks** (`--check`), random playing (`stress.py`, keys up to F♯6), a sanitizer build,
  the browser against native (−74.4 dB), and spectrograms of the renders against the recordings.

## Speed

One core, native (what the plugin runs), milestone 3: ≈ 10× realtime over the checks, 11× on
`tests/demo.json`, **1.3–1.4× on a pedalled glissando over all 88 keys** (`tests/glissando-pedal.json`,
the worst case): **below the 2× target** (PLAN.md §6). Milestone 2's build measures 1.6–1.9× on the
same machine today (1.9–2.0 when first measured), so ≈ 20–25 % of the drop is milestone 3's: the bass's
partials now ring as long as the recordings' (more of them alive at once under the pedal) and the
second reactive step. An undamped string doesn't pay for the damper's factors (a compile-time
variant of the step). A higher cull floor (≈ −104 dBFS) buys ≈ 20 % at −63 dB re peak in the render:
not enough, and not taken. The fix is structural (the modes laid out so the compiler vectorises
across partials): the next PR, before the soundboard adds its own cost. A profile puts ≈ 80 % of the
time in the free-running modes and ≈ 1.4 % in the oversampled strikes.

In the browser (a demo, not a target; PLAN.md §1), Chromium, WebAssembly SIMD on: 2.8× on the demo.
