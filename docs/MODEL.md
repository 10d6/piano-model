# How the piano is modelled

What is in the synth today, where every number comes from, and how it was checked. The plan for
what comes next is [`PLAN.md`](PLAN.md). "KB" is instrument-research's
[`docs/piano/piano_physical_modeling_kb.md`](https://github.com/10d6/instrument-research/blob/main/docs/piano/piano_physical_modeling_kb.md);
"Iowa" is the University of Iowa MIS Steinway B it measures (KB §10).

*Milestone 1 (December 2026): one string per key, struck by a felt hammer.*

## Signal path

```
key velocity ─► hammer speed ─► mass on a power-law felt ─► one string's modes (stiff, lossy)
                                  (oversampled while near the string)        │
                                                  dampers: + one loss on every mode after key-up
                                                                             ▼
                                                              force on the bridge ─► output
```

Not yet: the unison's strings and the two polarisations coupled through the bridge (milestone 2:
two-stage decay and beating), the measured dampers (3), soundboard, radiation and stereo (4),
pedal resonance (5), phantom partials (6).

## The string (`src/model/PianoString.h`)

Each key is a stiff, lossy string as its transverse modes, f_n = n f0 √(1 + B n²), every mode up to
16 kHz (and below 0.45 × the sample rate). Each mode decays at σ_n = b1 + b3 (2π f_n)² and is one
exact damped rotation per sample. The output is the force the string puts on the bridge at a hinged
end, F = Σ T (nπ/L) q_n cos(nπ), with T/L = 4 f0² M_s.

## The hammer

A mass on a felt whose force is F = K δ^p while it's compressed, meeting the string at 0.12 of its
length. While the hammer is near the string, hammer and modes are integrated together at ≥ 192 kHz
(4 sub-steps per sample at 48 kHz) with hammer_fit.py's split step: half a force kick, each mode's
exact rotation, half a kick. The felt's stiffness is carried as `a`, its force per unit hammer mass at
0.5 mm, so p and the stiffness don't trade. A key struck again while it rings strikes the moving
string.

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
| b1, b3 | `b1_s20_mf`, `b3_s20_mf`: the first 20 dB at mf | the whole decay, bridge included, until milestone 2 splits it. Outside the measured keys b1 follows the fitted trend 0.031 f0^0.59 /s (KB: 0.032 f0^0.58) and b3 holds its edge value |
| hammer p, a, mass, string mass | the hammer fit; masses from the literature | above |

## Velocity

Hammer speed = 4 m/s × (velocity / 110)^1.7, so velocity 30 strikes at 0.44 m/s, 64 at 1.6 and 110
at 4: the Iowa fit's median pp, mf and ff (0.41, 1.58, 4). Velocity 127 is 5.1 m/s; the slowest blow
is 0.05 m/s.

## Dampers (interim)

After key-up (and with the pedal up), once 30 ms (A0) to 10 ms (F♯6) have passed, every mode gets the
same added loss σ_d = 14 /s × (f0 / 100 Hz)^0.15, with no change of frequency: the kind of damper
KB §10.14 finds (one broadband rate per key; a point contact is rejected). The pedal's depth lifts it
partly: σ_d × (1 − depth)², a physical half pedal. Keys above F♯6 have no dampers and ring on. The
measured per-key values, the damper's residual ring and its noise come in milestone 3.

## Output

The bridge force × 0.002 per newton: an ff C4 peaks near −16 dBFS, all 88 keys under the pedal near
−6 dBFS. Without a soundboard and radiation (milestone 4) the balance across the keyboard is the
bridge force's, not the recording's:

| Key | Peak dBFS: pp / mf / ff | ff − pp | Iowa ff − pp (KB §10.5) |
|---|---|---|---|
| A0 | −42.1 / −30.0 / −20.9 | 21.2 | 21.8 (A0–A♭1) |
| A2 | −37.9 / −24.4 / −15.1 | 22.8 | 22.8 (A2–A♭3) |
| A4 | −43.8 / −27.1 / −16.2 | 27.6 | 23.9 (A4–A♭5) |
| A6 | −52.2 / −34.3 / −22.0 | 30.2 | 31.3 (A5–A♭6) |

The step from pp to ff comes out of the felt as the recordings have it. The loudest register is
A2–A3 here and A4–A♭5 in the recordings; radiation is what's missing.

## How it was checked

- **`./build/piano_model_physics`** (CI): modes at the stiff string's frequencies; the strike against
  hammer_fit.py's golden values; a plain spring's spectrum the same at every speed; the exact
  speed/stiffness trade; felt brightening (+11 dB per octave of partial number from 0.5 to 4 m/s); the
  near-rigid contact exponent −(p−1)/(p+1); convergence (192 against 768 kHz: 0.02 dB); the same strike
  at 44.1, 48 and 96 kHz (0.005 dB); energy (hammer in = string + rebound, 10⁻¹⁰); free decay at
  b1 + b3 ω² and the damper's added rate (10⁻¹¹); 20 restrikes 90 ms apart; and the tables' hammer on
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
- **synthkit's checks** (`--check`), random playing (`stress.py`, keys up to F♯6), a sanitizer build,
  the browser against native (−70.7 dB), and spectrograms of the renders against the recordings.

## Speed

One core, native (what the plugin runs): ≈ 45× realtime over the checks, 330× on a chord, 4–6× on a
pedalled glissando over all 88 keys (`tests/glissando-pedal.json`, the worst case; it varies from run
to run). In the browser (a demo, not a target; PLAN.md §1), Chromium on 6 Dec 2026: 3.7× on the
glissando, 27–30× on `tests/demo.json`. synthkit's opt-in WebAssembly SIMD renders identically and
makes those 5.0–5.5× and 43×; it is off for now (PLAN.md §6 says why).
