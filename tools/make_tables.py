"""
Write src/PianoTables.h: the per-key values the synth plays, from instrument-research's measurements
of the Iowa MIS Steinway B and this repo's hammer fit (tools/fit_hammer.py).

Every column is smoothed along the keyboard with a robust local-linear fit (tricube weights over
+-8 keys, three bisquare iterations), because single keys are noisy (B unresolved above ~G6, loss
fits scattered) and some are missing (no A0). Where a value isn't measured it says so.

  stretch   cents re the piano's own A4, from `cents` (piano_iowa_keys.csv)          [measured]
  B         inharmonicity from partials 2-16 (`B216`, KB §2.2), log-smoothed;
            above the last resolved key, the treble's slope continues                 [measured]
  b1, b3    loss filter sigma = b1 + b3 (2 pi f)^2 over the first 20 dB at mf
            (`b1_s20_mf`, `b3_s20_mf`): the whole decay, bridge included. Milestone 2
            splits it into string and bridge.                                         [measured]
  hammer    p, a (felt force per unit hammer mass at 0.5 mm), r (hammer / strings
            mass): tools/data/hammer_fit.json inside the fitted keys (D♭1-E5), continued
            beyond them along tools/data/hammer_fit_linear.json's slope               [fitted; [T] outside]
  mass      hammer mass, 11 g at A0 to 3.5 g at C8 (Conklin, KB §3.2)               [literature]
  Ms        struck strings' mass = mass / r
  x0        strike point 0.12                                                        [literature]

Usage: python3 -I tools/make_tables.py <instrument-research checkout> [out.h]
License: MIT.
"""
import sys, os, json, csv, math, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KEYS = np.arange(21, 109)
FIT_LO, FIT_HI = 25, 76          # keys the hammer was fitted on (D♭1-E5)


def loess(x, y, at, half=8.0, iters=3):
    """Robust local-linear smoother: tricube weights over +-half, bisquare robustness."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(y)
    x, y = x[ok], y[ok]
    rob = np.ones_like(y)
    for it in range(iters + 1):
        def fit_at(x0):
            h = max(half, np.sort(np.abs(x - x0))[min(len(x) - 1, 5)] + 1e-9)   # at least 6 points
            w = np.clip(1 - (np.abs(x - x0) / h) ** 3, 0, None) ** 3 * rob
            A = np.vstack([np.ones_like(x), x - x0]).T
            W = np.sqrt(w)
            c, *_ = np.linalg.lstsq(A * W[:, None], y * W, rcond=None)
            return c[0]
        if it == iters:
            return np.array([fit_at(a) for a in at])
        fitted = np.array([fit_at(a) for a in x])
        r = y - fitted
        s = np.median(np.abs(r)) + 1e-12
        rob = np.clip(1 - (r / (6 * s)) ** 2, 0, None) ** 2


def rate_curve(midi, v, label):
    """A decay rate per key (1/s): log-smoothed where measured, a robust power law in f0 outside."""
    v = np.where(v > 0, v, np.nan)
    out = np.exp(loess(midi, np.log(v), KEYS))
    ok = np.isfinite(v)
    f0m = 440.0 * 2 ** ((midi - 69) / 12)
    c = np.polyfit(np.log(f0m[ok]), np.log(v[ok]), 1)
    for _ in range(3):                                   # bisquare-robust line
        r_ = np.log(v[ok]) - np.polyval(c, np.log(f0m[ok]))
        w = np.clip(1 - (r_ / (6 * np.median(np.abs(r_)))) ** 2, 0, None) ** 2
        c = np.polyfit(np.log(f0m[ok]), np.log(v[ok]), 1, w=np.sqrt(w))
    lo_k, hi_k = midi[ok].min(), midi[ok].max()
    trend = np.exp(np.polyval(c, np.log(440.0 * 2 ** ((KEYS - 69) / 12))))
    print(f"{label}: {np.exp(c[1]):.4f} f0^{c[0]:.3f} outside keys {lo_k}-{hi_k}")
    return np.where((KEYS < lo_k) | (KEYS > hi_k), trend, out)


def read_keys(research):
    path = os.path.join(research, "data", "struck_string_measurements", "piano_iowa_keys.csv")
    rows = list(csv.DictReader(open(path)))
    def col(name):
        return np.array([float(r[name]) if r[name] not in ("", "nan") else np.nan for r in rows])
    return np.array([int(r["midi"]) for r in rows]), col


def load_unison_fit():
    """tools/data/unison_fit.json (tools/fit_unison.py), or the KB's indications before it exists."""
    path = os.path.join(HERE, "data", "unison_fit.json")
    if os.path.exists(path):
        return json.load(open(path))
    return dict(anchors=[21, 45, 69, 108], cents=[3.3, 1.2, 1.0, 1.0], xh_ratio=0.0, gh_ratio=0.2, gvh_ratio=0.1, x_ratio=0.0, tilt=0.05, uneven=0.1)


def load_damper_fit():
    """tools/data/damper_fit.json (tools/fit_damper.py), or a first guess before it exists."""
    path = os.path.join(HERE, "data", "damper_fit.json")
    if os.path.exists(path):
        return json.load(open(path))
    return dict(v_fraction=1.0, h_fraction=1.0)


def load_path_fit():
    """tools/data/path_fit.json (tools/fit_path.py): the radiation filter and each key's gain from the
    board to the microphones, or no filter before it exists."""
    path = os.path.join(HERE, "data", "path_fit.json")
    if os.path.exists(path):
        return json.load(open(path))
    return dict(hp_hz=0.0, hp_stages=1, shelf_hz=2000.0, shelf_db=0.0, gain_anchors=[21, 108], gain_db=[0.0, 0.0], out_gain=2.0)


def load_strike_fit():
    """tools/data/strike_fit.json (tools/fit_strike.py): the strike point per key, or 0.12 before it exists."""
    path = os.path.join(HERE, "data", "strike_fit.json")
    if os.path.exists(path):
        f = json.load(open(path))
        return np.interp(KEYS, f["anchors"], f["x0"])
    return np.full(len(KEYS), 0.12)


def load_knock_fit():
    """tools/data/knock_fit.json (tools/fit_knock.py): the key's knock, or a first guess before it exists."""
    path = os.path.join(HERE, "data", "knock_fit.json")
    if os.path.exists(path):
        return json.load(open(path))
    return dict(mass=0.05, exp=1.0, tau_ms=0.5, release_tau_ms=2.3)


def damper_measured(research):
    """The VCSL Steinway B's release samples (piano_vcsl_steinway_b_release_notes.csv; median over
    layers per key, smoothed): the damper's fast fall (dB/s, partials 1-6) and its landing after
    key-up (s). The measured `delay_ms` is the time to fall 3 dB, so it includes the first 3 dB of the
    fall itself; the landing is that less 3 dB / the fall rate."""
    path = os.path.join(research, "data", "struck_string_measurements", "piano_vcsl_steinway_b_release_notes.csv")
    rows = list(csv.DictReader(open(path)))
    by = {}
    for r in rows:
        if r["delay_ms_med"] not in ("", "nan") and r["fast_db_s_med"] not in ("", "nan"):
            by.setdefault(int(r["midi"]), []).append((float(r["delay_ms_med"]), -float(r["fast_db_s_med"])))
    m = np.array(sorted(by))
    delay = np.array([np.median([d for d, _ in by[k]]) for k in m])
    fast = np.array([np.median([f for _, f in by[k]]) for k in m])
    fs = np.exp(loess(m, np.log(np.maximum(fast, 1.0)), KEYS, half=8))
    ds = loess(m, delay, KEYS, half=10)
    edge = lambda v: np.where(KEYS < m.min(), v[KEYS == m.min()][0], np.where(KEYS > m.max(), v[KEYS == m.max()][0], v))
    fs, ds = edge(fs), edge(ds)
    landing = np.clip(ds - 3000.0 / fs, 3, 40) / 1000.0
    return fs, landing


def hammer_curves():
    q = json.load(open(os.path.join(HERE, "data", "hammer_fit.json")))["coefficients"]
    lin = json.load(open(os.path.join(HERE, "data", "hammer_fit_linear.json")))["coefficients"]
    def la_quad(t):
        return q["a0"] + q["a1"] * t + q["a2"] * t * t
    t = (KEYS - 60) / 24.0
    tlo, thi = (FIT_LO - 60) / 24.0, (FIT_HI - 60) / 24.0
    la = np.where(t < tlo, la_quad(tlo) + lin["a1"] * (t - tlo),
                  np.where(t > thi, la_quad(thi) + lin["a1"] * (t - thi), la_quad(t)))
    p = q["p0"] + q["p1"] * t
    lr_off = q["r0"] + q["r1"] * t
    return p, np.exp(la), lr_off


def string_length(f0):
    return np.exp(np.interp(np.log(f0), np.log([65.4, 261.6, 2093.0]), np.log([1.23, 0.63, 0.10])))


def ratio_prior(m, f0):
    """hammer_fit.py's start_ratio: literature hammer mass over the strings' (750 N, 1-3 strings)."""
    L = string_length(f0)
    ns = np.where(m >= 41, 3, np.where(m >= 30, 2, 1))
    Ms = ns * 750.0 / (4 * L * f0 * f0)
    mh = (11.0 - 7.5 * (m - 21) / 87) * 1e-3
    return mh / Ms, mh


def main(research, out):
    midi, col = read_keys(research)
    commit = subprocess.run(["git", "-C", research, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()

    # tuning: cents re ET at 440 Hz, then re this piano's own A4
    cents = loess(midi, col("cents"), KEYS)
    cents = cents - cents[KEYS == 69][0]
    # inharmonicity from partials 2-16
    B = np.exp(loess(midi, np.log(col("B216")), KEYS))
    # loss filter at mf (positive b3 only), log-smoothed
    # Losses, split between the strings and the bridge (KB §4.3, §11, next step 4). Per key, ff:
    # the aftersound's loss filter (b1_s2, b3_s2) is the strings' own; the prompt's b1 (b1_s1) less
    # the aftersound's is what N strings moving together lose to the bridge. Smoothed in log inside
    # the measured keys; outside, a robust power law in f0 (b1) or the edge value (b3).
    f0et = 440.0 * 2 ** ((KEYS - 69) / 12)
    # where a key has no loss-filter fit (gaps in the treble, and above B♭6 where too few partials
    # remain), its fundamental's own prompt and aftersound slopes (p1_s1, p1_s2, dB/s) stand in
    def with_p1(b1col, p1col):
        v, p1 = col(b1col), -col(p1col) / 8.686
        return np.where(np.isfinite(v) & (v > 0), v, np.where(p1 > 0, p1, np.nan))
    b1s = rate_curve(midi, with_p1("b1_s2_ff", "p1_s2_ff"), "string b1 (aftersound)")
    b1p = rate_curve(midi, with_p1("b1_s1_ff", "p1_s1_ff"), "prompt b1")
    b3m = col("b3_s2_ff")
    okb = b3m > 0
    b3 = np.exp(loess(midi, np.log(np.where(okb, b3m, np.nan)), KEYS, half=12))
    lo3, hi3 = midi[okb].min(), midi[okb].max()
    b3 = np.where(KEYS < lo3, b3[KEYS == lo3][0], np.where(KEYS > hi3, b3[KEYS == hi3][0], b3))
    bridge = np.maximum(b1p - b1s, 0.05 * b1p)          # 1/s: N strings in step, to the bridge
    # hammer
    f0et = 440.0 * 2 ** ((KEYS - 69) / 12)
    p, a, lr_off = hammer_curves()
    rp, mh = ratio_prior(KEYS, f0et)
    r = rp * np.exp(lr_off)
    Ms = mh / r
    strings = np.where(KEYS >= 41, 3, np.where(KEYS >= 30, 2, 1))   # hammer_fit.py's (and the mass prior's)
    G = bridge / (4 * f0et ** 2 * Ms)                     # s/kg: N c G = bridge rate, c = 4 f0^2 Ms / N
    # each key's unison offsets for a spread of 1 cent: seeded, zero mean, unit RMS (scaled per key)
    rng = np.random.default_rng(20261206)
    pattern = np.zeros((88, 3))
    for i, n in enumerate(strings):
        if n == 1:
            continue
        d = rng.standard_normal(n)
        d -= d.mean()
        pattern[i, :n] = d / np.sqrt(np.mean(d ** 2))
    b_pattern = np.zeros((88, 3))                       # each string's inharmonicity re the key's: seeded (its own seed), zero mean, unit RMS
    rng_b = np.random.default_rng(20261207)
    for i, n in enumerate(strings):
        if n == 1:
            continue
        d = rng_b.standard_normal(n)
        d -= d.mean()
        b_pattern[i, :n] = d / np.sqrt(np.mean(d ** 2))
    strike_pattern = np.zeros((88, 3))                  # each key's felt unevenness per unit: seeded, zero mean, unit RMS
    for i, n in enumerate(strings):
        if n == 1:
            continue
        d = rng.standard_normal(n)
        d -= d.mean()
        strike_pattern[i, :n] = d / np.sqrt(np.mean(d ** 2))
    fit = load_unison_fit()
    # dampers (KB §10.13-10.14): the VCSL Steinway B's, the same model as the Iowa piano; one broadband
    # rate on every mode, up to F#6 (a grand's usual last damped key, KB §5.3)
    # through E5, each key's measured fast fall (smoothed) less the string's own loss; above, where this
    # Steinway's treble dampers grip weakly (KB §10.13), its rate law over its damped keys
    fall, damp_delay = damper_measured(research)
    law = 9.9 * (f0et / 100.0) ** 0.16
    damp_rate = np.where(KEYS <= 76, np.maximum(fall / 8.686 - b1s, 1.0), law)
    damp_rate = np.where(KEYS <= 90, damp_rate, 0.0)
    dfit = load_damper_fit()
    # the fitted correction to the measured bridge (fit_unison.py: the measured split comes from the
    # two-stage partials, the bass's most bridge-loaded minority)
    gs = np.exp(np.interp(KEYS, fit.get("g_anchors", [21, 60, 96]), np.log(fit.get("g_scale", [1.0, 1.0, 1.0]))))
    # milestone 8: each key's bridge trimmed through the synth against Iowa (tools/check_decay.py --write)
    tp = os.path.join(HERE, "data", "bridge_trim.json")
    if os.path.exists(tp):
        trim = json.load(open(tp))
        gs = gs * np.array(trim["scale"])
        if "g_slope" in trim:
            fit["g_slope"] = trim["g_slope"]
    bridge = bridge * gs
    G = G * gs
    spread = np.exp(np.interp(KEYS, fit["anchors"], np.log(fit["cents"])))

    pfit = load_path_fit()
    path_gain = np.interp(KEYS, pfit["gain_anchors"], pfit["gain_db"])
    path_tilt = np.interp(KEYS, pfit["gain_anchors"], pfit.get("tilt_db", [0.0] * len(pfit["gain_anchors"])))
    vp = os.path.join(HERE, "data", "voicing.json")
    vfit = json.load(open(vp)) if os.path.exists(vp) else dict(anchors=[21, 108], db_per_oct=[0.0, 0.0])
    voicing = np.interp(KEYS, vfit["anchors"], vfit["db_per_oct"])

    names = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
    def arr(name, v, fmt, doc):
        typ = "int" if fmt == "%d" else "double"
        body = ",".join(("\n    " if i % 8 == 0 else " ") + fmt % x for i, x in enumerate(v))
        return f"// {doc}\ninline constexpr {typ} {name}[88] = {{{body}\n}};\n"

    h = []
    h.append("// Generated by tools/make_tables.py: do not edit by hand.\n")
    h.append(f"// Source: 10d6/instrument-research @ {commit}, data/struck_string_measurements/piano_iowa_keys.csv\n")
    h.append("// (the Iowa MIS Steinway B), and tools/data/hammer_fit*.json. Index 0 is A0 (MIDI 21), 87 is C8.\n")
    h.append("#pragma once\n\nnamespace pm::tables {\n\n")
    h.append("inline constexpr int kFirstKey = 21;\n")
    h.append(f"inline constexpr int kHammerFitLo = {FIT_LO}, kHammerFitHi = {FIT_HI};   // keys the hammer was fitted on\n\n")
    h.append(arr("kStretchCents", cents, "%.3f", "tuning: cents re equal temperament from the piano's own A4 (smoothed)"))
    h.append(arr("kB", B, "%.4e", "inharmonicity B, from partials 2-16 (smoothed in log)"))
    h.append(arr("kB1", b1s, "%.4f", "the strings' own loss b1 (1/s on amplitude): the aftersound's, ff"))
    h.append(arr("kB3", b3, "%.4e", "the strings' own loss b3 (s): sigma = b1 + b3 (2 pi f)^2, the aftersound's"))
    h.append(arr("kBridgeRate", bridge, "%.4f", "what N strings moving together lose to the bridge (1/s): (prompt b1 - aftersound b1) x the fitted scale"))
    h.append(arr("kBridgeG", G, "%.4e", "the bridge's vertical conductance (s/kg) giving that rate: kBridgeRate / (4 f0^2 Ms)"))
    h.append(arr("kStrings", strings, "%d", "strings per key"))
    h.append(arr("kUnisonCents", spread, "%.3f", "unison spread (cents RMS), tools/data/unison_fit.json"))
    body = ",".join(("\n    " if i % 4 == 0 else " ") + "{%.4f, %.4f, %.4f}" % tuple(p_) for i, p_ in enumerate(pattern))
    h.append(f"// each key's unison offsets per cent of spread (seeded; zero mean, unit RMS)\ninline constexpr double kUnisonPattern[88][3] = {{{body}\n}};\n")
    body = ",".join(("\n    " if i % 4 == 0 else " ") + "{%.4f, %.4f, %.4f}" % tuple(p_) for i, p_ in enumerate(strike_pattern))
    h.append(f"// each key's felt unevenness per unit (seeded; zero mean, unit RMS): K_j = K / N (1 + kUneven x this)\ninline constexpr double kStrikePattern[88][3] = {{{body}\n}};\n")
    body = ",".join(("\n    " if i % 4 == 0 else " ") + "{%.4f, %.4f, %.4f}" % tuple(p_) for i, p_ in enumerate(b_pattern))
    h.append(f"// each string's inharmonicity offset per unit (seeded; zero mean, unit RMS): B_j = B (1 + kBSpread x this)\ninline constexpr double kBPattern[88][3] = {{{body}\n}};\n")
    h.append(f"inline constexpr double kBridgeGSlope = {fit.get('g_slope', 0.0):.4f};   // the bridge's conductance above 1.1 kHz falls as (f / 1.1 kHz)^-this (reactive board, KB §4.1)\n")
    h.append(f"inline constexpr double kBSpread = {fit.get('b_spread', 0.0):.4f};        // the unison's spread of inharmonicity (RMS fraction of B)\n")
    h.append(f"inline constexpr double kUneven = {fit.get('uneven', 0.0):.4f};         // felt unevenness (RMS fraction of K / N)\n")
    h.append(f"inline constexpr double kTilt = {fit.get('tilt', 0.0):.4f};           // the blow's horizontal share (sine of its tilt)\n")
    h.append(arr("kDamperRate", damp_rate, "%.4f", "the damper's added loss once landed (1/s on amplitude): VCSL Steinway B, its measured fall to E5, its law 9.9 (f0/100 Hz)^0.16 to F#6, 0 above"))
    h.append(arr("kDamperDelay", damp_delay, "%.4f", "the damper's landing after key-up (s): VCSL Steinway B, the time to fall 3 dB less 3 dB at the fall rate, smoothed"))
    h.append(f"inline constexpr double kDamperVFraction = {dfit['v_fraction']:.4f};  // the damper's rate on the vertical polarisation, as a fraction of kDamperRate\n")
    h.append(f"inline constexpr double kDamperHFraction = {dfit['h_fraction']:.4f};  // and on the horizontal (tools/data/damper_fit.json)\n")
    h.append(f"inline constexpr double kXhRatio = {fit.get('xh_ratio', 0.0):.4f};        // bridge: horizontal reactance / vertical conductance\n")
    h.append(f"inline constexpr double kGhRatio = {fit['gh_ratio']:.4f};        // bridge: horizontal / vertical conductance\n")
    h.append(f"inline constexpr double kGvhRatio = {fit['gvh_ratio']:.4f};       // bridge: cross term / vertical conductance\n")
    h.append(f"inline constexpr double kXRatio = {fit.get('x_ratio', 0.0):.4f};         // bridge: vertical reactance / conductance (> 0 spring-like)\n")
    h.append(arr("kStrikePoint", load_strike_fit(), "%.4f", "strike point, fraction of the speaking length: tools/data/strike_fit.json (Iowa's missing partials)"))
    h.append(arr("kFeltP", p, "%.4f", "felt exponent p"))
    h.append(arr("kFeltA", a, "%.2f", "felt force per unit hammer mass at 0.5 mm compression (m/s^2)"))
    h.append(arr("kHammerMass", mh, "%.6f", "hammer mass (kg), literature"))
    felt = json.load(open(os.path.join(HERE, "data", "hammer_fit.json"))).get("felt")
    felt_hz = np.exp(np.interp(KEYS, felt["anchors"], np.log(felt["hz"]))) if felt else np.zeros(len(KEYS))
    h.append(f"inline constexpr double kFeltLayerMass = {felt['mass'] if felt else 0.0:.4f};   // the felt layer's share of the head (0: rigid), tools/data/hammer_fit.json\n")
    h.append(arr("kFeltLayerHz", felt_hz, "%.1f", "the felt layer's resonance on its underfelt (Hz), tools/data/hammer_fit.json"))
    h.append(arr("kStringMass", Ms, "%.6f", "struck strings' total mass (kg) = hammer mass / fitted ratio"))
    h.append(arr("kPathGainDb", path_gain, "%.3f", "each key's gain from the board to the microphones (dB): tools/data/path_fit.json"))
    h.append(arr("kVoicingDbOct", voicing, "%.3f", "the hammer's fitted voicing: partial n's excitation x 10^(this log2 n / 20) (dB per octave of n; tools/data/voicing.json, the owner's decision, milestone 11)"))
    h.append(arr("kPathTiltDb", path_tilt, "%.3f", "each key's own high shelf on its way to the microphones, at kRadShelfHz (dB): tools/data/path_fit.json (milestone 11)"))
    h.append(f"inline constexpr double kRadHpHz = {pfit['hp_hz']:.2f};      // radiation: high-pass corner (Hz; 0 none)\n")
    h.append(f"inline constexpr int kRadHpStages = {int(pfit['hp_stages'])};          // its 2nd-order Butterworth sections\n")
    h.append(f"inline constexpr double kRadShelfHz = {pfit['shelf_hz']:.1f};  // radiation: high shelf\n")
    h.append(f"inline constexpr double kRadShelfDb = {pfit['shelf_db']:.3f};\n")
    h.append(f"inline constexpr double kOutGain = {pfit['out_gain']:.5f};      // board velocity (m/s) at the microphones to full scale\n")
    kfit = load_knock_fit()
    h.append(f"inline constexpr double kKnockMass = {kfit['mass']:.5f};     // kg: the key's momentum into the board through the keybed (fitted, tools/data/knock_fit.json)\n")
    h.append(f"inline constexpr double kPedalPress = {kfit.get('pedal_press', 0.02):.5f};   // kg m/s: the pedal's knock as the damper rail lifts (KB §10.15, tools/check_pedal.py)\n")
    h.append(f"inline constexpr double kPedalRelease = {kfit.get('pedal_release', 0.05):.5f}; // and as it lands\n")
    h.append(f"inline constexpr double kLongQ = {kfit.get('long_q', 30.0):.2f};  // the bass strings' longitudinal modes' Q (tools/check_attack.py --write)\n")
    h.append(f"inline constexpr double kPhantomBridge = {kfit.get('phantom_bridge', 0.03):.5f};  // the stretching's share reaching the bridge (down-bearing; tools/check_phantoms.py --write)\n")
    h.append(f"inline constexpr double kKnockExp = {kfit.get('exp', 1.0):.4f};       // its momentum goes as (hammer speed)^this (fitted)\n")
    h.append(f"inline constexpr double kKnockTau = {kfit['tau_ms'] * 1e-3:.5f};     // s: the strike's knock, a half-sine force pulse\n")
    h.append(f"inline constexpr double kReleaseTau = {kfit.get('release_tau_ms', 2.3) * 1e-3:.5f};   // s: the release's (softer: the key's felt rail, the damper's felt)\n")
    h.append("\n}  // namespace pm::tables\n")
    open(out, "w").write("".join(h))

    print(f"wrote {out} (instrument-research {commit[:10]})")
    print("key   cents      B       b1str  b3       bridge  G(s/kg)  N  spread  p     a        mh(g) Ms(g)")
    for i in list(range(0, 88, 6)) + [87]:
        m = KEYS[i]
        print(f"{names[m % 12]}{m // 12 - 1:<3d} {cents[i]:+7.2f} {B[i]:.3e} {b1s[i]:6.3f} {b3[i]:.2e} {bridge[i]:6.2f} {G[i]:.2e} {strings[i]} {spread[i]:5.2f}  {p[i]:.3f} {a[i]:8.0f} {mh[i]*1e3:5.2f} {Ms[i]*1e3:7.2f}")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) == 3 else os.path.join(HERE, "..", "src", "PianoTables.h"))
