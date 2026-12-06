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


def read_keys(research):
    path = os.path.join(research, "data", "struck_string_measurements", "piano_iowa_keys.csv")
    rows = list(csv.DictReader(open(path)))
    def col(name):
        return np.array([float(r[name]) if r[name] not in ("", "nan") else np.nan for r in rows])
    return np.array([int(r["midi"]) for r in rows]), col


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
    # inside the measured keys the smoothed values; outside, b1 follows a robust power law in f0
    # (KB §10.4: b1 = 0.032 f0^0.58 at mf) and b3 holds its edge value
    b1m = np.where(col("b1_s20_mf") > 0, col("b1_s20_mf"), np.nan)
    b1 = np.exp(loess(midi, np.log(b1m), KEYS))
    ok = np.isfinite(b1m)
    f0m = 440.0 * 2 ** ((midi - 69) / 12)
    c = np.polyfit(np.log(f0m[ok]), np.log(b1m[ok]), 1)
    for _ in range(3):                                   # bisquare-robust line
        r_ = np.log(b1m[ok]) - np.polyval(c, np.log(f0m[ok]))
        w = np.clip(1 - (r_ / (6 * np.median(np.abs(r_)))) ** 2, 0, None) ** 2
        c = np.polyfit(np.log(f0m[ok]), np.log(b1m[ok]), 1, w=np.sqrt(w))
    lo_k, hi_k = midi[ok].min(), midi[ok].max()
    trend = np.exp(np.polyval(c, np.log(440.0 * 2 ** ((KEYS - 69) / 12))))
    b1 = np.where((KEYS < lo_k) | (KEYS > hi_k), trend, b1)
    print(f"b1 trend: {np.exp(c[1]):.4f} f0^{c[0]:.3f} (measured keys {lo_k}-{hi_k})")
    b3m = col("b3_s20_mf")
    okb = b3m > 0
    b3 = np.exp(loess(midi, np.log(np.where(okb, b3m, np.nan)), KEYS, half=12))
    lo3, hi3 = midi[okb].min(), midi[okb].max()
    b3 = np.where(KEYS < lo3, b3[KEYS == lo3][0], np.where(KEYS > hi3, b3[KEYS == hi3][0], b3))
    # hammer
    f0et = 440.0 * 2 ** ((KEYS - 69) / 12)
    p, a, lr_off = hammer_curves()
    rp, mh = ratio_prior(KEYS, f0et)
    r = rp * np.exp(lr_off)
    Ms = mh / r

    names = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
    def arr(name, v, fmt, doc):
        body = ",".join(("\n    " if i % 8 == 0 else " ") + fmt % x for i, x in enumerate(v))
        return f"// {doc}\ninline constexpr double {name}[88] = {{{body}\n}};\n"

    h = []
    h.append("// Generated by tools/make_tables.py: do not edit by hand.\n")
    h.append(f"// Source: 10d6/instrument-research @ {commit}, data/struck_string_measurements/piano_iowa_keys.csv\n")
    h.append("// (the Iowa MIS Steinway B), and tools/data/hammer_fit*.json. Index 0 is A0 (MIDI 21), 87 is C8.\n")
    h.append("#pragma once\n\nnamespace pm::tables {\n\n")
    h.append("inline constexpr int kFirstKey = 21;\n")
    h.append(f"inline constexpr int kHammerFitLo = {FIT_LO}, kHammerFitHi = {FIT_HI};   // keys the hammer was fitted on\n\n")
    h.append(arr("kStretchCents", cents, "%.3f", "tuning: cents re equal temperament from the piano's own A4 (smoothed)"))
    h.append(arr("kB", B, "%.4e", "inharmonicity B, from partials 2-16 (smoothed in log)"))
    h.append(arr("kB1", b1, "%.4f", "loss b1 (1/s on amplitude), first 20 dB at mf, bridge included"))
    h.append(arr("kB3", b3, "%.4e", "loss b3 (s): sigma = b1 + b3 (2 pi f)^2"))
    h.append(arr("kFeltP", p, "%.4f", "felt exponent p"))
    h.append(arr("kFeltA", a, "%.2f", "felt force per unit hammer mass at 0.5 mm compression (m/s^2)"))
    h.append(arr("kHammerMass", mh, "%.6f", "hammer mass (kg), literature"))
    h.append(arr("kStringMass", Ms, "%.6f", "struck strings' total mass (kg) = hammer mass / fitted ratio"))
    h.append("\n}  // namespace pm::tables\n")
    open(out, "w").write("".join(h))

    print(f"wrote {out} (instrument-research {commit[:10]})")
    print("key   cents      B        b1     b3       p     a        mh(g) Ms(g)")
    for i in list(range(0, 88, 6)) + [87]:
        m = KEYS[i]
        print(f"{names[m % 12]}{m // 12 - 1:<3d} {cents[i]:+7.2f} {B[i]:.3e} {b1[i]:6.3f} {b3[i]:.2e} {p[i]:.3f} {a[i]:8.0f} {mh[i]*1e3:5.2f} {Ms[i]*1e3:7.2f}")


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) == 3 else os.path.join(HERE, "..", "src", "PianoTables.h"))
