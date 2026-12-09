"""
Fit the stage between the soundboard and the microphones (PLAN.md §2.5): the radiation filter
(src/model/Radiation.h: a Butterworth high-pass and a high shelf) and a smooth gain per key, to the
path that tools/measure_path.py measures (Iowa's partial levels minus the synth's, with the board in
and the radiation filter as it is in the tables).

    P[key, band] = c + R(f_band) + g(key) + residual

where P[key, band] compares the partials' summed power in each octave band (the recording's against
the synth's), since loudness follows power: a modal board's peaks carry it, and a fit to the median
partial would leave the synth too loud wherever they fall (milestone 4's first try: the bass 7 dB
loud). The partials' own fine structure (±8 dB each, the board's and the recording's) is averaged in
the bands, not fitted; a robust loss. Every dynamic counts equally (the
per-key differences between dynamics are the player's touch, not the path). g has anchors along the
keyboard (then refitted to each key's whole partial power: below), mean 0 and a curvature penalty (the top
octave has few partials); c sets the output gain so the synth stays as loud as the reference path's
(--ref: milestone 3's measurement, before the board; its level is kept in the json as ref_db).

The shelf's corner and gain trade against the gains and the level: a refit through the fitted path
(milestone 4) moved the shelf from -1.0 dB at 3.1 kHz to +2.6 dB at 500 Hz with the output 1.6 dB
lower, ≈ 1 dB of net difference. Fix the corner if that matters.

Milestone 11: --tilt adds a shelf gain per key, t(key), at the global shelf's corner (a smooth curve on
the same anchors, 0 below A3): P = c + R(f) + g(key) + shelf(f; t(key)). The path from the board to the
microphones depends on where on the board the key drives it, not on frequency alone: with the strings'
and the hammer's spectra checked, a frequency-only path left C4-B6's partials at 2-8 kHz 8-12 dB loud
in the attack where the bass's at the same frequencies were right (Iowa's microphones differ by up to
±15 dB on single keys, KB §6). The synth applies it to each voice's sound on its way to the output only
(the force on the board and the strings is the string's).

--keep-filter holds the global high-pass and shelf at the measurement's, fitting the gains (and tilt);
--keep-tilt holds the per-key shelf too (after a change to the source: the gains only).

Usage: python3 -I tools/fit_path.py <path.csv> <out.json> [--ref=<ref_path.csv>] [--stages=1,2] [--tilt] [--keep-filter] [--keep-tilt]
  --ref  a reference path (milestone 3's strings) for the output level; without it, the reference
         level stored in <out.json> (ref_db) is kept
License: MIT.
"""
import sys, json, re, os
import numpy as np
from scipy.optimize import least_squares

ANCHORS = [21, 33, 45, 57, 69, 81, 93, 108]
SMOOTH = 10.0     # weight on the gain curve's second difference (dB): the top anchors rest on few partials
SMOOTH_KEYS = 1.5 # the same for the curve fitted to each key's whole power (one value per key)
SR = 48000.0
HERE = os.path.dirname(os.path.abspath(__file__))


def biquad_db(b, a, f):
    w = 2 * np.pi * f / SR
    z1, z2 = np.exp(-1j * w), np.exp(-2j * w)
    return 20 * np.log10(np.abs((b[0] + b[1] * z1 + b[2] * z2) / (1 + a[0] * z1 + a[1] * z2)))


def radiation_db(f, hp_hz, stages, shelf_hz, shelf_db):
    """src/model/Radiation.h's gain (dB) at f."""
    g = np.zeros_like(f)
    if hp_hz > 0:
        for s in range(stages):
            q = 1 / (2 * np.sin(np.pi * (2 * s + 1) / (4 * stages)))
            w = 2 * np.pi * hp_hz / SR
            cw, al = np.cos(w), np.sin(w) / (2 * q)
            a0 = 1 + al
            g += biquad_db([(1 + cw) / 2 / a0, -(1 + cw) / a0, (1 + cw) / 2 / a0], [-2 * cw / a0, (1 - al) / a0], f)
    if shelf_db != 0:
        w = 2 * np.pi * shelf_hz / SR
        cw, al = np.cos(w), np.sin(w) / (2 * 0.7071)
        A = 10 ** (shelf_db / 40)
        sa = 2 * np.sqrt(A) * al
        a0 = (A + 1) - (A - 1) * cw + sa
        b = [A * ((A + 1) + (A - 1) * cw + sa) / a0, -2 * A * ((A - 1) + (A + 1) * cw) / a0, A * ((A + 1) + (A - 1) * cw - sa) / a0]
        g += biquad_db(b, [2 * ((A - 1) - (A + 1) * cw) / a0, ((A + 1) - (A - 1) * cw - sa) / a0], f)
    return g


def shelf_db(f, shelf_hz, gains):
    """The RBJ high shelf's gain (dB) at f, one gain per row (Radiation.h's shelf; 0 dB: flat)."""
    gains = np.broadcast_to(np.asarray(gains, float), np.shape(f))
    w = 2 * np.pi * shelf_hz / SR
    cw, al = np.cos(w), np.sin(w) / (2 * 0.7071)
    A = 10 ** (gains / 40)
    sa = 2 * np.sqrt(A) * al
    a0 = (A + 1) - (A - 1) * cw + sa
    b0 = A * ((A + 1) + (A - 1) * cw + sa) / a0
    b1 = -2 * A * ((A - 1) + (A + 1) * cw) / a0
    b2 = A * ((A + 1) + (A - 1) * cw - sa) / a0
    a1 = 2 * ((A - 1) - (A + 1) * cw) / a0
    a2 = ((A + 1) - (A - 1) * cw - sa) / a0
    z1 = np.exp(-1j * 2 * np.pi * np.asarray(f) / SR)
    z2 = z1 * z1
    return 20 * np.log10(np.abs((b0 + b1 * z1 + b2 * z2) / (1 + a1 * z1 + a2 * z2)))


def bands(d):
    """Octave bands of partials, per key and dynamic: the recording's summed power over the synth's (dB)."""
    import pandas as pd
    d = d.copy()
    d["band"] = np.floor(np.log2(d.f_hz / 31.25)).astype(int)
    d["pi"] = 10 ** (d.Li / 10)
    d["ps"] = 10 ** ((d.Li - d.P) / 10)
    g = d.groupby(["dyn", "midi", "band"])
    return pd.DataFrame({"f_hz": g.f_hz.apply(lambda f: float(np.exp(np.log(f).mean()))),
                         "P": 10 * np.log10(g.pi.sum() / g.ps.sum()), "count": g.size()}).reset_index()


def key_power(raw, R):
    """Per key: the recording's summed partial power over the synth's through R (dB), averaged over
    dynamics. R takes (f, midi)."""
    import pandas as pd
    x = raw.copy()
    x["pi"] = 10 ** (x.Li / 10)
    x["ps"] = 10 ** ((x.Li - x.P + R(x.f_hz.values, x.midi.values)) / 10)
    g = x.groupby(["midi", "dyn"])
    e = pd.Series(10 * np.log10(g.pi.sum() / g.ps.sum()))
    return e.groupby(level=0).mean()


def tables():
    src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    num = lambda n: float(re.search(n + r" = ([-0-9.e]+);", src).group(1))
    body = re.search(r"kPathGainDb\[88\] = \{([^}]*)\}", src).group(1)
    gain = np.array([float(x) for x in body.replace("\n", " ").split(",")])
    tm = re.search(r"kPathTiltDb\[88\] = \{([^}]*)\}", src)
    tilt = np.array([float(x) for x in tm.group(1).replace("\n", " ").split(",")]) if tm else np.zeros(88)
    return dict(hp_hz=num("kRadHpHz"), hp_stages=int(num("kRadHpStages")), shelf_hz=num("kRadShelfHz"),
                shelf_db=num("kRadShelfDb"), out_gain=num("kOutGain"), gain=gain, tilt=tilt)


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    path_csv, out = args
    ref_csv = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--ref=")), None)
    stages_list = [int(s) for s in next((a.split("=")[1] for a in sys.argv if a.startswith("--stages=")), "1,2").split(",")]
    side = path_csv + ".tables.json"
    if os.path.exists(side):
        T = json.load(open(side))
        T["gain"] = np.array(T["gain"])
        T["tilt"] = np.array(T.get("tilt", np.zeros(88)))
    else:
        print(f"warning: no {side}: assuming the measurement was made with the tables as they are now")
        T = tables()
    d = pd.read_csv(path_csv)
    # undo what the tables already apply, so the fit is of the whole stage
    d["P"] = d.P + radiation_db(d.f_hz.values, T["hp_hz"], T["hp_stages"], T["shelf_hz"], T["shelf_db"]) \
        + T["gain"][d.midi.values - 21] + 20 * np.log10(T["out_gain"]) \
        + shelf_db(d.f_hz.values, T["shelf_hz"], T["tilt"][d.midi.values - 21])
    raw = d.copy()
    d = bands(d)
    ref_raw = pd.read_csv(ref_csv) if ref_csv else None
    w = np.sqrt(d["count"].values) / d.groupby("dyn").P.transform("size").values   # every dynamic equally
    w = np.sqrt(w / w.mean())
    f, k, P = d.f_hz.values, d.midi.values.astype(float), d.P.values
    K = np.array([np.interp(k, ANCHORS, np.eye(len(ANCHORS))[i]) for i in range(len(ANCHORS))]).T

    TILT = "--tilt" in sys.argv and "--keep-tilt" not in sys.argv
    KEEP_TILT = "--keep-tilt" in sys.argv   # the per-key shelf as measured with (gains only)
    NA = len(ANCHORS) - 1
    # the tilt's anchors below this key stay 0: the bass's attack matched without one (milestone 10),
    # and fitted there, from the partials' onset levels, it made the bass's pp 19-24 dB too bright
    # at 1-8 kHz in the attack (check_attack.py's windows); C4 up, both measures agree
    TILT_FROM = 57
    free = np.array([a >= TILT_FROM for a in ANCHORS])
    NT = int(free.sum())

    def tilt_curve(tx):
        t = np.zeros(len(ANCHORS))
        t[free] = tx
        return t

    def model(x, st):
        hp, shf, shd, c = x[:4]
        g = np.concatenate([x[4:4 + NA], [0.0]])
        g = g - g.mean()
        m = c + radiation_db(f, hp, st, shf, shd) + K @ g
        if TILT:
            m = m + shelf_db(f, shf, K @ tilt_curve(x[4 + NA:]))
        elif KEEP_TILT:
            m = m + shelf_db(f, shf, T["tilt"][k.astype(int) - 21])
        return m

    best = None
    for st in stages_list:
        nt = NT if TILT else 0
        x0 = np.concatenate([[150.0, 2000.0, 0.0, np.median(P)], np.zeros(NA + nt)])
        lo = np.concatenate([[20.0, 500.0, -24.0, -100], -40 * np.ones(NA), -20 * np.ones(nt)])
        hi = np.concatenate([[600.0, 8000.0, 24.0, 100], 40 * np.ones(NA), 20 * np.ones(nt)])
        if "--keep-filter" in sys.argv:   # the global high-pass and shelf as measured with; gains (and tilt) only
            if st != T["hp_stages"]:
                continue
            x0[:3] = [T["hp_hz"], T["shelf_hz"], T["shelf_db"]]
            lo[:3] = x0[:3] - 1e-6
            hi[:3] = x0[:3] + 1e-6
        def resid(x):
            g = np.concatenate([x[4:4 + NA], [0.0]])
            out = [w * (P - model(x, st)), SMOOTH * (g[:-2] - 2 * g[1:-1] + g[2:])]
            if TILT:
                t = tilt_curve(x[4 + NA:])
                out.append(SMOOTH * (t[:-2] - 2 * t[1:-1] + t[2:]))
            return np.concatenate(out)
        r = least_squares(resid, x0, bounds=(lo, hi), loss="soft_l1", f_scale=4.0)
        res = P - model(r.x, st)
        mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        print(f"stages {st}: hp {r.x[0]:.0f} Hz, shelf {r.x[2]:+.1f} dB at {r.x[1]:.0f} Hz, cost {r.cost:.0f}, "
              f"residual MAD {mad:.2f} dB (raw {1.4826 * np.median(np.abs(P - np.median(P))):.2f})")
        if best is None or r.cost < best[1].cost:
            best = (st, r)
    st, r = best
    hp, shf, shd = r.x[:3]
    if TILT:
        tilt_a = tilt_curve(r.x[4 + NA:])
    elif KEEP_TILT:
        tilt_a = np.interp(ANCHORS, np.arange(21, 109), T["tilt"])
    else:
        tilt_a = np.zeros(len(ANCHORS))
    tilt_key = lambda m: np.interp(m, ANCHORS, tilt_a)
    # each key's gain: its whole power (every partial, through the fitted filter) matched to the
    # recording's, each dynamic equally, as a smooth curve: loudness is carried by a key's strongest
    # partials, which a band median underweights (the bass 5 dB loud when the gain came from bands)
    Dk = key_power(raw, lambda f, m: radiation_db(f, hp, st, shf, shd) + shelf_db(f, shf, tilt_key(m)))
    if ref_raw is not None:
        c_ref = float(np.median(key_power(ref_raw, lambda f, m: 0.0 * f).values))
    else:
        c_ref = float(json.load(open(out))["ref_db"])
    km = Dk.index.values.astype(float)
    Kk = np.array([np.interp(km, ANCHORS, np.eye(len(ANCHORS))[i]) for i in range(len(ANCHORS))]).T
    rg = least_squares(lambda x: np.concatenate([Dk.values - Kk @ x, SMOOTH_KEYS * (x[:-2] - 2 * x[1:-1] + x[2:])]),
                       np.full(len(ANCHORS), np.median(Dk.values)), loss="soft_l1", f_scale=3.0)
    c = float(np.median(Kk @ rg.x))
    g = rg.x - c
    # the output gain: as loud as the reference (milestone 3's strings) in the median key
    out_gain = 10 ** ((c - c_ref) / 20)
    print("each key's power after the gain curve (dB, recording - synth): " +
          " ".join(f"{lo_}:{np.median((Dk.values - Kk @ rg.x)[(km >= lo_) & (km < lo_ + 12)]):+.1f}" for lo_ in range(21, 109, 12)))
    res = dict(hp_hz=round(hp, 2), hp_stages=st, shelf_hz=round(shf, 1), shelf_db=round(shd, 3),
               gain_anchors=ANCHORS, gain_db=[round(x, 3) for x in g], out_gain=round(out_gain, 5), ref_db=round(c_ref, 3),
               tilt_db=[round(float(x), 3) for x in tilt_a],
               note=f"tools/fit_path.py on {os.path.basename(path_csv)}: c {c:.2f} dB; ref_db, the median key's power at milestone 3 (recording - synth)")
    json.dump(res, open(out, "w"), indent=1)
    print("gain by anchor (dB):", dict(zip(ANCHORS, [round(x, 1) for x in g])))
    if TILT:
        print(f"shelf tilt by anchor (dB at {shf:.0f} Hz up):", dict(zip(ANCHORS, [round(float(x), 1) for x in tilt_a])))
    print(f"out_gain {out_gain:.4f} -> {out}")
    # what's left per register
    print("residual per register (median dB, by dynamic):")
    d["res"] = P - model(np.concatenate([[hp, shf, shd, c], g[:-1] + g[-1] * 0]), st) if False else P - model(r.x, st)
    for lo_ in range(21, 109, 12):
        s = d[(d.midi >= lo_) & (d.midi < lo_ + 12)]
        print(f"  {lo_}-{lo_ + 11}: " + "  ".join(f"{dy} {s[s.dyn == dy].res.median():+5.1f}" for dy in ("pp", "mf", "ff") if (s.dyn == dy).any()))
    print("residual by frequency (median dB):")
    for f0, f1 in [(20, 60), (60, 120), (120, 250), (250, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 8000), (8000, 20000)]:
        s = d[(d.f_hz >= f0) & (d.f_hz < f1)]
        if len(s):
            print(f"  {f0}-{f1} Hz: {s.res.median():+5.1f}  (n {len(s)})")


if __name__ == "__main__":
    main()
