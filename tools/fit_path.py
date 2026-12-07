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

Usage: python3 -I tools/fit_path.py <path.csv> <out.json> [--ref=<ref_path.csv>] [--stages=1,2]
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
    dynamics."""
    import pandas as pd
    x = raw.copy()
    x["pi"] = 10 ** (x.Li / 10)
    x["ps"] = 10 ** ((x.Li - x.P + R(x.f_hz.values)) / 10)
    g = x.groupby(["midi", "dyn"])
    e = pd.Series(10 * np.log10(g.pi.sum() / g.ps.sum()))
    return e.groupby(level=0).mean()


def tables():
    src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    num = lambda n: float(re.search(n + r" = ([-0-9.e]+);", src).group(1))
    body = re.search(r"kPathGainDb\[88\] = \{([^}]*)\}", src).group(1)
    gain = np.array([float(x) for x in body.replace("\n", " ").split(",")])
    return dict(hp_hz=num("kRadHpHz"), hp_stages=int(num("kRadHpStages")), shelf_hz=num("kRadShelfHz"),
                shelf_db=num("kRadShelfDb"), out_gain=num("kOutGain"), gain=gain)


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
    else:
        print(f"warning: no {side}: assuming the measurement was made with the tables as they are now")
        T = tables()
    d = pd.read_csv(path_csv)
    # undo what the tables already apply, so the fit is of the whole stage
    d["P"] = d.P + radiation_db(d.f_hz.values, T["hp_hz"], T["hp_stages"], T["shelf_hz"], T["shelf_db"]) \
        + T["gain"][d.midi.values - 21] + 20 * np.log10(T["out_gain"])
    raw = d.copy()
    d = bands(d)
    ref_raw = pd.read_csv(ref_csv) if ref_csv else None
    w = np.sqrt(d["count"].values) / d.groupby("dyn").P.transform("size").values   # every dynamic equally
    w = np.sqrt(w / w.mean())
    f, k, P = d.f_hz.values, d.midi.values.astype(float), d.P.values
    K = np.array([np.interp(k, ANCHORS, np.eye(len(ANCHORS))[i]) for i in range(len(ANCHORS))]).T

    def model(x, st):
        hp, shf, shd, c = x[:4]
        g = np.concatenate([x[4:], [0.0]])
        g = g - g.mean()
        return c + radiation_db(f, hp, st, shf, shd) + K @ g

    best = None
    for st in stages_list:
        x0 = np.concatenate([[150.0, 2000.0, 0.0, np.median(P)], np.zeros(len(ANCHORS) - 1)])
        lo = np.concatenate([[20.0, 500.0, -24.0, -100], -40 * np.ones(len(ANCHORS) - 1)])
        hi = np.concatenate([[600.0, 8000.0, 24.0, 100], 40 * np.ones(len(ANCHORS) - 1)])
        def resid(x):
            g = np.concatenate([x[4:], [0.0]])
            return np.concatenate([w * (P - model(x, st)), SMOOTH * (g[:-2] - 2 * g[1:-1] + g[2:])])
        r = least_squares(resid, x0, bounds=(lo, hi), loss="soft_l1", f_scale=4.0)
        res = P - model(r.x, st)
        mad = 1.4826 * np.median(np.abs(res - np.median(res)))
        print(f"stages {st}: hp {r.x[0]:.0f} Hz, shelf {r.x[2]:+.1f} dB at {r.x[1]:.0f} Hz, cost {r.cost:.0f}, "
              f"residual MAD {mad:.2f} dB (raw {1.4826 * np.median(np.abs(P - np.median(P))):.2f})")
        if best is None or r.cost < best[1].cost:
            best = (st, r)
    st, r = best
    hp, shf, shd = r.x[:3]
    # each key's gain: its whole power (every partial, through the fitted filter) matched to the
    # recording's, each dynamic equally, as a smooth curve: loudness is carried by a key's strongest
    # partials, which a band median underweights (the bass 5 dB loud when the gain came from bands)
    Dk = key_power(raw, lambda f: radiation_db(f, hp, st, shf, shd))
    if ref_raw is not None:
        c_ref = float(np.median(key_power(ref_raw, lambda f: 0.0 * f).values))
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
               note=f"tools/fit_path.py on {os.path.basename(path_csv)}: c {c:.2f} dB; ref_db, the median key's power at milestone 3 (recording - synth)")
    json.dump(res, open(out, "w"), indent=1)
    print("gain by anchor (dB):", dict(zip(ANCHORS, [round(x, 1) for x in g])))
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
