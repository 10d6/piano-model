"""
The strike point per key, from where the Iowa recordings' partials are missing (KB §3.2: the rule is
1/7-1/9 of the speaking length, the treble set per piano; 10d6/piano measures the Salamander's the
same way).

From a path measurement (tools/measure_path.py: Iowa's partial levels minus the synth's), add back the
synth's own strike pattern 20 log|sin(n pi x_synth)|: what's left is Iowa's spectrum against the synth's
without its strike point. For each window of keys (±6 around an anchor, every dynamic), find the x
whose pattern 20 log max(|sin(n pi x)|, 0.1) fits it best (partials 2-20, a free level and tilt in
log n, an L1 cost; real notches are ≈ 15 dB deep, not the point hammer's infinitely, so the model's
are capped at -20 dB). Anchors with too few partials for a notch (under 9) keep the last measured
value. --write writes tools/data/strike_fit.json (anchors and x), which make_tables.py turns into
kStrikePoint (and fit_hammer.py uses); without it every key strikes at 0.12. The measurement so far is
kept, not applied, as tools/data/strike_measured.json (MODEL.md: why).

Usage: python3 -I tools/fit_strike.py <path.csv> [--write]
License: MIT.
"""
import sys, os, re, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHORS = list(range(24, 109, 6))
XS = np.round(np.arange(0.080, 0.1501, 0.0025), 4)


def synth_strike():
    src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    m = re.search(r"kStrikePoint\[88\] = \{([^}]*)\}", src)
    if m:
        return np.array([float(x) for x in m.group(1).replace("\n", " ").split(",")])
    return np.full(88, 0.12)


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 1:
        sys.exit(__doc__)
    xs_synth = synth_strike()
    d = pd.read_csv(args[0])
    d = d[(d.n >= 2) & (d.n <= 20)].copy()
    n = d.n.values.astype(float)
    d["I"] = d.P + 20 * np.log10(np.abs(np.sin(n * np.pi * xs_synth[d.midi.values - 21])))
    out, last = [], 0.12
    print("anchor  keys  partials  x0 (1/x)   cost re best of 0.12")
    for a in ANCHORS:
        w = d[(d.midi >= a - 6) & (d.midi <= a + 6)]
        if w.n.nunique() < 9:
            out.append(last)
            print(f"  {a:3d}   too few partials: {last:.4f}")
            continue
        costs = []
        for x in XS:
            tot = 0.0
            for (_, _), g in w.groupby(["midi", "dyn"]):
                nn = g.n.values.astype(float)
                model = 20 * np.log10(np.maximum(np.abs(np.sin(nn * np.pi * x)), 0.1))
                r = g.I.values - model
                B = np.vstack([np.ones_like(nn), np.log2(nn)]).T
                c, *_ = np.linalg.lstsq(B, r, rcond=None)
                tot += np.sum(np.abs(r - B @ c))
            costs.append(tot)
        costs = np.array(costs)
        i = int(np.argmin(costs))
        last = float(XS[i])
        out.append(last)
        c12 = costs[np.argmin(np.abs(XS - 0.12))]
        print(f"  {a:3d}   {w.midi.nunique():3d}   {w.n.nunique():3d}      {last:.4f} (1/{1 / last:.1f})   {costs[i] - c12:+.0f}")
    # a smooth curve: a running median of three anchors
    sm = [float(np.median(out[max(0, i - 1):i + 2])) for i in range(len(out))]
    print("smoothed:", dict(zip(ANCHORS, sm)))
    if "--write" in sys.argv:
        p = os.path.join(HERE, "data", "strike_fit.json")
        json.dump(dict(anchors=ANCHORS, x0=sm, note=f"tools/fit_strike.py on {os.path.basename(args[0])}"), open(p, "w"), indent=1)
        print("wrote", p)


if __name__ == "__main__":
    main()
