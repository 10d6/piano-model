"""
The treble's voicing (milestone 11, the owner's decision): a fitted correction to how strongly the
hammer excites each partial, outside the physics. Strict physics left C5-B6's partials 2-6 standing
5-10 dB strong against their fundamental (MODEL.md, "The treble's brightness, again"): the strings,
the hammer within the KB's ranges, the measured strike points and a path by place and frequency all
leave it. Real technicians voice hammers per register for the same reason (KB §3.1: voicing changes
the treble's whole spectrum); this is that, fitted. Numbers fitted to Iowa, not audio.

The form: partial n's excitation scaled by 10^(v log2(n) / 20), the fundamental unchanged; v (dB per
octave of partial number) a smooth curve on anchors, 0 below A3. Applied in PianoString to the
strike's spatial pattern (phi_n = sin(n pi x0) x the gain), so the contact, the energy and the decays
stay consistent and it costs nothing at run time.

Fitted from a path measurement (tools/measure_path.py: Iowa's partial levels less the synth's): each
partial's residual after a level per key and a frequency-only path (least squares over every key,
dynamic and partial to 40), then per anchor (keys within ±6, partials 1-8, ff and mf) a line in
log2(n) with a free intercept; its slope is added to the current v (the measurement is made with it).

Usage: python3 -I tools/fit_voicing.py <path.csv> [--dyn=mf,ff] [--write]
  --write   updates tools/data/voicing.json (make_tables.py turns it into kVoicingDbOct)
License: MIT.
"""
import sys, os, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ANCHORS = [21, 33, 45, 57, 69, 81, 93, 108]
FROM = 57      # anchors below stay 0: the bass and tenor's partial balance is right
NMAX = 8


def residuals(d):
    """Each partial's residual (dB, Iowa - synth) after a level per key and dynamic and a path in
    frequency (log-spaced bins), by least squares."""
    d = d.copy()
    d["r"] = d.Li - d.Ls
    edges = np.geomspace(25, 20000, 25)
    d["fb"] = np.digitize(d.f_hz, edges)
    d["kd"] = d.midi.astype(str) + d.dyn
    kds, fbs = sorted(d.kd.unique()), sorted(d.fb.unique())
    ki, fi = {k: i for i, k in enumerate(kds)}, {f: i for i, f in enumerate(fbs)}
    A = np.zeros((len(d) + 1, len(kds) + len(fbs)))
    for j, (k, f) in enumerate(zip(d.kd, d.fb)):
        A[j, ki[k]] = 1
        A[j, len(kds) + fi[f]] = 1
    A[-1, len(kds):] = 1            # the path's mean is the levels'
    y = np.r_[d.r.values, 0]
    w = np.r_[np.ones(len(d)), 100.0]
    c, *_ = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)
    d["e"] = d.r.values - A[:-1] @ c
    return d


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 1:
        sys.exit(__doc__)
    d = residuals(pd.read_csv(args[0]))
    dyns = next((x.split("=")[1] for x in sys.argv if x.startswith("--dyn=")), "mf,ff").split(",")
    d = d[d.dyn.isin(dyns) & (d.n <= NMAX)]
    path = os.path.join(HERE, "data", "voicing.json")
    cur = json.load(open(path)) if os.path.exists(path) else dict(anchors=ANCHORS, db_per_oct=[0.0] * len(ANCHORS))
    new = []
    print("anchor: slope of the residual in log2(n), partials 1-8 (dB/octave; negative: the synth's upper partials strong)")
    for a, v0 in zip(ANCHORS, cur["db_per_oct"]):
        s = d[(d.midi >= a - 6) & (d.midi <= a + 6)]
        if a < FROM or len(s) < 12 or s.n.nunique() < 3:
            new.append(0.0 if a < FROM else v0)
            continue
        X = np.vstack([np.ones(len(s)), np.log2(s.n.values)]).T
        # a robust line: iteratively reweighted (Huber, 4 dB)
        wts = np.ones(len(s))
        for _ in range(10):
            coef, *_ = np.linalg.lstsq(X * wts[:, None], s.e.values * wts, rcond=None)
            res = s.e.values - X @ coef
            wts = np.sqrt(np.minimum(1.0, 4.0 / np.maximum(np.abs(res), 1e-9)))
        slope = float(coef[1])
        new.append(round(v0 + slope, 3))
        print(f"  {a}: {slope:+.2f} (n {len(s)}) -> v {v0:+.2f} -> {v0 + slope:+.2f}")
    print("v by anchor:", dict(zip(ANCHORS, new)))
    if "--write" in sys.argv:
        json.dump(dict(anchors=ANCHORS, db_per_oct=new,
                       note="tools/fit_voicing.py: partial n's excitation x 10^(v log2 n / 20), fitted (the owner's decision, milestone 11)"),
                  open(path, "w"), indent=1)
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
