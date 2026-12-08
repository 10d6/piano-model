"""
The synth's decays against the Iowa Steinway B's, measured the same way: render each key through
the synth (piano_model_render, velocity 110 = ff, no damper: the key is held), scale it to the Iowa
ff recording's peak level, add white noise at that recording's measured floor (analysis only: the
synth makes no noise), and run instrument-research's tools/analysis/piano_partials.py on the
result, unmodified. Then the per-register summary tools/fit_unison.py fits to: the fraction of
partials (n <= 40) with a two-stage decay, the prompt's drop, knee and slope, the aftersound's
slope, and the beat rate of partials 1-4 (over the same keys and partials as Iowa's).

Then, key by key (milestone 8), what each key's first eight partials lose to the bridge in their first
20 dB (s20 less the string's own loss b1 + b3 w^2), Iowa's against the synth's. The measured bridge
(make_tables.py: prompt less aftersound on the two-stage partials) overstates it where the partials
that decay in two stages are the minority most loaded by the bridge, and fit_unison.py's three
knots can't follow that along the keyboard. --write multiplies tools/data/bridge_trim.json (a scale
on each key's bridge conductance, smoothed along the keyboard) by Iowa's over the synth's, to the
power 0.8 (the loss isn't quite proportional: run it again until it settles).

Usage: python3 -I tools/check_decay.py <instrument-research> <build dir> [--step=N] [--out=dir] [--write]
  --step=N  every Nth key from B♭0 (default 2, the keys fit_unison.py uses)
License: MIT.
"""
import sys, os, json, subprocess, tempfile
import numpy as np
import soundfile as sf

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]


def peak_dbfs(x, sr):
    h = int(0.01 * sr)
    p = (x ** 2).sum(1)
    c = np.concatenate([[0], np.cumsum(p)])
    r = (c[h:] - c[:-h]) / h
    return 10 * np.log10(r.max() + 1e-30)


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    step = next((int(a.split("=")[1]) for a in sys.argv if a.startswith("--step=")), 2)
    out = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--out=")), None) or tempfile.mkdtemp(prefix="pm_decay_")
    os.makedirs(out, exist_ok=True)
    d = os.path.join(research, "data", "struck_string_measurements")
    notes = pd.read_csv(os.path.join(d, "piano_iowa_notes.csv"))
    notes = notes[notes.dyn == "ff"].groupby("midi").first()
    parts = pd.read_csv(os.path.join(d, "piano_iowa_partials.csv"))
    parts = parts[(parts.dyn == "ff") & (parts.n <= 40)]
    keys = [m for m in range(22, 104, step) if m in notes.index and (parts.midi == m).any()]
    rng = np.random.default_rng(1)
    files = []
    for m in keys:
        nr = notes.loc[m]
        dur = float(min(nr.dur_s, 25.0))
        sc = {"patch": "init", "length": dur, "events": [{"t": 0, "on": int(m), "vel": 110}]}
        js = os.path.join(out, f"k{m}.json")
        json.dump(sc, open(js, "w"))
        raw = os.path.join(out, f"k{m}.wav")
        subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", raw], check=True, capture_output=True)
        x, sr = sf.read(raw, always_2d=True)
        x = x * 10 ** ((float(nr.peak_dbfs) - peak_dbfs(x, sr)) / 20)
        noise = rng.standard_normal(x.shape) * 10 ** ((float(nr.floor_dbfs) - 10 * np.log10(x.shape[1])) / 20)
        name = os.path.join(out, f"Piano.ff.{NAMES[m % 12]}{m // 12 - 1}.wav")
        sf.write(name, x + noise, sr, subtype="FLOAT")
        files.append(name)
    pp = os.path.join(research, "tools", "analysis", "piano_partials.py")
    prefix = os.path.join(out, "model")
    subprocess.run([sys.executable, "-I", pp, f"--procs={os.cpu_count() or 1}", prefix] + files, check=True,
                   capture_output=True)
    mp = pd.read_csv(prefix + "_partials.csv")
    mp = mp[mp.n <= 40]
    sys.path.insert(0, HERE)
    from fit_unison import Fitter
    def rows(df, m, ns=None):
        r = df[df.midi == m]
        if ns is not None:
            r = r[r.n.isin(ns)]
        return r.to_dict("records")
    iowa = Fitter.summary([(m, rows(parts, m)) for m in keys])
    model = Fitter.summary([(m, rows(mp, m, set(parts[parts.midi == m].n))) for m in keys])
    print(f"{len(keys)} keys, rendered and measured in {out}")
    print("| keys | partials (Iowa / model) | two-stage | prompt drop dB | knee s | prompt dB/s | aftersound dB/s | s20, all partials dB/s | beat Hz (p1-4) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for name, t in iowa.items():
        mm = model[name]
        print(f"| {name} | {t['n']} / {mm['n']} | {t['two']:.2f} / {mm['two']:.2f} | {t['drop']:.1f} / {mm['drop']:.1f} | "
              f"{t['tk']:.2f} / {mm['tk']:.2f} | {t['s1']:.1f} / {mm['s1']:.1f} | {t['s2']:.1f} / {mm['s2']:.1f} | {t['s20']:.1f} / {mm['s20']:.1f} | "
              f"{t['beat']:.2f} / {mm['beat']:.2f} |")

    trim(parts, mp, keys)


def trim(parts, mp, keys):
    """The bridge's loss key by key, Iowa against the synth (partials 1-8), and --write's trim."""
    import pandas as pd
    sys.path.insert(0, HERE)
    import make_tables as mt
    src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    def table(name):
        import re
        m = re.search(name + r"\[\d+\]\s*=\s*\{([^}]*)\}", src)
        return np.array([float(x) for x in m.group(1).replace("\n", "").split(",") if x.strip()])
    b1, b3 = table("kB1"), table("kB3")
    j = parts.merge(mp, on=["midi", "n"], suffixes=("_i", "_m")).dropna(subset=["s20_i", "s20_m"])
    j = j[j.midi.isin(keys)]
    k = j.midi.to_numpy() - 21
    w = 2 * np.pi * j.f_hz_i.to_numpy()
    own = (b1[k] + b3[k] * w * w) * 8.686
    floor = 0.5   # dB/s: a partial at its own loss leaves no bridge share to compare
    j = j.assign(bi=-j.s20_i - own, bm=-j.s20_m - own)
    j = j.assign(lr=np.log(np.clip(np.maximum(j.bi, floor) / np.maximum(j.bm, floor), 0.25, 4.0)))
    lo = j[j.n <= 8]
    g = lo.groupby("midi").agg(iowa=("bi", "median"), model=("bm", "median"), count=("n", "size"))
    g = g[g["count"] >= 3]   # a key's median over fewer partials is mostly its beats
    g["ratio"] = np.clip(np.maximum(g.iowa, floor) / np.maximum(g.model, floor), 0.25, 4.0)
    # the shape above the board's modal range (1.1 kHz): each partial's ratio re its key's low partials,
    # against log(f / 1.1 kHz); a ratio rising with f asks the conductance to fall less (or rise)
    hi = j[j.f_hz_i > 1100].join(np.log(g.ratio).rename("lk"), on="midi").dropna(subset=["lk"])
    x, y = np.log(hi.f_hz_i / 1100.0).to_numpy(), (hi.lr - hi.lk).to_numpy()
    # least squares through the origin on the partials' medians in octave bins (robust to beat dips)
    bins = np.floor(x / np.log(2) * 2)
    bx = np.array([np.median(x[bins == b_]) for b_ in np.unique(bins)])
    by = np.array([np.median(y[bins == b_]) for b_ in np.unique(bins)])
    bw = np.array([np.sum(bins == b_) for b_ in np.unique(bins)])
    dslope = float(np.sum(bw * bx * by) / np.sum(bw * bx * bx))
    print(f"\nabove 1.1 kHz, Iowa's bridge loss re the synth's rises as (f / 1.1 kHz)^{dslope:+.3f} "
          f"(over {len(hi)} partials)")
    x = g.index.to_numpy()
    sm = np.exp(mt.loess(x, np.log(g.ratio.to_numpy()), np.clip(mt.KEYS, x.min(), x.max()), half=12))   # ends held
    print("\nthe bridge's loss on partials 1-8, first 20 dB (dB/s), Iowa / synth, by octave:")
    for lo in range(21, 109, 12):
        r = g[(g.index >= lo) & (g.index < lo + 12)]
        if len(r):
            print(f"  {NAMES[lo % 12]}{lo // 12 - 1}: {r.iowa.median():5.1f} / {r.model.median():5.1f}   ratio {np.median(r.ratio):.2f}")
    if "--write" in sys.argv:
        path = os.path.join(HERE, "data", "bridge_trim.json")
        cur = json.load(open(path)) if os.path.exists(path) else dict(keys=mt.KEYS.tolist(), scale=[1.0] * 88)
        # the bass keeps its bridge (milestone 8): its partials 1-3 already decayed as Iowa's, and the
        # excess on 4-8 follows the board's modes partial by partial, which one scale per key can't
        # follow; the trim tapers in from E2 (the bass bridge's last key) to C3
        w = np.clip((mt.KEYS - 40) / 8.0, 0.0, 1.0)
        new = np.clip(np.array(cur["scale"]) * sm ** (0.8 * w), 0.3, 3.0) ** w
        import re
        slope0 = float(re.search(r"kBridgeGSlope = ([-0-9.e]+);", src).group(1))
        slope = float(np.clip(slope0 - 0.8 * dslope, -1.0, 1.0))
        print(f"the conductance's slope above 1.1 kHz: {slope0:+.3f} -> {slope:+.3f}")
        json.dump(dict(keys=mt.KEYS.tolist(), scale=[round(float(x), 4) for x in new], g_slope=round(slope, 4),
                       note="check_decay.py --write: each key's bridge conductance x this (milestone 8)"), open(path, "w"), indent=1)
        print(f"wrote {path}: scale {new.min():.2f}-{new.max():.2f} (median {np.median(new):.2f})")


if __name__ == "__main__":
    main()
