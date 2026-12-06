"""
The synth's decays against the Iowa Steinway B's, measured the same way: render each key through
the synth (piano_model_render, velocity 110 = ff, no damper: the key is held), scale it to the Iowa
ff recording's peak level, add white noise at that recording's measured floor (analysis only: the
synth makes no noise), and run instrument-research's tools/analysis/piano_partials.py on the
result, unmodified. Then the per-register summary tools/fit_unison.py fits to: the fraction of
partials (n <= 40) with a two-stage decay, the prompt's drop, knee and slope, the aftersound's
slope, and the beat rate of partials 1-4 (over the same keys and partials as Iowa's).

Usage: python3 -I tools/check_decay.py <instrument-research> <build dir> [--step=N] [--out=dir]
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


if __name__ == "__main__":
    main()
