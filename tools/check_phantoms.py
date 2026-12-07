"""
Phantom partials in the bass against the Iowa Steinway B (KB §10.7): render every Iowa key below
220 Hz at pp, mf and ff through the synth, measure both with instrument-research's piano_partials.py,
unmodified, and compare its phantom_count (even phantoms at 2 f_n, n = 3-30, resolvable from the
transverse partial 2n and >= 10 dB above the floor) and phantom_med_db (their median level re that
partial), per dynamic. Iowa's: ≈ 3 at pp, 7.5 at mf, 15 at ff. Each render gets white noise as far
below its peak as that key's recording's floor is below its own (floor_dbfs, peak_dbfs), so a count
means the same on both sides; the level re partial 2n is the robust measure.

--write sets the stretching's share reaching the bridge (kPhantomBridge) so the median level over
the dynamics matches Iowa's (it scales as 20 log of it), in tools/data/knock_fit.json.

Usage: python3 -I tools/check_phantoms.py <instrument-research> <build dir> [--step=N] [--dur=S] [--write]
License: MIT.
"""
import sys, os, json, subprocess, tempfile
import numpy as np
import soundfile as sf

NAMES = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
VEL = {"pp": 30, "mf": 64, "ff": 110}   # src/Synth.cpp's velocity curve, as check_tone.py


def opt(name, default):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    step, dur = int(opt("step", "1")), float(opt("dur", "4"))
    d = os.path.join(research, "data", "struck_string_measurements")
    iowa = pd.read_csv(os.path.join(d, "piano_iowa_notes.csv"))
    iowa = iowa.dropna(subset=["phantom_count"])
    keys = sorted(iowa.midi.unique())[::step]
    work = tempfile.mkdtemp(prefix="pm_phantom_")
    rng = np.random.default_rng(1)
    files = []
    for dyn in ("pp", "mf", "ff"):
        for m in keys:
            js = os.path.join(work, f"{dyn}{m}.json")
            json.dump({"patch": "init", "length": dur, "events": [{"t": 0, "on": int(m), "vel": VEL[dyn]}]}, open(js, "w"))
            raw = os.path.join(work, f"{dyn}{m}.wav")
            subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", raw], check=True, capture_output=True)
            x, sr = sf.read(raw, always_2d=True)
            r = iowa[(iowa.midi == m) & (iowa.dyn == dyn)]
            below = float(r.peak_dbfs.iloc[0] - r.floor_dbfs.iloc[0]) if len(r) else 90.0
            pk = 10 * np.log10(np.max(np.convolve((x ** 2).sum(1), np.ones(480) / 480, "same")) + 1e-30)
            x = x + rng.standard_normal(x.shape) * 10 ** ((pk - below) / 20) / np.sqrt(2)
            name = os.path.join(work, f"Piano.{dyn}.{NAMES[m % 12]}{m // 12 - 1}.wav")
            sf.write(name, x, sr, subtype="FLOAT")
            files.append(name)
    prefix = os.path.join(work, "model")
    subprocess.run([sys.executable, "-I", os.path.join(research, "tools", "analysis", "piano_partials.py"),
                    f"--procs={os.cpu_count() or 1}", prefix] + files, check=True, capture_output=True)
    model = pd.read_csv(prefix + "_notes.csv").dropna(subset=["phantom_count"])
    print("| dynamic | keys | phantoms: Iowa / synth (median count) | level re partial 2n, dB: Iowa / synth |")
    print("|---|---|---|---|")
    for dyn in ("pp", "mf", "ff"):
        a = iowa[(iowa.dyn == dyn) & iowa.midi.isin(keys)]
        b = model[model.dyn == dyn]
        lv = lambda x: pd.to_numeric(x.phantom_med_db, errors="coerce").median()
        print(f"| {dyn} | {len(b)} | {a.phantom_count.median():.1f} / {b.phantom_count.median():.1f} | {lv(a):.1f} / {lv(b):.1f} |")
    print(f"(renders in {work})")
    lv = lambda x: pd.to_numeric(x.phantom_med_db, errors="coerce")
    gap = float(np.nanmedian([lv(iowa[(iowa.dyn == d_) & iowa.midi.isin(keys)]).median() - lv(model[model.dyn == d_]).median()
                              for d_ in ("pp", "mf", "ff")]))
    print(f"level: Iowa - synth, median over the dynamics {gap:+.1f} dB")
    if "--write" in sys.argv:
        import re
        here = os.path.dirname(os.path.abspath(__file__))
        src = open(os.path.join(here, "..", "src", "PianoTables.h")).read()
        cur = float(re.search(r"kPhantomBridge = ([0-9.e-]+);", src).group(1))
        p = os.path.join(here, "data", "knock_fit.json")
        k = json.load(open(p))
        k["phantom_bridge"] = round(cur * 10 ** (gap / 20), 5)
        json.dump(k, open(p, "w"), indent=1)
        print(f"kPhantomBridge {cur} -> {k['phantom_bridge']} ({p})")


if __name__ == "__main__":
    main()
