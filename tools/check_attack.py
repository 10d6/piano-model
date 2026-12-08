"""
How the attack's tone changes from pp to ff, against the Iowa Steinway B's: each key's first 80 ms
(from 3 ms after the onset), its energy share per octave band, ff less pp, the recording's against
the synth's render of the same key (velocities 30 and 110). Shares, so the level and the path from
string to microphone (the same at both dynamics) drop out; what's left is how much brighter the
attack gets with the blow.

Milestone 9 found it: in the bass, Iowa's attack gains 25-29 dB of share at 1-4 kHz from pp to ff,
the synth's 7-12, while the partials' own change matched (to n = 24). Milestone 10's longitudinal
modes are what supplies it.

--write sets the longitudinal modes' Q (kLongQ) from --q=a,b,c...: for each, the tables are
regenerated and the synth rebuilt, and the Q whose bass and tenor (A0-E4) 1-4 kHz change is nearest
Iowa's is kept (tools/data/knock_fit.json, long_q).

Usage: python3 -I tools/check_attack.py <instrument-research> <build dir> [--keys=...] [--write --q=10,20,40]
License: MIT.
"""
import sys, os, json, glob, subprocess, tempfile
import numpy as np
import soundfile as sf

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
EDGES = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
KEYS = "24,28,31,33,36,40,43,45,48,52,55,57,60,64,67,69,72,76,79,81,84"


def bands(x, sr):
    from scipy.signal import butter, sosfilt
    m = sosfilt(butter(4, 40, "hp", fs=sr, output="sos"), x - x.mean())   # the pp recordings' rumble
    on = int(np.argmax(np.abs(m) > np.abs(m).max() * 0.2))
    a, L = on + int(0.003 * sr), int(0.08 * sr)
    S = np.abs(np.fft.rfft(m[a:a + L] * np.hanning(L))) ** 2
    f = np.fft.rfftfreq(L, 1 / sr)
    e = np.array([S[(f >= lo) & (f < hi)].sum() for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    return 10 * np.log10(e / e.sum() + 1e-12)


def measure(research, build, keys, work, iowa_cache):
    rows = []
    for m in keys:
        name = f"{NAMES[m % 12]}{m // 12 - 1}"
        res = {}
        for d, v in (("pp", 30), ("ff", 110)):
            if (m, d) not in iowa_cache:
                files = glob.glob(os.path.join(research, "audio", "iowa_mis", "piano", d, f"Piano.{d}.{name}.*"))
                if not files:
                    break
                x, sr = sf.read(files[0], always_2d=True)
                iowa_cache[(m, d)] = bands(x.mean(1), sr)
            res[("iowa", d)] = iowa_cache[(m, d)]
            js, wav = os.path.join(work, "a.json"), os.path.join(work, "a.wav")
            json.dump({"patch": "init", "length": 0.4, "events": [{"t": 0, "on": m, "vel": v}]}, open(js, "w"))
            subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", wav], check=True, capture_output=True)
            y, sr = sf.read(wav, always_2d=True)
            res[("synth", d)] = bands(y.mean(1), sr)
        if len(res) == 4:
            rows.append((m, res[("iowa", "ff")] - res[("iowa", "pp")], res[("synth", "ff")] - res[("synth", "pp")]))
    return rows


def report(rows):
    regs = [("A0-E2", 21, 40), ("F2-E3", 41, 52), ("F3-E4", 53, 64), ("F4-C6", 65, 84)]
    print("| keys | ff - pp share, dB, per band from " + ", ".join(str(e) for e in EDGES[:-1]) + " Hz: Iowa / synth |")
    print("|---|---|")
    for name, lo, hi in regs:
        r = [x for x in rows if lo <= x[0] <= hi]
        if not r:
            continue
        i, s = np.median([x[1] for x in r], 0), np.median([x[2] for x in r], 0)
        print(f"| {name} | " + "  ".join(f"{a:+.0f}/{b:+.0f}" for a, b in zip(i, s)) + " |")
    lo = [x for x in rows if x[0] <= 64]
    err = float(np.median([np.mean(x[2][4:6] - x[1][4:6]) for x in lo]))
    print(f"A0-E4, 1-4 kHz: synth - Iowa, median {err:+.1f} dB")
    return err


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    keys = [int(k) for k in next((a.split("=")[1] for a in sys.argv if a.startswith("--keys=")), KEYS).split(",")]
    work = tempfile.mkdtemp(prefix="pm_attack_")
    cache = {}
    if "--write" not in sys.argv:
        report(measure(research, build, keys, work, cache))
        return
    qs = [float(q) for q in next(a.split("=")[1] for a in sys.argv if a.startswith("--q=")).split(",")]
    path = os.path.join(HERE, "data", "knock_fit.json")
    fit = json.load(open(path))
    best = None
    for q in qs:
        fit["long_q"] = q
        json.dump(fit, open(path, "w"), indent=1)
        subprocess.run([sys.executable, "-I", os.path.join(HERE, "make_tables.py"), research], check=True, capture_output=True)
        subprocess.run(["cmake", "--build", build], check=True, capture_output=True)
        print(f"\nQ = {q:g}")
        err = report(measure(research, build, keys, work, cache))
        if best is None or abs(err) < abs(best[1]):
            best = (q, err)
    fit["long_q"] = best[0]
    json.dump(fit, open(path, "w"), indent=1)
    subprocess.run([sys.executable, "-I", os.path.join(HERE, "make_tables.py"), research], check=True, capture_output=True)
    subprocess.run(["cmake", "--build", build], check=True, capture_output=True)
    print(f"\nkept Q = {best[0]:g} ({best[1]:+.1f} dB), in {path}; tables regenerated and the synth rebuilt")


if __name__ == "__main__":
    main()
