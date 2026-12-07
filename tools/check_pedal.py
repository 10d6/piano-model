"""
The sustain pedal against the VCSL Steinway B's (KB §10.11: the same keys and layers recorded with the
pedal up and down): render each key through the synth with the key held and the pedal up, and with the
key let go into a held pedal, measure both with instrument-research's piano_partials.py, unmodified,
and compare per register what the KB compares: the aftersound's slope (pedal down over up: with the
pedal it lasts 1.05-1.2x in the bass, 1.7-2.1x from A3 up), every partial's first 20 dB (0.84-0.89x
in the bass), and the share of partials that decay in two stages (80-95 % down, 50-76 % up). The VCSL
side is computed the same way from its own measurements (piano_vcsl_steinway_b(_pedal)_partials.csv).

--knock: calibrate the pedal's own knock instead (KB §10.15, the Knight upright's pedal alone: a press
peaks 13-8 dB below the median soft note's peak, a release 6 dB below to 1.5 above): the synth's soft
notes (velocity 30, C2-C6) against its press and release alone; the momenta (kg m/s) are set to the
middle of those ranges (-10.5, -2.5 dB) in tools/data/knock_fit.json (then make_tables.py).

Usage: python3 -I tools/check_pedal.py <instrument-research> <build dir> [--step=N] [--vel=V] [--dur=S] [--knock]
License: MIT.
"""
import sys, os, json, subprocess, tempfile
import numpy as np
import soundfile as sf

NAMES = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
REGS = [(21, 44, "A0-G#2"), (45, 56, "A2-G#3"), (57, 80, "A3-G#5"), (81, 108, "A5-C8")]


def opt(name, default):
    return next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{name}=")), default)


def summary(df):
    import pandas as pd
    out = {}
    for lo, hi, name in REGS:
        r = df[(df.midi >= lo) & (df.midi <= hi) & (df.n <= 16)]
        if not len(r):
            continue
        two = r[r.two_stage == 1]
        out[name] = dict(n=len(r), two=float((r.two_stage == 1).mean()),
                         s2=float(np.nanmedian(pd.to_numeric(two.s2, errors="coerce"))) if len(two) else np.nan,
                         s20=float(np.nanmedian(pd.to_numeric(r.s20, errors="coerce"))))
    return out


def peak_db(x, sr):
    h = int(0.01 * sr)
    p = (x ** 2).sum(1)
    c = np.concatenate([[0], np.cumsum(p)])
    return 10 * np.log10(((c[h:] - c[:-h]) / h).max() + 1e-30)


def knock(build):
    import re
    work = tempfile.mkdtemp(prefix="pm_pknock_")
    def render(events, length):
        js = os.path.join(work, "x.json")
        json.dump({"patch": "init", "length": length, "events": events}, open(js, "w"))
        wav = os.path.join(work, "x.wav")
        subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", wav], check=True, capture_output=True)
        return sf.read(wav, always_2d=True)
    soft = []
    for m in range(36, 85, 4):
        x, sr = render([{"t": 0, "on": m, "vel": 30}], 1.0)
        soft.append(peak_db(x, sr))
    ref = float(np.median(soft))
    x, sr = render([{"t": 0.1, "cc": 64, "value": 127}], 0.6)
    press = peak_db(x, sr) - ref
    x, sr = render([{"t": 0, "cc": 64, "value": 127}, {"t": 0.8, "cc": 64, "value": 0}], 1.4)
    rel = peak_db(x[int(0.7 * sr):], sr) - ref
    print(f"soft notes' median peak {ref:.1f} dBFS; the press {press:+.1f} dB re it (KB: -13 to -8), the release {rel:+.1f} (KB: -6 to +1.5)")
    if "--write" in sys.argv:
        HERE = os.path.dirname(os.path.abspath(__file__))
        src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
        cur = lambda n: float(re.search(n + r" = ([0-9.e-]+);", src).group(1))
        p = os.path.join(HERE, "data", "knock_fit.json")
        k = json.load(open(p))
        k["pedal_press"] = round(cur("kPedalPress") * 10 ** ((-10.5 - press) / 20), 5)
        k["pedal_release"] = round(cur("kPedalRelease") * 10 ** ((-2.5 - rel) / 20), 5)
        json.dump(k, open(p, "w"), indent=1)
        print(f"pedal_press {k['pedal_press']}, pedal_release {k['pedal_release']} kg m/s -> {p}")


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    if "--knock" in sys.argv:
        return knock(build)
    step, vel, dur = int(opt("step", "4")), int(opt("vel", "64")), float(opt("dur", "8"))
    work = tempfile.mkdtemp(prefix="pm_pedal_")
    d = os.path.join(research, "data", "struck_string_measurements")
    rng = np.random.default_rng(1)
    files = {"up": [], "down": []}
    for m in range(22, 105, step):
        for mode in ("up", "down"):
            ev = [{"t": 0, "cc": 64, "value": 127 if mode == "down" else 0}, {"t": 0.05, "on": m, "vel": vel}]
            if mode == "down":
                ev.append({"t": 0.25, "off": m})
            js = os.path.join(work, f"{mode}{m}.json")
            json.dump({"patch": "init", "length": dur, "events": ev}, open(js, "w"))
            raw = os.path.join(work, f"{mode}{m}.wav")
            subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", raw], check=True, capture_output=True)
            x, sr = sf.read(raw, always_2d=True)
            x = x[int(0.05 * sr):]
            x = x + rng.standard_normal(x.shape) * 10 ** (-100 / 20)
            name = os.path.join(work, mode, f"Piano.mf.{NAMES[m % 12]}{m // 12 - 1}.wav")
            os.makedirs(os.path.dirname(name), exist_ok=True)
            sf.write(name, x, sr, subtype="FLOAT")
            files[mode].append(name)
    pp = os.path.join(research, "tools", "analysis", "piano_partials.py")
    res = {}
    for mode in ("up", "down"):
        prefix = os.path.join(work, mode, "model")
        subprocess.run([sys.executable, "-I", pp, f"--procs={os.cpu_count() or 1}", prefix] + files[mode],
                       check=True, capture_output=True)
        res[mode] = summary(pd.read_csv(prefix + "_partials.csv"))
    vu = summary(pd.read_csv(os.path.join(d, "piano_vcsl_steinway_b_partials.csv")))
    vd = summary(pd.read_csv(os.path.join(d, "piano_vcsl_steinway_b_pedal_partials.csv")))
    print("| keys | aftersound, pedal down / up: VCSL / synth | s20, down / up: VCSL / synth | two-stage share up -> down: VCSL / synth |")
    print("|---|---|---|---|")
    for _, _, name in REGS:
        if name not in vu or name not in res["up"]:
            continue
        a, b, s, t = vu[name], vd[name], res["up"][name], res["down"][name]
        print(f"| {name} | {a['s2'] / b['s2']:.2f} / {s['s2'] / t['s2']:.2f} | {b['s20'] / a['s20']:.2f} / {t['s20'] / s['s20']:.2f} | "
              f"{a['two']:.2f} -> {b['two']:.2f} / {s['two']:.2f} -> {t['two']:.2f} |")
    print(f"(renders in {work})")


if __name__ == "__main__":
    main()
