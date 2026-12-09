"""
What lies between the synth's strings and the Iowa microphones: for every Iowa key, the recording's
partial levels minus the synth's, both measured by instrument-research's
tools/analysis/piano_partials.py (`L0_dbfs`, the level at the onset), unmodified.

The synth is rendered as it plays (piano_model_render, the key held), with no level matching: its
absolute output is compared. White noise at a low fixed floor is added (analysis only). The result,
P[key, n] = L_iowa - L_synth in dB, is written as CSV (midi, n, f_hz, dyn, P, and the two levels Li, Ls)
for fitting, with <out.csv>.tables.json: the path the synth had when measured (its radiation, gains
and output gain), which tools/fit_path.py undoes.

Usage: python3 -I tools/measure_path.py <instrument-research> <build dir> <out.csv>
         [--dyn=ff,mf,pp] [--step=N] [--dur=S] [--keep=dir]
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
    if len(args) != 3:
        sys.exit(__doc__)
    research, build, out_csv = args
    dyns = opt("dyn", "ff").split(",")
    step = int(opt("step", "1"))
    dur = float(opt("dur", "3"))
    work = opt("keep", None) or tempfile.mkdtemp(prefix="pm_path_")
    os.makedirs(work, exist_ok=True)
    d = os.path.join(research, "data", "struck_string_measurements")
    parts = pd.read_csv(os.path.join(d, "piano_iowa_partials.csv"))
    rng = np.random.default_rng(1)
    files = []
    for dyn in dyns:
        keys = sorted(parts[parts.dyn == dyn].midi.unique())[::step]
        for m in keys:
            sc = {"patch": "init", "length": dur, "events": [{"t": 0, "on": int(m), "vel": VEL[dyn]}]}
            js = os.path.join(work, f"{dyn}{m}.json")
            json.dump(sc, open(js, "w"))
            raw = os.path.join(work, f"{dyn}{m}.wav")
            subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", raw], check=True, capture_output=True)
            x, sr = sf.read(raw, always_2d=True)
            x = x + rng.standard_normal(x.shape) * 10 ** (-120 / 20)
            name = os.path.join(work, f"Piano.{dyn}.{NAMES[m % 12]}{m // 12 - 1}.wav")
            sf.write(name, x, sr, subtype="FLOAT")
            files.append(name)
    pp = os.path.join(research, "tools", "analysis", "piano_partials.py")
    prefix = os.path.join(work, "model")
    subprocess.run([sys.executable, "-I", pp, f"--procs={os.cpu_count() or 1}", prefix] + files, check=True,
                   capture_output=True)
    mp = pd.read_csv(prefix + "_partials.csv")
    j = parts.merge(mp, on=["dyn", "midi", "n"], suffixes=("_i", "_s"))
    j = j[(j.snr_db_i > 10) & (j.snr_db_s > 10)]
    res = pd.DataFrame({"midi": j.midi, "n": j.n, "f_hz": j.f_hz_i, "dyn": j.dyn, "P": j.L0_dbfs_i - j.L0_dbfs_s,
                        "Li": j.L0_dbfs_i, "Ls": j.L0_dbfs_s})
    res.to_csv(out_csv, index=False)
    # the path the synth had when measured (fit_path.py undoes it): the tables' radiation and gains
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "PianoTables.h")).read()
    import re
    num = lambda n: float(re.search(n + r" = ([-0-9.e]+);", src).group(1))
    body = re.search(r"kPathGainDb\[88\] = \{([^}]*)\}", src).group(1)
    tm = re.search(r"kPathTiltDb\[88\] = \{([^}]*)\}", src)
    tilt = [float(x) for x in tm.group(1).replace("\n", " ").split(",")] if tm else [0.0] * 88
    json.dump(dict(hp_hz=num("kRadHpHz"), hp_stages=int(num("kRadHpStages")), shelf_hz=num("kRadShelfHz"),
                   shelf_db=num("kRadShelfDb"), out_gain=num("kOutGain"),
                   gain=[float(x) for x in body.replace("\n", " ").split(",")], tilt=tilt), open(out_csv + ".tables.json", "w"))
    print(f"{len(res)} partials over {res.midi.nunique()} keys -> {out_csv} (renders in {work})")


if __name__ == "__main__":
    main()
