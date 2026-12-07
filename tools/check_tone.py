"""
How the synth's change of tone with dynamics compares with the Iowa Steinway B's, key by key, as the
synth actually plays it: its tables (src/PianoTables.h), its velocity curve (pp = velocity 30,
mf = 64, ff = 110), and its strike code (libpiano_model_strike.so, the same C++).

For each key with a hammer fit (D♭1-E5) and partials present at all three dynamics, the measured
partial levels L[d, n] (instrument-research piano_iowa_partials.csv, `L0_dbfs`) minus the synth's
modal levels S[d, n], less each partial's mean over the dynamics (the unknown path from string to
microphone, the same at every dynamic). What's left is how far the synth's change of each partial
with dynamic (level steps included) is from the recording's. Baselines as in hammer_fit.py: no
model, and one level per dynamic with no change of tone.

Usage: python3 -I tools/check_tone.py <instrument-research> <build dir>
License: MIT.
"""
import sys, os, re, ctypes
import numpy as np

VELS = (30, 64, 110)
KEY_FF, EXP, V_FF = 110 / 127, 1.7, 4.0      # src/Synth.cpp's velocity curve


def table(src, name):
    body = re.search(name + r"\[88\] = \{([^}]*)\}", src).group(1)
    return np.array([float(x) for x in body.replace("\n", " ").split(",")])


def main(research, build):
    sys.path.insert(0, os.path.join(research, "tools", "analysis"))
    import hammer_fit as hf
    keys = hf.load(os.path.join(research, "data", "struck_string_measurements", "piano_iowa"))
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "PianoTables.h")).read()
    T = {n: table(src, n) for n in ("kStretchCents", "kB", "kStringMass", "kHammerMass", "kFeltP", "kFeltA", "kStrikePoint", "kFeltLayerHz")}
    felt_mass = float(re.search(r"kFeltLayerMass = ([0-9.e-]+);", src).group(1))
    lib = ctypes.CDLL(os.path.join(build, "libpiano_model_strike.so"))
    D, P = ctypes.c_double, np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.pm_strike.argtypes = [D] * 9 + [ctypes.c_int, P, P]
    lib.pm_set_felt_layer.argtypes = [D, D]
    speeds = [max(0.05, V_FF * (v / 127 / KEY_FF) ** EXP) for v in VELS]
    rows = []
    for k in keys:
        i = k["midi"] - 21
        f1 = 440 * 2 ** ((k["midi"] - 69 + T["kStretchCents"][i] / 100) / 12)
        B = T["kB"][i]
        r = T["kHammerMass"][i] / T["kStringMass"][i]
        nmax = int(k["n"].max())
        S = []
        for v in speeds:
            amp, st = np.zeros(nmax), np.zeros(4)
            lib.pm_set_felt_layer(felt_mass, T["kFeltLayerHz"][i])
            lib.pm_strike(f1 / np.sqrt(1 + B), B, T["kStrikePoint"][i], r, T["kFeltA"][i], T["kFeltP"][i], v, 192000.0, 16000.0, nmax, amp, st)
            S.append(20 * np.log10(amp[k["n"] - 1] + 1e-30))
        E = k["L"] - np.array(S)
        E -= E.mean(0)
        flat = k["L"] - k["L"].mean(0)
        lev = flat - flat.mean(1, keepdims=True)
        steps_meas = k["L"][:, :4].mean(1)
        steps_syn = np.array(S)[:, :4].mean(1)
        rows.append((k["midi"], k["note"], np.sqrt(np.mean(E ** 2)), np.sqrt(np.mean(flat ** 2)), np.sqrt(np.mean(lev ** 2)),
                     steps_meas[2] - steps_meas[0], steps_syn[2] - steps_syn[0]))
    names = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
    print(f"speeds: pp {speeds[0]:.2f}, mf {speeds[1]:.2f}, ff {speeds[2]:.2f} m/s (velocities {VELS})")
    print("| keys | n | RMS (dB): no model / level only / synth | pp->ff, partials 1-4 (dB): recording / synth |")
    print("|---|---|---|---|")
    arr = np.array([r[2:] for r in rows])
    midi = np.array([r[0] for r in rows])
    for lo, hi in [(21, 35), (36, 47), (48, 59), (60, 71), (72, 83), (21, 108)]:
        sel = (midi >= lo) & (midi <= hi)
        if not sel.any():
            continue
        a = arr[sel]
        lab = "all" if (lo, hi) == (21, 108) else f"{names[lo % 12]}{lo // 12 - 1}-{names[hi % 12]}{hi // 12 - 1}"
        print(f"| {lab} | {sel.sum()} | {np.median(a[:, 1]):.2f} / {np.median(a[:, 2]):.2f} / {np.median(a[:, 0]):.2f} | "
              f"{np.median(a[:, 3]):.1f} / {np.median(a[:, 4]):.1f} |")
    better = int((arr[:, 0] < arr[:, 2]).sum())
    print(f"synth closer than level-only on {better} of {len(rows)} keys")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
