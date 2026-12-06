"""
Fit the key's knock (Synth.cpp: the key's momentum stopped by the keybed, a half-sine force pulse into
the board) to the Iowa Steinway B, where nothing else is there to hear: from C6 up every partial is
above 1 kHz, so what a recording has below 700 Hz in its attack (0-80 ms) is the knock and the board,
less the room's floor (the same band in the recording's last 0.5 s).

For each key (C6 up) and dynamic, the recording's ratio of that low band to its partials (above
900 Hz, the same window), against the synth's with key noise off and at 100 %. The knock adds
(nearly) incoherently, so the level x that matches is x^2 = (ratio_rec x high_syn - low_off) /
(low_on - low_off); the fitted momentum scale is the tables' kKnockMass x the median of x. Its
spread over the dynamics says whether the knock's momentum scales with the hammer's speed, as the
model has it. Also prints the octave bands' shape (KB §10.13: 125-500 Hz, -20 dB at 1 kHz).

The release's knock isn't fitted: it is the damper's felt (a 25 g head) landing on the strings at a
free fall's 0.31 m/s (from 5 mm), carried to the bridge (Synth.cpp). It is checked against the VCSL
Steinway B's key-and-damper noise (KB §10.13) by that measurement's own method (piano_release.py: the
first 60 ms after key-up, outside ±2 % of every partial, against the partials): mf, let go after 1 s.
That measure counts the partials' own leakage from a 60 ms window as noise, which in the bass is most
of it, so it bounds the knock rather than measuring it.

Usage: python3 -I tools/fit_knock.py <instrument-research> <build dir> [--write]
  --write  update tools/data/knock_fit.json (then run make_tables.py)
License: MIT.
"""
import sys, os, json, re, tempfile, subprocess
import numpy as np
import scipy.signal as sig

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import score as S   # noqa: E402

WIN = (0.0, 0.08)
LOW = (80.0, 700.0)
HIGH = (900.0, 20000.0)
BANDS = [125, 250, 500]   # (1 kHz holds C6-F6's own fundamentals)


def band_energy(x, lo, hi, t0=None, t1=None):
    sos = sig.butter(4, [lo, min(hi, 0.45 * S.SR)], btype="band", fs=S.SR, output="sos")
    y = sig.sosfilt(sos, x.sum(1))
    a = int((t0 or 0) * S.SR)
    b = len(y) if t1 is None else int(t1 * S.SR)
    return float(np.mean(y[a:b] ** 2))


def render(build, tmp, m, dyn, noise):
    js = os.path.join(tmp, f"k{m}{dyn}{noise}.json")
    wav = os.path.join(tmp, f"k{m}{dyn}{noise}.wav")
    json.dump({"patch": "init", "length": 1.0, "params": {"key.noise": noise},
               "events": [{"t": 0, "on": m, "vel": S.VEL[dyn]}]}, open(js, "w"))
    subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", wav], check=True, capture_output=True)
    return S.load(wav)


VCSL_RELEASE_DB = {"F2-E3": 0.3, "F3-E4": -0.3, "F4-E5": 2.4}   # dampers.md, Steinway B
REGS = {"F2-E3": (41, 52), "F3-E4": (53, 64), "F4-E5": (65, 76)}


def release_ratio(build, tmp, m, noise, B, cents):
    js = os.path.join(tmp, f"rel{m}_{noise}.json")
    wav = os.path.join(tmp, f"rel{m}_{noise}.wav")
    json.dump({"patch": "init", "length": 1.3, "params": {"key.noise": noise},
               "events": [{"t": 0, "on": m, "vel": 64}, {"t": 1.0, "off": m}]}, open(js, "w"))
    subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", wav], check=True, capture_output=True)
    x = S.load(wav).sum(1)
    L = int(0.06 * S.SR)
    N = 1 << 15
    seg = x[int(1.0 * S.SR):int(1.0 * S.SR) + L] * np.hanning(L)
    P = np.abs(np.fft.rfft(seg, N)) ** 2
    f = np.fft.rfftfreq(N, 1 / S.SR)
    f1 = 440 * 2 ** ((m - 69 + cents / 100) / 12)
    f0 = f1 / np.sqrt(1 + B)
    mask = np.zeros_like(f, bool)                  # piano_release.py's notches, exactly
    for n in range(1, int(0.45 * S.SR / f0) + 1):
        fn = n * f0 * np.sqrt(1 + B * n * n)
        mask |= np.abs(f - fn) <= 0.02 * fn + 2 * S.SR / N
    return P[mask].sum(), P[~mask].sum()


def check_release(build, tmp, tables):
    tab = lambda n: np.array([float(v) for v in re.search(n + r"\[88\] = \{([^}]*)\}", tables).group(1).replace("\n", " ").split(",")])
    B, cents = tab("kB"), tab("kStretchCents")
    for name, (lo, hi) in REGS.items():
        r = []
        for m in range(lo, hi + 1, 2):
            p, n1 = release_ratio(build, tmp, m, 100, B[m - 21], cents[m - 21])
            _, n0 = release_ratio(build, tmp, m, 0, B[m - 21], cents[m - 21])
            r.append((10 * np.log10(n1 / p), 10 * np.log10(n0 / p)))
        print(f"  {name}: noise vs partials {np.median([a for a, _ in r]):+.1f} dB, without the knock "
              f"{np.median([b for _, b in r]):+.1f} (VCSL {VCSL_RELEASE_DB[name]:+.1f})")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    S.G["files"] = S.iowa_files(research)
    tmp = tempfile.mkdtemp(prefix="pm_knock_")
    tables = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    mass = float(re.search(r"kKnockMass = ([0-9.e-]+);", tables).group(1))
    xs = {d: [] for d in S.VEL}
    shape_rec, shape_syn = [], []
    for (m, dyn), path in sorted(S.G["files"].items()):
        if m < 84:
            continue
        full = S.load(path)
        r = S.onset_trim(full)
        floor = band_energy(full[-int(0.5 * S.SR):], *LOW)
        low_r = band_energy(r, *LOW, *WIN) - floor
        high_r = band_energy(r, *HIGH, *WIN)
        if low_r <= 0 or high_r <= 0:
            continue
        off = render(build, tmp, m, dyn, 0)
        on = render(build, tmp, m, dyn, 100)
        lo0, lo1, hi_s = band_energy(off, *LOW, *WIN), band_energy(on, *LOW, *WIN), band_energy(off, *HIGH, *WIN)
        if lo1 <= lo0 * 1.01:
            continue
        x2 = (low_r / high_r * hi_s - lo0) / (lo1 - lo0)
        if x2 > 0:
            xs[dyn].append((m, np.sqrt(x2)))
        e = lambda y, f: band_energy(y, f / np.sqrt(2), f * np.sqrt(2), *WIN)
        shape_rec.append([10 * np.log10(max(e(r, f) - band_energy(full[-int(0.5 * S.SR):], f / np.sqrt(2), f * np.sqrt(2)), 1e-30)) for f in BANDS])
        shape_syn.append([10 * np.log10(max(e(on, f) - e(off, f), 1e-30)) for f in BANDS])
    print("knock level that matches (x the tables' momentum scale), by dynamic: median [quartiles], keys")
    allx = []
    for d, v in xs.items():
        if v:
            a = np.array([x for _, x in v])
            allx += list(a)
            print(f"  {d}: {np.median(a):.3f} [{np.percentile(a, 25):.3f}, {np.percentile(a, 75):.3f}]  n {len(a)}")
    x = float(np.median(allx))
    # the exponent: log x against log speed (each dynamic's median), on the tables' own exponent
    speeds = {d: max(0.05, 4.0 * (S.VEL[d] / 110) ** 1.7) for d in S.VEL}
    ds = [d for d in S.VEL if xs[d]]
    lv = np.log([speeds[d] for d in ds])
    lx = np.log([np.median([x_ for _, x_ in xs[d]]) for d in ds])
    slope, icept = np.polyfit(lv, lx, 1) if len(ds) > 1 else (0.0, np.log(x))
    exp_old = float(re.search(r"kKnockExp = ([0-9.e-]+);", tables).group(1))
    x_ff = float(np.exp(icept + slope * np.log(4.0)))
    print(f"exponent {exp_old:.3f} -> {exp_old + slope:.3f}; level at ff {x_ff:.3f}")
    sr_, ss = np.median(np.array(shape_rec), 0), np.median(np.array(shape_syn), 0)
    print("octave bands, attack, dB re 250 Hz:  " + "  ".join(f"{f}" for f in BANDS))
    print("  recording (knock + board):          " + "  ".join(f"{v - sr_[1]:+.1f}" for v in sr_))
    print("  synth's knock:                      " + "  ".join(f"{v - ss[1]:+.1f}" for v in ss))
    print(f"kKnockMass {mass:.5f} -> {mass * x_ff:.5f} kg")
    print("release (a check, not fitted):")
    check_release(build, tmp, tables)
    if "--write" in sys.argv:
        p = os.path.join(HERE, "data", "knock_fit.json")
        old = json.load(open(p)) if os.path.exists(p) else dict(tau_ms=0.5, release_tau_ms=2.3)
        old["mass"] = round(mass * x_ff, 5)
        old["exp"] = round(exp_old + slope, 4)
        old.pop("return_speed", None)
        old.pop("damper_speed", None)
        old["note"] = f"tools/fit_knock.py: Iowa C6 and up, the attack's band below 700 Hz against the partials; x(ff) {x_ff:.3f} on {mass:.5f}, slope {slope:.3f}"
        json.dump(old, open(p, "w"), indent=1)
        print("wrote", p)


if __name__ == "__main__":
    main()
