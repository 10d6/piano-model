"""
The damper against the VCSL Steinway B's release samples (instrument-research KB §10.13-10.14), and
the one number about it the measurements don't give directly: how much of its loss reaches the
horizontal polarisation.

The model is the synth's (src/model/PianoString.h via libpiano_model_strike.so, the synth's tables and
tools/data/unison_fit.json): each Steinway release key struck at mf, held 3 s (into its aftersound, as
the release samples were taken), then released; the damper lands after the key's delay with its
rate (kDamperRate) on the vertical polarisation and a fraction of it on the horizontal. Partials 1-6
are measured as tools/analysis/piano_release.py measures a recording: from key-up, the delay to 3 dB
down, the fast fall (a line through the next 20 dB, dB/s), the depth 300 ms after the damper's
arrival, and the residual's slope from 200 ms on, each partial's floor put at its recording's SNR.
Medians per register against the recordings' (piano_vcsl_steinway_b_release_partials.csv).

By default it reports the damper in tools/data/damper_fit.json (its rate on the vertical and the
horizontal polarisation, as fractions of the key's rate: uniform, 1 and 1). --grid scores a grid of
other splits, scored by the fast fall, the depth and the residual's slope, and prints them; it
writes nothing (see damper_fit.json's note for why the split is uniform).

Usage: python3 -I tools/fit_damper.py <instrument-research> <build dir> [--grid]
License: MIT.
"""
import sys, os, json, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REGS = [(21, 40, "A0-E2"), (41, 52, "F2-E3"), (53, 64, "F3-E4"), (65, 76, "F4-E5"), (77, 84, "F5-C6"), (85, 90, "C#6-F#6")]
HOP, HOLD, V_MF = 0.002, 3.0, 1.58
GRID = [(1.0, h) for h in (0.05, 0.2, 0.5, 1.0)] + [(v, 1.0) for v in (0.05, 0.2, 0.5)] + [(1.5, 1.5), (2.0, 0.3), (0.3, 2.0)]


def measure(env_db, snr):
    """piano_release.py's measurements of one partial from key-up (env_db: dB every HOP)."""
    j0 = int(np.argmax(env_db[:int(0.06 / HOP)]))
    L0 = float(env_db[j0])
    floor = L0 - snr
    ee = 10 * np.log10(10 ** (env_db[j0:] / 10) + 10 ** (floor / 10))
    tt = np.arange(len(ee)) * HOP
    if L0 - floor < 15:
        return None
    def first_below(lvl):
        k = np.nonzero(ee < lvl)[0]
        return int(k[0]) if len(k) else None
    i3 = first_below(L0 - 3)
    if i3 is None:
        return None
    i23 = first_below(max(L0 - 23, floor + 6))
    if i23 is None or i23 - i3 < 2:
        return None
    fast = float(np.polyfit(tt[i3:i23 + 1], ee[i3:i23 + 1], 1)[0])
    k300 = i3 + int(0.3 / HOP)
    reached = bool(np.any(ee[:min(k300, len(ee))] < floor + 6))
    d300 = float(L0 - np.median(ee[k300 - 2:k300 + 3])) if k300 + 3 <= len(ee) and not reached else np.nan
    kr = i3 + int(0.2 / HOP)
    okr = np.nonzero(ee[kr:] < floor + 6)[0]
    er = kr + (int(okr[0]) if len(okr) else len(ee) - kr)
    resid = float(np.polyfit(tt[kr:er], ee[kr:er], 1)[0]) if er - kr >= 10 else np.nan
    return dict(delay_ms=tt[i3] * 1000, fast=fast, depth300=d300, resid=resid)


def table(src, name):
    body = re.search(r"\b" + name + r"\[88\] = \{(.*?)\n\};", src, re.S).group(1)
    return np.array([float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?", body)])


def main():
    import pandas as pd
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    report = "--grid" not in sys.argv
    sys.path.insert(0, HERE)
    sys.argv = sys.argv[:1]          # fit_unison reads no arguments of ours
    import fit_unison as fu
    from make_tables import load_unison_fit
    F = fu.Fitter(research, build)
    x = fu.x_from(load_unison_fit())
    src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    rate, delay = table(src, "kDamperRate"), table(src, "kDamperDelay")
    rp = pd.read_csv(os.path.join(research, "data", "struck_string_measurements", "piano_vcsl_steinway_b_release_partials.csv"))
    rp = rp[rp.n <= 6]
    keys = sorted(m for m in rp.midi.unique() if rate[m - 21] > 0)
    meas = {}
    for lo, hi, name in REGS:
        g = rp[(rp.midi >= lo) & (rp.midi <= hi)]
        meas[name] = dict(delay=g.delay_ms.median(), fast=g.fast_db_s.median(), depth=g.depth300_db.median(), resid=g.resid_db_s.median())

    def run(vh):
        fv, fh = vh
        out = {name: dict(delay=[], fast=[], depth=[], resid=[]) for _, _, name in REGS}
        for m in keys:
            k, h = F.key_params(m, x)
            h[3] = V_MF
            k[14] = min(16000.0, k[0] * 14 * np.sqrt(1 + k[1] * 196))
            land = HOLD + delay[m - 21]
            d = np.array([land, fv * rate[m - 21], fh * rate[m - 21]])
            dur = HOLD + 1.5
            frames = int(dur / HOP)
            env = np.zeros(6 * frames)
            F.lib.pm_note_env(k, h, fu.SR, dur, HOP, 6, env, d.ctypes.data)
            env = env.reshape(6, frames)
            snr = rp[rp.midi == m].groupby("n").snr_db.median()
            for n in range(1, 7):
                if n not in snr.index:
                    continue
                e = 20 * np.log10(env[n - 1, int(HOLD / HOP):] + 1e-30)
                r = measure(e, float(snr.loc[n]))
                if r is None:
                    continue
                reg = next(name for lo, hi, name in REGS if lo <= m <= hi)
                out[reg]["delay"].append(r["delay_ms"]); out[reg]["fast"].append(r["fast"])
                out[reg]["depth"].append(r["depth300"]); out[reg]["resid"].append(r["resid"])
        return {name: {k_: float(np.nanmedian(v)) if len(v) else np.nan for k_, v in d_.items()} for name, d_ in out.items()}

    def cost(s):
        c = 0.0
        for name, t in meas.items():
            mm = s[name]
            if np.isfinite(t["depth"]) and np.isfinite(mm["depth"]):
                c += ((mm["depth"] - t["depth"]) / 4.0) ** 2
            if np.isfinite(t["fast"]) and np.isfinite(mm["fast"]):
                c += (np.log(mm["fast"] / t["fast"]) / 0.25) ** 2
            if np.isfinite(t["resid"]) and np.isfinite(mm["resid"]):
                c += ((mm["resid"] - t["resid"]) / 5.0) ** 2
        return c

    path = os.path.join(HERE, "data", "damper_fit.json")
    if report and os.path.exists(path):
        f = json.load(open(path))
        grid = [(f["v_fraction"], f["h_fraction"])]
    else:
        grid = GRID
    results = []
    for vh in grid:
        s = run(vh)
        results.append((cost(s), vh, s))
        print(f"vertical x{vh[0]:.2f}, horizontal x{vh[1]:.2f}: cost {cost(s):.1f}", flush=True)
    c, vh, s = min(results, key=lambda r: r[0])
    print(f"\n{'best of the grid' if not report else 'damper'}: vertical x{vh[0]}, horizontal x{vh[1]}")
    print("| keys | delay ms (rec / synth) | fast fall dB/s | depth at 300 ms dB | residual dB/s |")
    print("|---|---|---|---|---|")
    for name, t in meas.items():
        mm = s[name]
        print(f"| {name} | {t['delay']:.0f} / {mm['delay']:.0f} | {t['fast']:.0f} / {mm['fast']:.0f} | "
              f"{t['depth']:.1f} / {mm['depth']:.1f} | {t['resid']:.1f} / {mm['resid']:.1f} |")



if __name__ == "__main__":
    main()
