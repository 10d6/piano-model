"""
One felt hammer for the whole keyboard, fitted to how every partial changes between dynamics on the
Iowa Steinway B (instrument-research KB §10.12), with smooth curves along the keyboard instead of
free values per key.

Why. instrument-research's hammer_fit.py fits each key on its own: p, the felt's stiffness a and
the hammer/string mass ratio r. p comes out well (median 2.25), but a and r trade against each
other (contact time against the string's reflections) and jump by 10x between neighbouring keys,
with contact times either ~1 ms or ~5 ms. A playable piano needs a hammer that changes smoothly
from key to key, so this fits the same model and the same residuals to all keys at once with:

    p(t)     = p0 + p1 t                       t = (midi - 60) / 24
    log a(t) = a0 + a1 t + a2 t^2
    log r(t) = log r_prior(midi) + r0 + r1 t   r_prior: hammer_fit.py's literature hammer mass
                                               over the strings' (750 N, Bensa's lengths, 1-3 strings)

plus each key's pp and mf hammer speeds (the player's, nuisance parameters; ff is 4 m/s, the
convention that removes the speed/stiffness scaling, KB §10.12). The strike is the synth's own C++
(tools/strike_capi.cpp, bit-identical to hammer_fit.py's), called through ctypes.

Usage (needs a build with libpiano_model_strike.so and an instrument-research checkout):
  python3 -I tools/fit_hammer.py <instrument-research> <build dir> <out.json>
Writes the coefficients and per-key results to out.json and prints a report.
License: MIT.
"""
import sys, os, json, ctypes
import numpy as np
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix

V_REF, X0, FS = 4.0, 0.12, 192000.0


def strike_point(midi):
    """Each key's strike point: tools/data/strike_fit.json (tools/fit_strike.py), else 0.12."""
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "strike_fit.json")
    if not os.path.exists(p):
        return X0
    f = json.load(open(p))
    return float(np.interp(midi, f["anchors"], f["x0"]))


def strike_lib(build):
    lib = ctypes.CDLL(os.path.join(build, "libpiano_model_strike.so"))
    D = ctypes.c_double
    arr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.pm_strike.argtypes = [D] * 9 + [ctypes.c_int, arr, arr]
    lib.pm_strike.restype = ctypes.c_int
    return lib


class Model:
    def __init__(self, lib, hf, keys):
        self.lib, self.hf, self.keys = lib, hf, keys
        self.t = np.array([(k["midi"] - 60) / 24 for k in keys])
        self.lrp = np.array([np.log(hf.start_ratio(k["midi"], k["f0"])) for k in keys])

    def strike(self, k, r, a, p, v):
        nmax = int(k["n"].max())
        amp, st = np.zeros(nmax), np.zeros(4)
        self.lib.pm_strike(k["f0"], k["B"], strike_point(k["midi"]), r, a, p, v, FS, 16000.0, nmax, amp, st)
        return 20 * np.log10(amp[k["n"] - 1] + 1e-30), st[0]

    @staticmethod
    def curves(g, t, lrp):
        p = g[0] + g[1] * t
        la = g[2] + g[3] * t + g[4] * t * t
        lr = lrp + g[5] + g[6] * t
        return p, la, lr

    def abs_resid(self, j, g):
        k = self.abs_keys[j]
        t = (k["midi"] - 60) / 24
        p, la, lr = self.curves(g, t, np.log(self.hf.start_ratio(k["midi"], k["f0"])))
        S = self.strike(k, np.exp(lr), np.exp(la), p, V_REF)[0]
        A = k["L"] - S
        A = A - A.mean()
        return ABS_W * np.where(np.isfinite(A), A, 100.0)

    def key_resid(self, i, g, lv, dyn_idx=None):
        k = self.keys[i]
        p, la, lr = self.curves(g, self.t[i], self.lrp[i])
        L = k["L"] if dyn_idx is None else k["L"][dyn_idx]
        S = np.array([self.strike(k, np.exp(lr), np.exp(la), p, np.exp(l))[0] for l in lv])
        E = L - S
        E = E - E.mean(0)
        return np.where(np.isfinite(E), E, 100.0).ravel()


LINEAR = False
ABS_W = 0.0        # weight of the absolute spectral shape at ff (--absolute=W): milestone 5
ABS_N = 16         # partials per key in it


def absolute_keys(research, path_fit):
    """Every Iowa key at ff with >= 3 partials (n <= ABS_N): the recording's levels less the path
    measured at milestone 4 (tools/data/path_fit.json: the radiation filter, the smooth board being flat),
    so what the hammer must give is L - R(f) - 20 log n (the bridge force is kappa_n q_n, kappa ∝ n),
    up to a level per key (the path's gain, fitted afterwards)."""
    import pandas as pd
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from fit_path import radiation_db
    pf = json.load(open(path_fit))
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "PianoTables.h")).read()
    import re
    tab = lambda n: np.array([float(v) for v in re.search(n + r"\[88\] = \{([^}]*)\}", src).group(1).replace("\n", " ").split(",")])
    B, cents = tab("kB"), tab("kStretchCents")
    parts = pd.read_csv(os.path.join(research, "data", "struck_string_measurements", "piano_iowa_partials.csv"))
    parts = parts[(parts.dyn == "ff") & (parts.n <= ABS_N) & (parts.snr_db > 10)]
    out = []
    for m, g in parts.groupby("midi"):
        if len(g) < 3:
            continue
        g = g.sort_values("n")
        i = m - 21
        f1 = 440.0 * 2 ** ((m - 69 + cents[i] / 100) / 12)
        n = g.n.values.astype(int)
        L = g.L0_dbfs.values - radiation_db(g.f_hz.values, pf["hp_hz"], pf["hp_stages"], pf["shelf_hz"], pf["shelf_db"]) - 20 * np.log10(n)
        out.append(dict(midi=int(m), f0=f1 / np.sqrt(1 + B[i]), B=B[i], n=n, L=L))
    return out


def absolute_report(model, g):
    """The absolute shape's RMS (dB) per register at ff, and partials 3-6 against the fundamental."""
    w = ABS_W
    rows = []
    for j, k in enumerate(model.abs_keys):
        e = model.abs_resid(j, g) / w
        rows.append((k["midi"], float(np.sqrt(np.mean(e ** 2)))))
    for lo, hi in [(21, 44), (45, 56), (57, 68), (69, 80), (81, 108)]:
        v = [r for m, r in rows if lo <= m <= hi]
        if v:
            print(f"  absolute shape, keys {lo}-{hi}: RMS {np.sqrt(np.mean(np.square(v))):.2f} dB ({len(v)} keys)")


def fit(model, g0, nd, dyn_idx=None):
    """Global coefficients g (7) + per-key log speeds for the nd-1 softer dynamics."""
    K = len(model.keys)
    sizes = [len(k["n"]) * nd for k in model.keys]
    off = np.r_[0, np.cumsum(sizes)]

    def unpack(x):
        return x[:7], x[7:].reshape(K, nd - 1)

    absk = getattr(model, "abs_keys", []) if ABS_W > 0 else []
    nabs = sum(len(k["n"]) for k in absk)

    def resid(x):
        g, lv = unpack(x)
        r = [model.key_resid(i, g, np.r_[lv[i], np.log(V_REF)], dyn_idx) for i in range(K)]
        r += [model.abs_resid(j, g) for j in range(len(absk))]
        return np.concatenate(r)

    sp = lil_matrix((off[-1] + nabs, 7 + K * (nd - 1)), dtype=int)
    for i in range(K):
        sp[off[i]:off[i + 1], :7] = 1
        sp[off[i]:off[i + 1], 7 + i * (nd - 1): 7 + (i + 1) * (nd - 1)] = 1
    sp[off[-1]:, :7] = 1
    # starting speeds from the two lowest partials' level against the loudest dynamic
    lv0 = []
    for k in model.keys:
        L = k["L"] if dyn_idx is None else k["L"][dyn_idx]
        lv0.append(np.log(V_REF) + (L[:-1, :2] - L[-1, :2]).mean(1) / 20 * np.log(10))
    x0 = np.r_[g0, np.concatenate(lv0)]
    lo = np.r_[[1.0, -2, 0, -10, -10, -6, -6], [np.log(0.02)] * (K * (nd - 1))]
    hi = np.r_[[6.0, 2, 14, 10, 10, 6, 6], [np.log(V_REF * 1.5)] * (K * (nd - 1))]
    if LINEAR:
        x0[4], lo[4], hi[4] = 0.0, -1e-9, 1e-9
    x0 = np.clip(x0, lo + 1e-6, hi - 1e-6) if not LINEAR else np.r_[np.clip(x0[:4], lo[:4] + 1e-6, hi[:4] - 1e-6), 0.0, np.clip(x0[5:], lo[5:] + 1e-6, hi[5:] - 1e-6)]
    s = least_squares(resid, x0, bounds=(lo, hi), jac_sparsity=sp, diff_step=0.01, max_nfev=60, x_scale="jac")
    g, lv = unpack(s.x)
    return g, lv, s


def coarse_start(model, nd):
    """A coarse grid over the stiffness's level and slope and the mass ratio's level, at p = 2.25
    and speeds from the levels: the landscape has local minima."""
    best = []
    sub = list(range(0, len(model.keys), 4))     # every 4th key: enough to place the grid
    for a0 in np.log(np.geomspace(300, 60000, 9)):
        for a1 in (0.0, 1.0, 2.0):
            for r0 in (-1.0, 0.0, 1.0):
                g = np.array([2.25, 0, a0, a1, 0, r0, 0])
                c = 0.0
                for i in sub:
                    k = model.keys[i]
                    lv = np.log(V_REF) + (k["L"][:-1, :2] - k["L"][-1, :2]).mean(1) / 20 * np.log(10)
                    c += np.sum(model.key_resid(i, g, np.r_[lv, np.log(V_REF)]) ** 2)
                best.append((c, g))
    best.sort(key=lambda b: b[0])
    return [b[1] for b in best[:3]]


def main(research, build, out):
    sys.path.insert(0, os.path.join(research, "tools", "analysis"))
    import hammer_fit as hf
    prefix = os.path.join(research, "data", "struck_string_measurements", "piano_iowa")
    keys = hf.load(prefix)
    model = Model(strike_lib(build), hf, keys)
    if ABS_W > 0:
        model.abs_keys = absolute_keys(research, os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "path_fit.json"))
        print(f"absolute shape at ff, weight {ABS_W}: {len(model.abs_keys)} keys, {sum(len(k['n']) for k in model.abs_keys)} partials")
    nd = 3
    print(f"{len(keys)} keys, {sum(len(k['n']) for k in keys)} partials x {nd} dynamics")

    starts = coarse_start(model, nd)
    fits = []
    for g0 in starts:
        g, lv, s = fit(model, g0, nd)
        fits.append((s.cost, g, lv))
        print(f"  start a0 {g0[2]:.2f} a1 {g0[3]:.1f} r0 {g0[5]:.1f} -> cost {s.cost:.1f} rms {np.sqrt(np.mean(s.fun ** 2)):.3f}")
    cost, g, lv = min(fits, key=lambda f: f[0])
    if ABS_W > 0:
        absolute_report(model, g)

    # per-key results: residual RMS, contact times, against hammer_fit.py's free per-key fits
    import pandas as pd
    hk = pd.read_csv(prefix + "_hammer.csv").set_index("midi")
    rows = []
    for i, k in enumerate(keys):
        p, la, lr = model.curves(g, model.t[i], model.lrp[i])
        e = model.key_resid(i, g, np.r_[lv[i], np.log(V_REF)])
        tc = [model.strike(k, np.exp(lr), np.exp(la), p, v)[1] * 1e3 for v in np.exp(np.r_[lv[i], np.log(V_REF)])]
        h = hk.loc[k["midi"]] if k["midi"] in hk.index else None
        rows.append(dict(midi=k["midi"], note=k["note"], p=p, a=float(np.exp(la)), r=float(np.exp(lr)),
                         v_pp=float(np.exp(lv[i][0])), v_mf=float(np.exp(lv[i][1])),
                         contact_pp=tc[0], contact_mf=tc[1], contact_ff=tc[2],
                         rms=float(np.sqrt(np.mean(e ** 2))),
                         rms_perkey=float(h.rms) if h is not None else np.nan,
                         rms_level=float(h.rms_level) if h is not None else np.nan,
                         rms_p1=float(h.rms_p1) if h is not None else np.nan))
    df = pd.DataFrame(rows)

    # hold-out: fit on pp and ff only, predict mf (its speed from its two lowest partials' level),
    # against interpolating the pp and ff spectra in dB by the same level (hammer_fit.py's test)
    gh, lvh, _ = fit(model, g, 2, dyn_idx=[0, 2])
    ho = []
    for i, k in enumerate(keys):
        p, la, lr = model.curves(gh, model.t[i], model.lrp[i])
        L = k["L"]
        S2 = np.array([model.strike(k, np.exp(lr), np.exp(la), p, v)[0] for v in (np.exp(lvh[i][0]), V_REF)])
        c = (L[[0, 2]] - S2).mean(0)
        target = L[1, :2].mean()
        grid = np.geomspace(0.02, V_REF * 1.5, 60)
        lows = np.array([model.strike(k, np.exp(lr), np.exp(la), p, v)[0][:2].mean() for v in grid]) + c[:2].mean()
        vj = float(np.interp(target, lows, grid)) if np.all(np.diff(lows) > 0) else grid[np.argmin(np.abs(lows - target))]
        pred = model.strike(k, np.exp(lr), np.exp(la), p, vj)[0] + c
        w = (target - L[0, :2].mean()) / (L[2, :2].mean() - L[0, :2].mean() + 1e-9)
        naive = L[0] + w * (L[2] - L[0])
        ho.append((np.sqrt(np.mean((pred - L[1])[2:] ** 2)), np.sqrt(np.mean((naive - L[1])[2:] ** 2))))
    ho = np.array(ho)
    df["holdout_phys"], df["holdout_naive"] = ho[:, 0], ho[:, 1]

    # the curves over the whole keyboard, with the contact times they give at the fitted speeds
    names = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
    vpp, vmf = float(np.median(df.v_pp)), float(np.median(df.v_mf))
    curve = []
    for m in range(21, 109):
        t = (m - 60) / 24
        f0 = 440.0 * 2 ** ((m - 69) / 12)
        p, la, lr = model.curves(g, t, np.log(hf.start_ratio(m, f0)))
        B = float(np.exp(np.interp(m, [21, 48, 96, 108], np.log([3e-4, 1.1e-4, 7e-3, 2e-2]))))
        k = dict(f0=f0, B=B, n=np.arange(1, 3), midi=m)
        tc = [model.strike(k, np.exp(lr), np.exp(la), p, v)[1] * 1e3 for v in (vpp, vmf, V_REF)]
        curve.append(dict(midi=m, note=f"{names[m % 12]}{m // 12 - 1}", p=float(p), a=float(np.exp(la)),
                          r=float(np.exp(lr)), contact_ms=[round(x, 3) for x in tc]))

    res = dict(model="p = p0 + p1 t; log a = a0 + a1 t + a2 t^2; log r = log r_prior + r0 + r1 t; t = (midi - 60) / 24",
               coefficients=dict(zip(["p0", "p1", "a0", "a1", "a2", "r0", "r1"], [float(x) for x in g])),
               x0=("per key, tools/data/strike_fit.json" if os.path.exists(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "strike_fit.json")) else X0), v_ref=V_REF, speed_ratio_pp=float(np.median(df.v_pp) / V_REF),
               speed_ratio_mf=float(np.median(df.v_mf) / V_REF),
               rms=float(np.sqrt(np.mean(df.rms ** 2))),
               keys=df.round(4).to_dict(orient="records"), curve=curve)
    json.dump(res, open(out, "w"), indent=1)

    # report
    print("\ncoefficients:", {k_: round(v, 4) for k_, v in res["coefficients"].items()})
    print(f"speeds (median): pp {vpp:.3f}, mf {vmf:.3f}, ff {V_REF} m/s  (ratios {vpp / V_REF:.3f}, {vmf / V_REF:.3f})")
    print("\n| keys | n | RMS (dB): level only / p = 1 / per-key free fit / smooth hammer | contact ms pp / mf / ff | hold-out: physics / interpolation |")
    print("|---|---|---|---|---|")
    for lo_, hi_ in [(21, 35), (36, 47), (48, 59), (60, 71), (72, 83)]:
        s_ = df[(df.midi >= lo_) & (df.midi <= hi_)]
        if not len(s_):
            continue
        print(f"| {names[lo_ % 12]}{lo_ // 12 - 1}-{names[hi_ % 12]}{hi_ // 12 - 1} | {len(s_)} | "
              f"{s_.rms_level.median():.2f} / {s_.rms_p1.median():.2f} / {s_.rms_perkey.median():.2f} / {s_.rms.median():.2f} | "
              f"{s_.contact_pp.median():.2f} / {s_.contact_mf.median():.2f} / {s_.contact_ff.median():.2f} | "
              f"{s_.holdout_phys.median():.2f} / {s_.holdout_naive.median():.2f} |")
    print(f"| all | {len(df)} | {df.rms_level.median():.2f} / {df.rms_p1.median():.2f} / {df.rms_perkey.median():.2f} / {df.rms.median():.2f} | "
          f"{df.contact_pp.median():.2f} / {df.contact_mf.median():.2f} / {df.contact_ff.median():.2f} | "
          f"{df.holdout_phys.median():.2f} / {df.holdout_naive.median():.2f} |")
    print(f"\nhold-out: physics better on {(df.holdout_phys < df.holdout_naive).sum()} of {len(df)} keys")
    print("\ncurve (every 6th key): midi note p a r contact pp/mf/ff ms")
    for c in curve[::6] + [curve[-1]]:
        print(f"  {c['midi']} {c['note']:4s} {c['p']:.2f} {c['a']:9.0f} {c['r']:.3f} {c['contact_ms']}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    LINEAR = "--linear" in sys.argv
    ABS_W = next((float(a.split("=")[1]) for a in sys.argv if a.startswith("--absolute=")), 0.0)
    if len(args) != 3:
        sys.exit(__doc__)
    main(*args)
