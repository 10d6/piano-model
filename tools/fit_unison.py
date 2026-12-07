"""
Fit what the Iowa recordings don't measure directly about a key's strings: the unisons' spread in
tuning, and how the bridge couples the two polarisations. Targets: the two-stage decay and beating
that instrument-research's piano_partials.py measured on the Iowa Steinway B at ff (KB §10.4, §10.6).

The model is the synth's own (src/model/PianoString.h through libpiano_model_strike.so's
pm_note_env) with the synth's tables (src/PianoTables.h): per key the strings' own loss (the
aftersound's), the bridge conductance (prompt less aftersound), the hammer, the unison pattern.
Each test key's partials are rendered as exact envelopes and measured the way piano_partials.py
measures a recording: the partial's noise floor put at the same SNR as Iowa's partial (L0 - snr_db),
the range used while 8 dB above it, hinge() (its continuous two-line fit, weights 1/(t + 0.3)), the
same two-stage test (knee lowers the weighted RMS by >= 25 % and |s1 - s2| >= 1 dB/s), beat() on the
residual. Then per register (A0-Ab3, A3-Ab5, A5-C8), over the same keys and partials as Iowa's (and since
milestone 5 the s20 medians of partials 1-3 and 4-8 on their own: the decays are bimodal, and a
median over all partials balanced the middle's too-fast low partials against its upper ones):

  two-stage fraction, prompt drop (-s1 tk, dB), knee tk (s), prompt s1 and aftersound s2 (dB/s) of
  two-stage partials, every partial's s20 (the first 20 dB, dB/s: two-stage or not), and the beat
  rate of partials 1-4 that fluctuate >= 1 dB. Partials up to n = 40 (the bass's upper partials
  matter: milestone 2 let them die early).

Fitted (x): the unison spread (cents RMS) at A0, A2, A4 and C7 (log-interpolated between), the
horizontal reactance over the vertical conductance (X_h / G_v: with X_v it splits the polarisations
by the same rad/s on every partial), the bridge's horizontal/vertical conductance ratio, the
cross term as a fraction of the passive limit sqrt(Gv Gh), the vertical reactance over the
conductance (X/G: > 0 spring-like), the blow's tilt (its horizontal share) and the felt's
unevenness between a unison's strings (RMS fraction of K / N), and a scale on the measured bridge
conductance at A0, C4 and C7 (log-interpolated), and the spread of inharmonicity between a unison's
strings (RMS fraction of B; milestone 5: partial n's detuning between the strings then grows as
B n^2, so the upper partials come apart and decay in one slower stage, as Iowa's do), and the slope of the
bridge's conductance above the board's modal range (each partial's conductance follows the generated
board's Re Y below 1.1 kHz, milestone 5; above, the admittance turns reactive): the measured split (prompt b1 less aftersound b1)
comes from the partials with a two-stage decay, which in the bass are the minority most loaded by the
bridge, so it can overstate the bridge there. Nelder-Mead on the summed squared, scaled
differences. (Scales on the measured string and bridge losses were tried as well and
settled within 7 % of 1, so the measured split stands.)

Usage: python3 -I tools/fit_unison.py <instrument-research> <build dir> [--evals=N] [--report]
  --report  only evaluate the current tools/data/unison_fit.json (or the defaults) and print it
Writes tools/data/unison_fit.json. License: MIT.
"""
import sys, os, re, json, ctypes
import numpy as np
from scipy.optimize import minimize
from multiprocessing import Pool

_F = None


def _measure(i, x):          # in a worker (fork): the parent's Fitter is inherited
    return _F.measure(_F.keys[i], np.array(x))

HERE = os.path.dirname(os.path.abspath(__file__))
SR, HOP = 48000.0, 0.01
ANCHORS = [21, 45, 69, 96]
G_ANCHORS = [21, 60, 96]
N_MAX = 40
REGS = [(21, 56, "A0-Ab3"), (57, 80, "A3-Ab5"), (81, 108, "A5-C8")]
V_FF = 4.0


def table(src, name):
    body = re.search(r"\b" + name + r"\[88\](?:\[3\])? = \{(.*?)\n\};", src, re.S).group(1)
    nums = [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:e[-+]?\d+)?", body)]
    return np.array(nums).reshape(88, -1).squeeze()


def load_tables():
    src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
    names = ["kStretchCents", "kB", "kB1", "kB3", "kBridgeG", "kStrings", "kFeltP", "kFeltA", "kHammerMass",
             "kStringMass", "kUnisonPattern", "kStrikePattern", "kBPattern", "kStrikePoint", "kFeltLayerHz"]
    return {n: table(src, n) for n in names}


def hinge_mod(research):
    """hinge() and beat() from piano_partials.py, without running its command line."""
    path = os.path.join(research, "tools", "analysis", "piano_partials.py")
    src = open(path).read()
    ns = {}
    code = "import numpy as np\n"
    for fn in ("hinge", "beat"):
        m = re.search(r"^def " + fn + r"\(.*?(?=^def |\Z)", src, re.S | re.M)
        code += m.group(0) + "\n"
    exec(code, ns)
    return ns["hinge"], ns["beat"]


class Fitter:
    def __init__(self, research, build):
        import pandas as pd
        self.T = load_tables()
        src = open(os.path.join(HERE, "..", "src", "PianoTables.h")).read()
        self.felt_mass = float(re.search(r"kFeltLayerMass = ([0-9.e-]+);", src).group(1))
        self.hinge, self.beat = hinge_mod(research)
        lib = ctypes.CDLL(os.path.join(build, "libpiano_model_strike.so"))
        P = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        lib.pm_note_env.argtypes = [P, P, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, P, ctypes.c_void_p]
        lib.pm_note_env.restype = ctypes.c_int
        self.lib = lib
        d = os.path.join(research, "data", "struck_string_measurements")
        parts = pd.read_csv(os.path.join(d, "piano_iowa_partials.csv"))
        notes = pd.read_csv(os.path.join(d, "piano_iowa_notes.csv"))
        parts = parts[(parts.dyn == "ff") & (parts.n <= N_MAX)]
        dur = notes[notes.dyn == "ff"].groupby("midi").dur_s.max()
        self.keys = []
        for m in list(range(22, 104, 3)):   # every third key with Iowa ff partials
            p = parts[parts.midi == m]
            if len(p) < 1 or m not in dur.index:
                continue
            self.keys.append(dict(midi=m, parts=p, dur=float(min(dur.loc[m], 15.0))))
        self.iowa = self.summary([(k["midi"], k["parts"].to_dict("records")) for k in self.keys])

    def key_params(self, m, x):
        T, i = self.T, m - 21
        spread = float(np.exp(np.interp(m, ANCHORS, x[:4])))
        xh, gh, rho, xr, tilt, unev = x[4], np.exp(x[5]), x[6], x[7], x[8], np.exp(x[9])
        gscale = float(np.exp(np.interp(m, G_ANCHORS, x[10:13])))
        bdev = float(np.exp(x[13])) * T["kBPattern"][i]
        f1 = 440.0 * 2 ** ((m - 69 + 0.01 * T["kStretchCents"][i]) / 12)
        B = T["kB"][i]
        Gv = T["kBridgeG"][i] * gscale
        det = spread * T["kUnisonPattern"][i]
        k = np.array([f1 / np.sqrt(1 + B), B, T["kStrikePoint"][i], T["kStringMass"][i], T["kB1"][i], T["kB3"][i], T["kStrings"][i],
                      det[0], det[1], det[2], Gv * xh, Gv, Gv * gh, Gv * rho * np.sqrt(gh), 16000.0, Gv * xr,
                      bdev[0], bdev[1], bdev[2], float(m), float(x[14])])
        u = unev * T["kStrikePattern"][i]
        h = np.array([T["kHammerMass"][i], T["kFeltP"][i], T["kFeltA"][i], V_FF, tilt, u[0], u[1], u[2],
                      self.felt_mass, T["kFeltLayerHz"][i]])
        return k, h

    def measure(self, key, x):
        """The model's partials for one key, measured like piano_partials.py measures a recording."""
        k, h = self.key_params(key["midi"], x)
        ns = key["parts"].n.astype(int).values
        nP = int(ns.max())
        k[14] = min(16000.0, k[0] * (nP + 8) * np.sqrt(1 + k[1] * (nP + 8) ** 2))   # modes a little past the last partial
        frames = int(key["dur"] / HOP)
        env = np.zeros(nP * frames)
        sr = 24000.0 if k[14] < 0.45 * 24000 else SR       # half the work where every mode fits below 10.8 kHz
        self.lib.pm_note_env(k, h, sr, key["dur"], HOP, nP, env, None)
        env = env.reshape(nP, frames)
        rows = []
        for _, r in key["parts"].iterrows():
            e = 20 * np.log10(env[int(r.n) - 1] + 1e-30)
            j0 = int(np.argmax(e[:int(1.0 / HOP)]))
            fl = e[j0] - float(r.snr_db)
            e = 10 * np.log10(10 ** (e / 10) + 10 ** (fl / 10))
            ok = e[j0:] > fl + 8
            last = j0 + (np.nonzero(~ok)[0][0] if (~ok).any() else len(ok))
            if last - j0 < int(0.15 / HOP):
                continue
            tt = np.arange(last - j0) * HOP
            ee = e[j0:last]
            L0, s1, tk, s2, r2, sone, r1 = self.hinge(tt, ee, 1 / (tt + 0.3))
            two = int(np.isfinite(tk) and r2 <= 0.75 * r1 and abs(s1 - s2) >= 1)
            if not two:
                s1, tk, s2 = sone, np.nan, sone
            fit = L0 + s1 * tt + (0 if not two else (s2 - s1) * np.maximum(tt - tk, 0))
            b0 = int((tk if two else 0.5) / HOP)
            bh, bd = self.beat((ee - fit)[b0:], HOP)
            up = np.maximum.accumulate(ee[::-1])[::-1]          # as piano_partials.py's s20
            j20 = np.nonzero(up < up[0] - 20)[0]
            e20 = j20[0] if len(j20) else len(ee)
            s20 = np.polyfit(tt[:e20], up[:e20], 1)[0] if e20 >= 10 else np.nan
            rows.append(dict(n=int(r.n), s1=s1, s2=s2, tk=tk, two_stage=two, beat_hz=bh, beat_db=bd, s20=s20))
        return rows

    @staticmethod
    def summary(keyrows):
        out = {}
        for lo, hi, name in REGS:
            rs = [r for m, rows in keyrows if lo <= m <= hi for r in rows]
            if not rs:
                continue
            two = [r for r in rs if r["two_stage"] == 1 and np.isfinite(float(r["tk"] or np.nan))]
            f = lambda v: float(v) if v not in ("", None) else np.nan
            drop = [-f(r["s1"]) * f(r["tk"]) for r in two]
            beats = [f(r["beat_hz"]) for r in rs if r["n"] <= 4 and f(r["beat_db"]) >= 1 and np.isfinite(f(r["beat_hz"]))]
            out[name] = dict(n=len(rs), two=len(two) / len(rs), drop=np.nanmedian(drop) if drop else np.nan,
                             tk=np.nanmedian([f(r["tk"]) for r in two]) if two else np.nan,
                             s2=np.nanmedian([f(r["s2"]) for r in two]) if two else np.nan,
                             s1=np.nanmedian([f(r["s1"]) for r in two]) if two else np.nan,
                             beat=np.nanmedian(beats) if beats else np.nan,
                             s20=np.nanmedian([f(r["s20"]) for r in rs]),
                             s20lo=np.nanmedian([f(r["s20"]) for r in rs if r["n"] <= 3] or [np.nan]),
                             s20mid=np.nanmedian([f(r["s20"]) for r in rs if 4 <= r["n"] <= 8] or [np.nan]))
        return out

    def model_summary(self, x):
        global _F
        _F = self
        with Pool(min(len(self.keys), os.cpu_count() or 1)) as pool:
            rows = pool.starmap(_measure, [(i, tuple(x)) for i in range(len(self.keys))])
        return self.summary([(k["midi"], r) for k, r in zip(self.keys, rows)])

    def cost(self, x):
        c = self._cost(x)
        self.n_eval = getattr(self, "n_eval", 0) + 1
        if c < getattr(self, "best", 1e99):
            self.best = c
            print(f"  eval {self.n_eval}: cost {c:.1f}  x {np.round(x, 3).tolist()}", flush=True)
        return c

    def _cost(self, x):
        if not (-1.0 <= x[6] <= 1.0) or abs(x[7]) > 20 or not (0 <= x[8] <= 0.5) or not (-6 <= x[9] <= -0.5) or \
                np.any(np.abs(x[10:13]) > np.log(2)) or abs(x[4]) > 20 or np.any(np.abs(x[:4]) > 3) or abs(x[4]) > 5 or not (-6 <= x[5] <= 0) or \
                not (np.log(1e-4) <= x[13] <= np.log(0.2)) or not (0 <= x[14] <= 3):
            return 1e6
        s = self.model_summary(x)
        c = 0.0
        for name, t in self.iowa.items():
            m = s[name]
            c += ((m["two"] - t["two"]) / 0.08) ** 2
            for key, scale in (("drop", 3.0), ("s2", 1.5), ("s1", 4.0), ("s20", 1.0), ("s20lo", 2.0), ("s20mid", 2.0)):
                if np.isfinite(t[key]):
                    c += ((m[key] - t[key]) / scale) ** 2 if np.isfinite(m[key]) else 25
            for key in ("tk", "beat"):
                if np.isfinite(t[key]):
                    c += (np.log(m[key] / t[key]) / 0.3) ** 2 if np.isfinite(m[key]) and m[key] > 0 else 25
        return c


def x_from(fit):
    gh = fit["gh_ratio"]
    rho = fit["gvh_ratio"] / np.sqrt(gh) if gh > 0 else 0
    return np.r_[np.log(np.interp(ANCHORS, fit["anchors"], fit["cents"])), fit.get("xh_ratio", 0.0), np.log(gh), rho, fit.get("x_ratio", 0.0),
                 fit.get("tilt", 0.05), np.log(fit.get("uneven", 0.1)),
                 np.log(np.interp(G_ANCHORS, fit.get("g_anchors", G_ANCHORS), fit.get("g_scale", [1.0, 1.0, 1.0]))),
                 np.log(max(fit.get("b_spread", 0.01), 1e-4)), fit.get("g_slope", 0.5)]


def fit_from(x):
    gh = float(np.exp(x[5]))
    return dict(anchors=ANCHORS, cents=[float(np.exp(v)) for v in x[:4]], xh_ratio=float(x[4]),
                gh_ratio=gh, gvh_ratio=float(x[6] * np.sqrt(gh)), x_ratio=float(x[7]),
                tilt=float(x[8]), uneven=float(np.exp(x[9])),
                g_anchors=G_ANCHORS, g_scale=[float(np.exp(v)) for v in x[10:13]], b_spread=float(np.exp(x[13])), g_slope=float(x[14]))


def report(F, x, label):
    s = F.model_summary(x)
    print(f"\n{label}")
    print("| keys | partials | two-stage: Iowa / model | prompt drop dB | knee s | prompt dB/s | aftersound dB/s | s20, all partials dB/s | s20 n 1-3 | s20 n 4-8 | beat Hz (p1-4) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|")
    for name, t in F.iowa.items():
        m = s[name]
        print(f"| {name} | {t['n']} | {t['two']:.2f} / {m['two']:.2f} | {t['drop']:.1f} / {m['drop']:.1f} | {t['tk']:.2f} / {m['tk']:.2f} | "
              f"{t['s1']:.1f} / {m['s1']:.1f} | {t['s2']:.1f} / {m['s2']:.1f} | {t['s20']:.1f} / {m['s20']:.1f} | "
              f"{t['s20lo']:.1f} / {m['s20lo']:.1f} | {t['s20mid']:.1f} / {m['s20mid']:.1f} | {t['beat']:.2f} / {m['beat']:.2f} |")
    return s


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    evals = next((int(a.split("=")[1]) for a in sys.argv if a.startswith("--evals=")), 150)
    F = Fitter(*args)
    path = os.path.join(HERE, "data", "unison_fit.json")
    sys.path.insert(0, HERE)
    from make_tables import load_unison_fit
    x0 = x_from(load_unison_fit())
    print(f"{len(F.keys)} keys; start cost {F.cost(x0):.1f}")
    report(F, x0, "start")
    if "--report" in sys.argv:
        return
    step = np.array([0.4, 0.4, 0.4, 0.4, 1.0, 0.5, 0.2, 1.0, 0.03, 0.5, -0.6, -0.4, -0.4, 0.7, 0.5])
    sim = np.vstack([x0] + [x0 + np.eye(len(step))[i] * step[i] for i in range(len(step))])
    r = minimize(F.cost, x0, method="Nelder-Mead", options=dict(initial_simplex=sim, maxfev=evals, xatol=0.02, fatol=0.05))
    print(f"\nNelder-Mead: {r.nfev} evaluations, cost {r.fun:.1f}")
    s = report(F, r.x, "fitted")
    fit = fit_from(r.x)
    fit.update(cost=float(r.fun), evaluations=int(r.nfev), iowa=F.iowa, model=s)
    json.dump(fit, open(path, "w"), indent=1, default=float)
    print("\n" + json.dumps({k: fit[k] for k in ("anchors", "cents", "xh_ratio", "gh_ratio", "gvh_ratio", "x_ratio", "tilt", "uneven", "g_anchors", "g_scale", "b_spread", "g_slope")}))


if __name__ == "__main__":
    main()
