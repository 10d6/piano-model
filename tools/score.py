"""
How different does the synth sound from the Iowa Steinway B? A perceptual distance per key and
dynamic, without listeners: 10d6/piano's tools/measure/perceptual.py ear model, validated there
against the owner's ears, applied to the Iowa recordings (the functions marked [perceptual.py] are
copied from it unchanged).

  1. Mains hum notched out (50 Hz and harmonics); a gammatone filterbank, one band per ERB, 40 Hz-
     16 kHz; each band's power smoothed over 8 ms, read every 2 ms; specific loudness (Zwicker's
     form) with the threshold of hearing, a full-scale sine at 100 dB SPL.
  2. The synth's render gets the recordings' own background added (room noise, from the quiet end of
     the top keys' pp takes), as a listener hears it under every recorded note.
  3. The audible difference per band and frame (less 5 % of the louder, ~1 dB) summed over a window,
     over the recording's loudness there, in %: attack (0-80 ms), early (80-500 ms), sustain (0.5-3 s);
     the score is their mean. Signed per region (low < 500 Hz, mid, high > 4 kHz): + too loud.

The recordings are aligned to their onset. The synth plays the key at velocity 30 / 64 / 110 for
pp / mf / ff, held; each of its two microphones (since milestone 4) against the recording's own (over
the bass and over the treble strings). The Iowa sessions kept the gain fixed, so one playback gain is
set for the synth: its median early level (0-100 ms) at mf equals the recordings'. Everything else,
the balance between keys and between dynamics included, is scored.

Two scores per case: as played (the one playback gain; the balance across keys and dynamics counts)
and level-matched (the synth at the recording's own early level: timbre and decay only).

The yardstick: the recording against itself one dynamic away (pp against mf, mf against ff, ff
against mf), at this dynamic's early level: how different two takes of the same piano sound in
timbre and decay. (Iowa's dynamics are ~10 dB apart, so without matching the level that step would
measure mostly the level.) A level-matched synth nearer its recording than that is very close.

Usage: python3 -I tools/score.py <instrument-research> <build dir> [--keys=21,24,...|--step=N]
                                   [--json=out.json]
       python3 -I tools/score.py --compare a.json b.json
License: MIT (the perceptual.py functions are 10d6/piano's).
"""
import sys, os, json, subprocess, tempfile, csv
from multiprocessing import Pool
import numpy as np
import scipy.signal as sig
import soundfile as sf

SR = 48000
HOP = 0.002
SMOOTH = 0.008
TOL = 0.05
WINDOWS = [("attack", 0.0, 0.08), ("early", 0.08, 0.5), ("sustain", 0.5, 3.0)]
REGIONS = [("low", 0, 500), ("mid", 500, 4000), ("high", 4000, 1e9)]
VEL = {"pp": 30, "mf": 64, "ff": 110}
NEXT = {"pp": "mf", "mf": "ff", "ff": "mf"}
NAMES = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
LENGTH = 3.0


# --- [perceptual.py] ----------------------------------------------------------------------------

def erb_centres(lo=40.0, hi=16000.0, step=1.0):
    e = lambda f: 21.4 * np.log10(1 + 0.00437 * f)
    inv = lambda E: (10 ** (E / 21.4) - 1) / 0.00437
    return inv(np.arange(e(lo), e(hi) + 1e-9, step))


CENTRES = erb_centres()


def band_power(x, sr, fc):
    erb = 24.7 * (4.37e-3 * fc + 1)
    a = np.exp(-2 * np.pi * 1.019 * erb / sr)
    y = x * np.exp(-2j * np.pi * fc * np.arange(len(x)) / sr)
    for _ in range(4):
        y = sig.lfilter([1 - a], [1, -a], y)
    return np.abs(y) ** 2 / 2


def threshold_db(f):
    k = f / 1000.0
    return 3.64 * k ** -0.8 - 6.5 * np.exp(-0.6 * (k - 3.3) ** 2) + 1e-3 * k ** 4


def dehum(x, sr):
    n = len(x)
    N = 2 * n
    X = np.fft.rfft(x, N, axis=0)
    f = np.fft.rfftfreq(N, 1 / sr)
    m = np.zeros(len(f), bool)
    for k in range(1, 41):
        m |= np.abs(f - 50.0 * k) < 1.2
    X[m] = 0
    return np.fft.irfft(X, N, axis=0)[:n]


def band_powers(x, sr=SR, length=LENGTH):
    n = int(length * sr)
    x = np.asarray(x, float)[:n]
    if len(x) < n:
        x = np.concatenate([x, np.zeros((n - len(x), x.shape[1]))])
    x = dehum(x, sr)
    step, L = int(HOP * sr), int(SMOOTH * sr)
    out = []
    for ch in range(x.shape[1]):
        bands = []
        for fc in CENTRES:
            c = np.concatenate([[0.0], np.cumsum(band_power(x[:, ch], sr, fc))])
            idx = np.arange(0, n - L, step)
            bands.append((c[idx + L] - c[idx]) / L)
        out.append(np.array(bands).T)
    return np.array(out)


def specific_loudness(P, spl=100.0):
    thr = 10 ** (threshold_db(CENTRES) / 10)
    E = P * 2 * 10 ** (spl / 10)
    return np.maximum(0.08 * thr ** 0.23 * ((0.5 + 0.5 * E / thr) ** 0.23 - 1), 0)


def distance(Nr, Nm):
    f = min(Nr.shape[1], Nm.shape[1])
    Nr, Nm = Nr[:, :f], Nm[:, :f]
    t = np.arange(f) * HOP + SMOOTH / 2
    diff = Nm - Nr
    aud = np.maximum(np.abs(diff) - TOL * np.maximum(Nr, Nm), 0)
    res, scores = {}, []
    for name, t0, t1 in WINDOWS:
        sel = (t >= t0) & (t < t1)
        ref = Nr[:, sel].sum()
        if not sel.any() or ref <= 0:
            continue
        d = 100 * aud[:, sel].sum() / ref
        res[name] = round(float(d), 2)
        scores.append(d)
        for rn, f0, f1 in REGIONS:
            b = (CENTRES >= f0) & (CENTRES < f1)
            res[f"{name}_{rn}"] = round(float(100 * diff[:, sel][:, :, b].sum() / ref), 2)
    res["score"] = round(float(np.mean(scores)), 2)
    return res

# ------------------------------------------------------------------------------------------------


def to48k(x, sr):
    if sr == SR:
        return x
    from math import gcd
    g = gcd(SR, sr)
    return sig.resample_poly(x, SR // g, sr // g, axis=0)


def onset_trim(x):
    """From 5 ms before the onset: the first 1 ms RMS frame within 15 dB of the loudest (the
    recordings' lead-in has handling noise that a sample threshold, or a lower one at pp, would catch)."""
    h = int(0.001 * SR)
    p = (x[:len(x) // h * h] ** 2).sum(1).reshape(-1, h).mean(1)
    i = int(np.argmax(p > p.max() * 10 ** (-15 / 10))) * h
    return x[max(0, i - int(0.005 * SR)):]


def iowa_files(research):
    """{(midi, dyn): path}, by the measured pitch (piano_iowa_notes.csv relabels misnamed files)."""
    d = os.path.join(research, "data", "struck_string_measurements", "piano_iowa_notes.csv")
    out = {}
    for r in csv.DictReader(open(d)):
        p = os.path.join(research, "audio", "iowa_mis", "piano", r["dyn"], r["file"])
        if os.path.exists(p):
            out[(int(r["midi"]), r["dyn"])] = p
    return out


def load(path):
    x, sr = sf.read(path, always_2d=True)
    return to48k(x, sr)


def early_db(x):
    s = x[:int(0.1 * SR)]
    return 10 * np.log10(np.mean((s ** 2).sum(1)) + 1e-20)


G = {}          # set in workers: research, build, floor, gain, files, tmp


def render(m, dyn, length=LENGTH + 0.3):
    js = os.path.join(G["tmp"], f"k{m}_{dyn}.json")
    wav = os.path.join(G["tmp"], f"k{m}_{dyn}.wav")
    json.dump({"patch": "init", "length": length, "events": [{"t": 0, "on": m, "vel": VEL[dyn]}]}, open(js, "w"))
    subprocess.run([os.path.join(G["build"], "piano_model_render"), js, "--out", wav], check=True, capture_output=True)
    x, sr = sf.read(wav, always_2d=True)
    x = to48k(x, sr)
    if x.shape[1] == 1:
        x = np.repeat(x, 2, axis=1)
    return x


def rec(m, dyn):
    return onset_trim(load(G["files"][(m, dyn)]))


def rec_loudness(m, dyn, gain_db=0.0):
    cache = os.path.join(G["tmp"], f"rec_{m}_{dyn}_{gain_db:+.2f}.npy")
    if os.path.exists(cache):
        return np.load(cache)
    N = specific_loudness(band_powers(rec(m, dyn) * 10 ** (gain_db / 20)))
    np.save(cache, N)
    return N


def case(job):
    m, dyn = job
    Nr = rec_loudness(m, dyn)
    target = early_db(rec(m, dyn))
    y = render(m, dyn)
    x = y * 10 ** (G["gain"] / 20)
    res = distance(Nr, specific_loudness(band_powers(x) + G["floor"][:, None, :]))
    out = dict(midi=m, dyn=dyn, **res)
    # level-matched: the synth at the recording's own early level (timbre and decay only)
    xl = y * 10 ** ((target - early_db(y)) / 20)
    out["matched"] = distance(Nr, specific_loudness(band_powers(xl) + G["floor"][:, None, :]))["score"]
    out["level_db"] = round(early_db(x) - target, 2)
    if (m, NEXT[dyn]) in G["files"]:
        # the yardstick: the recording one dynamic away, at this one's early level
        g = target - early_db(rec(m, NEXT[dyn]))
        out["yardstick"] = distance(Nr, rec_loudness(m, NEXT[dyn], round(g, 2)))["score"]
    return out


def init(g):
    G.update(g)


def summary(rows):
    names = NAMES
    regs = [(21, 47, "A0-B2"), (48, 71, "C3-B4"), (72, 95, "C5-B6"), (96, 108, "C7-C8"), (21, 108, "all")]
    print("| keys | dyn | n | score (attack / early / sustain) | level error dB | level-matched score | yardstick, level-matched | matched closer than yardstick | signed early low / mid / high |")
    print("|---|---|---|---|---|---|---|---|---|")
    for lo, hi, name in regs:
        for dyn in ("pp", "mf", "ff", "all"):
            rs = [r for r in rows if lo <= r["midi"] <= hi and (dyn == "all" or r["dyn"] == dyn)]
            if not rs:
                continue
            med = lambda k: np.nanmedian([r.get(k, np.nan) for r in rs])
            closer = sum(1 for r in rs if "yardstick" in r and r["matched"] < r["yardstick"])
            ny = sum(1 for r in rs if "yardstick" in r)
            print(f"| {name} | {dyn} | {len(rs)} | {med('score'):.1f} ({med('attack'):.0f} / {med('early'):.0f} / {med('sustain'):.0f}) | "
                  f"{med('level_db'):+.1f} | {med('matched'):.1f} | {med('yardstick'):.1f} | {closer} / {ny} | "
                  f"{med('early_low'):+.0f} / {med('early_mid'):+.0f} / {med('early_high'):+.0f} |")


def compare(a, b):
    A = {(r["midi"], r["dyn"]): r for r in json.load(open(a))["rows"]}
    B = {(r["midi"], r["dyn"]): r for r in json.load(open(b))["rows"]}
    common = sorted(set(A) & set(B))
    d = np.array([B[k]["score"] - A[k]["score"] for k in common])
    print(f"{len(common)} cases: median score {np.median([A[k]['score'] for k in common]):.1f} -> "
          f"{np.median([B[k]['score'] for k in common]):.1f}; better on {(d < 0).sum()}, worse on {(d > 0).sum()}")
    worst = sorted(zip(d, common), reverse=True)[:8]
    print("most worse:", ", ".join(f"{NAMES[k[0] % 12]}{k[0] // 12 - 1} {k[1]} {v:+.1f}" for v, k in worst if v > 0))


def main():
    if "--compare" in sys.argv:
        i = sys.argv.index("--compare")
        return compare(sys.argv[i + 1], sys.argv[i + 2])
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    opt = lambda k, d: next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{k}=")), d)
    files = iowa_files(research)
    step = int(opt("step", "1"))
    keys = [int(k) for k in opt("keys", "").split(",") if k] or \
        [m for m in range(21, 109, step) if all((m, d) in files for d in ("pp", "mf", "ff"))]
    tmp = opt("tmp", None) or tempfile.mkdtemp(prefix="pm_score_")
    os.makedirs(tmp, exist_ok=True)
    G.update(research=research, build=build, files=files, tmp=tmp)
    # the recordings' background: the quiet end of the top keys' pp takes
    ps = []
    for m in (105, 106, 107, 108):
        if (m, "pp") in files:
            x = load(files[(m, "pp")])
            ps.append(np.median(band_powers(x[-int(0.4 * SR):], SR, 0.4), axis=1))
    G["floor"] = np.median(np.array(ps), axis=0)
    # one playback gain: the synth's median early level at mf against the recordings'
    lv = [early_db(onset_trim(load(files[(m, "mf")]))) - early_db(render(m, "mf", 0.3)) for m in keys[::3]]
    G["gain"] = float(np.median(lv))
    print(f"{len(keys)} keys x 3 dynamics; playback gain {G['gain']:+.1f} dB; working in {tmp}", flush=True)
    jobs = [(m, d) for m in keys for d in ("pp", "mf", "ff")]
    with Pool(os.cpu_count() or 1, initializer=init, initargs=(dict(G),)) as pool:
        rows = pool.map(case, jobs)
    summary(rows)
    out = opt("json", None)
    if out:
        json.dump(dict(gain_db=G["gain"], rows=rows), open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
