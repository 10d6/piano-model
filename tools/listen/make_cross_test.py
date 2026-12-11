#!/usr/bin/env python3
"""A blind listening test of both pianos against their own recordings, as one HTML page
(MUSHRA-style; 10d6/piano's tools/listen/make_test.py and page.html, extended to two pianos).

Its purposes (PLAN.md milestone 12):
  1. How close each synth sounds to the piano it was built from: piano-model (physical) against the
     Iowa MIS Steinway B, 10d6/piano (sampled hybrid) against the Salamander Yamaha C5. The two can't
     be compared on one recording, so each is rated against its own, by the same listener, in one
     session, on the same scale.
  2. Whether piano-model's distance (tools/score.py, 10d6/piano's ear model) orders its builds as the
     listener does: each piano-model trial also holds the milestone-7 build (before the sustain trim
     and the buzz fix, the two changes the score misjudged against the owner's ears).

Each trial is one recorded note. The listener hears the recording as the reference, then rates
unlabelled versions from 0 (nothing like it) to 100 (can't tell it apart), in a random order:
  - the recording itself, hidden;
  - the builds: for an Iowa trial piano-model's (--pm name=path ...), for a Salamander trial
    10d6/piano's (--piano name=path ...), the note dry, played at the recording's dynamic;
  - an anchor: the recording low-passed at 1 kHz, in mono (a known, clearly audible flaw).
Interleaved, piano-model's and 10d6/piano's trials alternate, unlabelled.

Fair to both:
  - every version is brought to its reference's early level (its first 100 ms): the test is of tone
    and decay, not of the level balance across keys and dynamics, which the projects set differently;
  - each synth's version gets its own recordings' background added (the quiet ends of the top keys'
    softest takes: Iowa's hiss, Salamander's mains hum), so the hidden recording can't be told by its
    noise alone. (Test stimuli only: neither synth's signal path holds recorded audio.)
  - one ear model for everything: 10d6/piano's tools/measure/perceptual.py, whose distance for every
    version is written next to the page (<out>.json) for tools/listen/analyze.py.

The page holds short excerpts of the Iowa MIS piano recordings (University of Iowa Electronic Music
Studios, freely usable) and of the Salamander Grand Piano V3 (CC BY 3.0, Alexander Holm), credited
on it. Keep it out of the repository and the synth's page.

    python3 -I tools/listen/make_cross_test.py --research ../instrument-research --piano-repo ../10d6/piano \\
        --sal ../10d6/salamander --pm main=build/piano_model_render --pm m7=/tmp/pm-m7/build/piano_model_render \\
        --piano main=../10d6/piano/build/piano_render --trials 8 --out listen_cross.html

License: MIT.
"""
import argparse
import base64
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import scipy.signal as sig
import soundfile as sf

HERE = Path(__file__).resolve().parent
LENGTH = 3.0
FADE = 0.15
SR = 48000
DYN_VEL = {"pp": 30, "mf": 64, "ff": 110}
NAMES = ["C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"]


def name(m):
    return f"{NAMES[m % 12]}{m // 12 - 1}"


def to48k(x, sr):
    if sr == SR:
        return x
    from math import gcd
    g = gcd(SR, sr)
    return sig.resample_poly(x, SR // g, sr // g, axis=0)


def stereo(x):
    x = np.asarray(x, float)
    return np.repeat(x, 2, axis=1) if x.shape[1] == 1 else x[:, :2]


def onset_trim(x):
    """From 5 ms before the onset (the first 1 ms frame within 15 dB of the loudest): score.py's."""
    h = int(0.001 * SR)
    p = (x[:len(x) // h * h] ** 2).sum(1).reshape(-1, h).mean(1)
    i = int(np.argmax(p > p.max() * 10 ** (-15 / 10))) * h
    return x[max(0, i - int(0.005 * SR)):]


def clip(x):
    x = np.asarray(x, float)[: int(LENGTH * SR)]
    if len(x) < int(LENGTH * SR):
        x = np.concatenate([x, np.zeros((int(LENGTH * SR) - len(x), x.shape[1]))])
    n = int(FADE * SR)
    x = x.copy()
    x[-n:] *= np.linspace(1, 0, n)[:, None] ** 2
    return x


def early_db(x):
    s = x[:int(0.1 * SR)]
    return 10 * np.log10(np.mean((s ** 2).sum(1)) + 1e-20)


def match(x, ref):
    return x * 10 ** ((early_db(ref) - early_db(x)) / 20)


def mp3(x):
    fd, wav = tempfile.mkstemp(suffix=".wav")
    os.close(fd)
    out = wav[:-4] + ".mp3"
    peak = np.max(np.abs(x))
    sf.write(wav, x / max(1.0, peak), SR, subtype="FLOAT")
    subprocess.run(["ffmpeg", "-loglevel", "error", "-y", "-i", wav, "-c:a", "libmp3lame", "-b:a", "160k", out], check=True)
    data = Path(out).read_bytes()
    os.unlink(wav)
    os.unlink(out)
    return base64.b64encode(data).decode()


def render_pm(tool, key, dyn):
    work = tempfile.mkdtemp(prefix="pm_cross_")
    js, wav = os.path.join(work, "n.json"), os.path.join(work, "n.wav")
    json.dump({"patch": "init", "length": LENGTH + 0.3, "events": [{"t": 0, "on": key, "vel": DYN_VEL[dyn]}]}, open(js, "w"))
    subprocess.run([tool, js, "--out", wav], check=True, capture_output=True)
    x, sr = sf.read(wav, always_2d=True)
    return onset_trim(stereo(to48k(x, sr)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--research", required=True)
    p.add_argument("--piano-repo", required=True, help="a 10d6/piano checkout (its ear model and render helper)")
    p.add_argument("--sal", required=True, help="the Salamander Grand Piano V3 sfz checkout")
    p.add_argument("--pm", action="append", required=True, help="name=path to piano_model_render")
    p.add_argument("--piano", action="append", default=[], help="name=path to piano_render (none: Iowa trials only)")
    p.add_argument("--iowa-notes", help="the Iowa trials, e.g. 67:pp,60:ff (default: drawn)")
    p.add_argument("--trials", type=int, default=8, help="per piano")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--low-share", type=float, default=0.3, help="weight of keys below C3 (the ear is surest above)")
    p.add_argument("--out", default="listen_cross.html")
    a = p.parse_args()

    sys.path.insert(0, str(Path(a.piano_repo) / "tools" / "measure"))
    import common as M      # noqa: E402  (10d6/piano)
    import perceptual as P  # noqa: E402

    sys.path.insert(0, str(HERE.parent))
    import score as S       # noqa: E402  (piano-model: the Iowa files by their measured pitch)
    files = S.iowa_files(a.research)
    sal = Path(a.sal)
    rnd = random.Random(a.seed)

    def draw(pool, n):
        wts = [a.low_share if k < 48 else 1.0 for k, _ in pool]
        out = []
        while len(out) < n:
            c = rnd.choices(pool, wts)[0]
            if c not in out:
                out.append(c)
        return out

    iowa_cases = ([(int(c.split(":")[0]), c.split(":")[1]) for c in a.iowa_notes.split(",")] if a.iowa_notes
                  else draw([(k, d) for (k, d) in files if d in DYN_VEL], a.trials))
    sal_cases = draw([(k, l) for k in range(21, 109, 3) for l in (4, 8, 13, 16)], a.trials)

    # each piano's recorded background: the quiet ends of its top keys' softest takes
    def tail(x, s=2.5):
        return stereo(x)[-int(s * SR):]
    bg_iowa = np.concatenate([tail(to48k(*sf.read(files[(k, "pp")], always_2d=True)))
                              for k in range(100, 109) if (k, "pp") in files])
    bg_sal = np.concatenate([tail(M.recording(sal, k, 1)) for k in (102, 105, 108)])

    def with_bg(x, bg):
        o = rnd.randrange(0, max(1, len(bg) - len(x)))
        b = bg[o:o + len(x)]
        if len(b) < len(x):
            b = np.concatenate([b, np.zeros((len(x) - len(b), 2))])
        return x + b

    lp = sig.butter(8, 1000, fs=SR, output="sos")
    trials, manifest = [], []

    def trial(piano, key, level, label, ref, versions):
        i = len(trials)
        Nr = P.loudness(ref)
        versions = dict(versions, recording=ref, anchor=sig.sosfilt(lp, ref, axis=0).mean(1, keepdims=True).repeat(2, 1))
        order = list(versions)
        rnd.shuffle(order)
        stim = []
        for v in order:
            d = P.distance(Nr, P.loudness(versions[v]))
            manifest.append({"trial": i, "piano": piano, "key": key, "level": level, "version": v, **d})
            stim.append({"version": v, "audio": mp3(versions[v])})
        trials.append({"key": key, "layer": level, "name": label, "reference": mp3(ref), "stimuli": stim})
        print(f"trial {i + 1}: {piano} {label}", flush=True)

    if not a.piano:
        sal_cases = [None] * len(iowa_cases)
    for (ik, dyn), sc in zip(iowa_cases, sal_cases):
        # piano-model against the Iowa Steinway B
        x, sr = sf.read(files[(ik, dyn)], always_2d=True)
        ref = clip(onset_trim(stereo(to48k(x, sr))))
        vs = {f"pm_{n}": clip(with_bg(match(clip(render_pm(t, ik, dyn)), ref), bg_iowa)) for n, t in (b.split("=", 1) for b in a.pm)}
        trial("piano-model", ik, dyn, f"{name(ik)} {dyn}", ref, vs)
        # 10d6/piano against the Salamander Yamaha C5
        if sc is None:
            continue
        sk, layer = sc
        ref = clip(onset_trim(stereo(M.recording(sal, sk, layer))))
        vs = {f"piano_{n}": clip(with_bg(match(clip(onset_trim(stereo(P.render_note(t, sk, layer)))), ref), bg_sal))
              for n, t in (b.split("=", 1) for b in a.piano)}
        trial("10d6/piano", sk, layer, f"{name(sk)} layer {layer}", ref, vs)

    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    page = (HERE / "page.html").read_text().replace("/*TRIALS*/[]", json.dumps(trials))
    page = page.replace("/*TESTID*/\"\"", json.dumps(f"{Path(a.out).stem}-seed{a.seed}"))
    Path(a.out).write_text(page)
    Path(a.out).with_suffix(".json").write_text(json.dumps(manifest))
    print(f"{a.out}: {len(trials)} trials, {Path(a.out).stat().st_size / 1e6:.1f} MB; distances in {Path(a.out).with_suffix('.json')}")


if __name__ == "__main__":
    main()
