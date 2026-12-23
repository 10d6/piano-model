#!/usr/bin/env python3
"""A blind test of builds and settings against a real note, with a second real piano as the target.

The goal is a convincing piano, not a copy of Iowa: the owner rated another real Steinway B 93 where the synth had
74 (PLAN.md §8), so that Steinway is the mark to reach. Each trial is one Iowa note as the reference, and,
unlabelled at its early level: the recording, a 1 kHz mono anchor, the VCSL Steinway B, and every --pm version.

    python3 -I tools/listen/make_real_test.py --research ../instrument-research --vcsl ../vcsl --out /tmp/listen/listen_board.html \\
        --pm 'now=build' --pm 'ring=build|{"board.body":1}' --pm 'hard=build|{"board.body":1}|hammer.hardness:28=200,52=170,62=150,72=100'
      (name=build dir | parameters | a parameter by key, linear between the keys given)
    python3 -I tools/listen/analyze.py /tmp/listen/listen_board.json results.json
The page holds Iowa recordings: keep it out of the repository.
License: MIT.
"""
import argparse, json, os, random, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import numpy as np
import scipy.signal as sig
import gap as X
import score as S
from make_cross_test import clip, mp3, name, match

NOTES = "34:mf,40:mf,48:ff,54:ff,64:mf,30:ff,44:mf,58:pp,60:ff,76:ff"   # VCSL's whole tones; the first five rated before


def version(spec):
    n, rest = spec.split("=", 1)
    part = rest.split("|")
    by = {}
    for q in part[2:]:
        p, pts = q.split(":", 1)
        by[p] = [tuple(map(float, x.split("="))) for x in pts.split(",")]
    return n, part[0], json.loads(part[1]) if len(part) > 1 and part[1] else {}, by


def render(v, m, dyn):
    _, build, params, by = v
    params = {**params, **{p: float(np.interp(m, *zip(*pts))) for p, pts in by.items()}}
    js = os.path.join(S.G["tmp"], "real.json")
    json.dump({"patch": "init", "params": params, "length": 3.3, "events": [{"t": 0, "on": m, "vel": S.VEL[dyn]}]}, open(js, "w"))
    subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", js + ".wav"], check=True, capture_output=True)
    return X.fix(S.onset_trim(S.load(js + ".wav")))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("research", "vcsl", "out"): p.add_argument("--" + k, required=True)
    p.add_argument("--pm", action="append", required=True)
    p.add_argument("--notes", default=NOTES)
    p.add_argument("--seed", type=int, default=6)
    a = p.parse_args()
    vs = [version(s) for s in a.pm]
    X.setup(a.research, vs[0][1], a.vcsl)
    rnd = random.Random(a.seed)
    bg = [X.fix2(S.load(X.F[(k, "pp")])[-int(3.2 * X.SR):]) for k in range(100, 109) if (k, "pp") in X.F]
    bg = [b for b in bg if len(b) >= 3.1 * X.SR]
    lp = sig.butter(8, 1000, fs=X.SR, output="sos")
    cases = [(int(c.split(":")[0]), c.split(":")[1]) for c in a.notes.split(",")]
    rnd.shuffle(cases)
    trials, man = [], []
    for i, (m, dyn) in enumerate(cases):
        ref = clip(X.recording(m, dyn))
        V = {v[0]: match(clip(render(v, m, dyn)), ref) + rnd.choice(bg)[:len(ref)] for v in vs}
        o = X.steinway2(m, dyn)
        if o is None: sys.exit(f"no VCSL Steinway note for {m} {dyn}")
        V["other_steinway"] = match(clip(o), ref)
        V.update(recording=ref, anchor=sig.sosfilt(lp, ref, axis=0).mean(1, keepdims=True).repeat(2, 1))
        g = min(1.0, 0.9 / max(np.abs(v).max() for v in V.values()))
        Nr = S.specific_loudness(S.band_powers(ref))
        order = list(V); rnd.shuffle(order); stim = []
        for v in order:
            man.append(dict(trial=i, piano="piano-model", key=m, level=dyn, version=v, **S.distance(Nr, S.specific_loudness(S.band_powers(V[v])))))
            stim.append(dict(version=v, audio=mp3(V[v] * g)))
        trials.append(dict(key=m, layer=dyn, name=f"{name(m)} {dyn}", reference=mp3(ref * g), stimuli=stim))
        print(f"trial {i + 1}: {name(m)} {dyn}, {len(stim)} versions", flush=True)
    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    page = (HERE / "page.html").read_text().replace("/*TRIALS*/[]", json.dumps(trials)).replace('/*TESTID*/""', json.dumps(f"{out.stem}-seed{a.seed}"))
    page = page.replace("Salamander Grand Piano V3 by Alexander Holm (a Yamaha C5, CC BY 3.0)", "the VCSL Steinway B (CC0)")
    page = page.replace("two different grands appear across the trials; judge each version only against its own trial's reference", "judge each version only against its own trial's reference")
    out.write_text(page); out.with_suffix(".json").write_text(json.dumps(man))
    print(f"{out}: {len(trials)} trials, {out.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
