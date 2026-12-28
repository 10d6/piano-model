#!/usr/bin/env python3
"""A blind test of the question itself (PLAN.md §8): what would it take, and against what?

Each trial is one Iowa note, the versions unlabelled and in random order, at its early level:
  recording         the note itself, hidden
  anchor            low-passed at 1 kHz, mono (as in every earlier test)
  recording_mono    the note's own tone with no stereo image: what mono alone costs
  other_steinway    the same note on another real Steinway B (VCSL, CC0): what a perfect model of a
                    different piano would score, so the ceiling for a model that isn't a copy
  synth             the build as it plays (its smooth board is mono: L/R correlation 1.00)
  synth_stereo      the same, its two microphones told apart as the synth's own generated board does
  synth_corrected   the synth with the recording's gains, decays, image and strike: the most that
                    fixing the tone could bring
Prints nothing that unblinds. The page holds Iowa recordings: keep it out of the repository.

    python3 -I tools/listen/make_gap_test.py --research ../instrument-research --vcsl ../vcsl --build build --out /tmp/listen/listen_gap.html
    python3 -I tools/listen/analyze.py /tmp/listen/listen_gap.json results.json
License: MIT.
"""
import argparse, json, random, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
import numpy as np
import scipy.signal as sig
import gap as X
import score as S
from make_cross_test import clip, mp3, name, match

# VCSL has whole tones; five of these (E2, C3, C4, A#4, D6) were rated in the earlier tests too
NOTES = "34:mf,40:mf,48:ff,54:ff,60:ff,64:mf,70:pp,76:mf,82:ff,86:ff"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("research", "vcsl", "build", "out"): p.add_argument("--" + k, required=True)
    p.add_argument("--notes", default=NOTES)
    p.add_argument("--seed", type=int, default=5)
    a = p.parse_args()
    X.setup(a.research, a.build, a.vcsl)
    rnd = random.Random(a.seed)
    bg = [X.fix2(S.load(X.F[(k, "pp")])[-int(3.2 * X.SR):]) for k in range(100, 109) if (k, "pp") in X.F]   # whole stretches: no seams (they hold the odd click, as the recordings do)
    bg = [b for b in bg if len(b) >= 3.1 * X.SR]
    assert bg, "no clean background"
    lp = sig.butter(8, 1000, fs=X.SR, output="sos")
    cases = [(int(c.split(":")[0]), c.split(":")[1]) for c in a.notes.split(",")]
    rnd.shuffle(cases)
    trials, man = [], []
    for i, (m, dyn) in enumerate(cases):
        ref, V = X.listening(m, dyn)
        ref = clip(ref)
        V = {k: match(clip(v), ref) for k, v in V.items()}
        for k in V:
            if k.startswith("synth"):   # the room's noise, so its absence doesn't give the synth away
                V[k] = V[k] + rnd.choice(bg)[:len(ref)]
        V.update(recording=ref, anchor=sig.sosfilt(lp, ref, axis=0).mean(1, keepdims=True).repeat(2, 1))
        g = min(1.0, 0.9 / max(np.abs(v).max() for v in V.values()))   # one gain for the whole trial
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
    page = page.replace("two different grands appear across the trials; judge each version only against its own trial's reference", "judge each version only against its own trial's reference, stereo image included")
    out.write_text(page); out.with_suffix(".json").write_text(json.dumps(man))
    print(f"{out}: {len(trials)} trials, {out.stat().st_size / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
