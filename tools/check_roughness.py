"""
The attack's roughness (the buzz) against the Iowa Steinway B's: Daniel & Weber's roughness (asper,
MoSQITo's roughness_dw) of each recording and of the synth's render of the same key and dynamic,
both brought to 70 dB SPL over their first 300 ms (roughness depends on level, and the comparison is
of the sound, not its loudness), high-passed at 30 Hz (the pp recordings' rumble). Reported: the
mean over the first 300 ms after the onset (the attack) and over 0.3-0.6 s (after it).

Milestone 9: the owner heard the bass's attack as very buzzy from E3 down, and this measured it at
4-25x Iowa's (the smooth board passed each strike through as one phase-coherent pulse a period). None
of the score's terms sees roughness (instrument-research docs/evaluation §6.4).

Needs: pip install mosqito (MoSQITo, Apache-2.0).
Usage: python3 -I tools/check_roughness.py <instrument-research> <build dir> [--keys=28,31,...] [--dyn=mf,ff]
License: MIT.
"""
import sys, os, json, glob, subprocess, tempfile, warnings
import numpy as np
import soundfile as sf

NAMES = ["C", "Db", "D", "Eb", "E", "F", "Gb", "G", "Ab", "A", "Bb", "B"]
VEL = {"pp": 30, "mf": 64, "ff": 110}


def roughness(x, sr):
    from mosqito.sq_metrics import roughness_dw
    from scipy.signal import resample_poly, butter, sosfilt
    m = x - x.mean()
    if sr != 48000:
        m, sr = resample_poly(m, 48000, sr), 48000
    m = sosfilt(butter(4, 30, "hp", fs=sr, output="sos"), m)
    on = int(np.argmax(np.abs(m) > np.abs(m).max() * 0.2))
    seg = m[max(0, on - int(0.01 * sr)):on + int(0.6 * sr)]
    seg = seg / np.sqrt(np.mean(seg[:int(0.3 * sr)] ** 2)) * 0.0632   # 70 dB SPL rms (Pa)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, _, _, t = roughness_dw(seg, sr, overlap=0.5)
    r, t = np.asarray(r), np.asarray(t)
    return float(np.mean(r[t < 0.3])), float(np.mean(r[t >= 0.3]))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    research, build = args
    keys = next((a.split("=")[1] for a in sys.argv if a.startswith("--keys=")), "28,31,36,40,43,45,47,52,57,60,64")
    dyns = next((a.split("=")[1] for a in sys.argv if a.startswith("--dyn=")), "mf,ff").split(",")
    work = tempfile.mkdtemp(prefix="pm_rough_")
    print("| key | dyn | attack: Iowa / synth (asper) | after: Iowa / synth |")
    print("|---|---|---|---|")
    ratios = []
    for m in (int(k) for k in keys.split(",")):
        name = f"{NAMES[m % 12]}{m // 12 - 1}"
        for d in dyns:
            files = glob.glob(os.path.join(research, "audio", "iowa_mis", "piano", d, f"Piano.{d}.{name}.*"))
            if not files:
                continue
            x, sr = sf.read(files[0], always_2d=True)
            ri = roughness(x.mean(1), sr)
            js, wav = os.path.join(work, "r.json"), os.path.join(work, "r.wav")
            json.dump({"patch": "init", "length": 1.0, "events": [{"t": 0, "on": m, "vel": VEL[d]}]}, open(js, "w"))
            subprocess.run([os.path.join(build, "piano_model_render"), js, "--out", wav], check=True, capture_output=True)
            y, sr = sf.read(wav, always_2d=True)
            rs = roughness(y.mean(1), sr)
            ratios.append(rs[0] / max(ri[0], 0.02))
            print(f"| {name} | {d} | {ri[0]:.2f} / {rs[0]:.2f} | {ri[1]:.2f} / {rs[1]:.2f} |", flush=True)
    print(f"attack, synth / Iowa: median {np.median(ratios):.1f}x (Iowa floored at 0.02 asper)")


if __name__ == "__main__":
    main()
