"""
Where the synth falls outside what real pianos do: five pianos' recordings (Iowa's Steinway B; VCSL's Steinway B,
two Kawais, Knight and Yamaha uprights) and the synth, measured alike, note by note, on some fifty properties. The goal
is a convincing piano, not a copy of one (PLAN.md §9): a property matters here when the real ones agree and the synth
is elsewhere. tools/score.py, the distance to one recording, can't see this: it put the owner's 93 (another real
Steinway) and his 74 (the synth) level.

Per register and property: the real pianos' medians (their range), the synth's, and how far outside the range it
lies in standard deviations of the pianos (capped at 10); beside it, the same for each real piano against the others.

Usage: python3 -I tools/realism.py <instrument-research> <build dir> --vcsl=<VCSL checkout> [--params='{"board.body":1}']
         [--step=4] [--cache=real.csv]   (the real pianos take ~6 min; the cache keeps them)
License: MIT.
"""
import glob, json, os, subprocess, sys
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import scipy.signal as sig
import gap as X
import score as S

SR, L = X.SR, X.L
# which recorded layer stands for which dynamic
LAYERS = {"iowa": {"mf": "mf", "ff": "ff"}, "vcsl_steinway_b": {"v3": "mf", "v4": "ff"}, "vcsl_kawai": {"v3": "mf", "v4": "ff"},
          "vcsl_kawai_legacy": {"v3": "mf", "v4": "ff"}, "vcsl_upright_knight": {"v1": "mf", "v2": "ff"},
          "vcsl_upright_yamaha": {"v2": "mf", "v3": "ff"}}
EB = [(0, 500), (500, 1000), (1000, 2000), (2000, 4000), (4000, 8000)]
REG = ["E1-G2", "A2-G3", "A3-G4", "A4-G5", "A5-G6"]


def order(x,f0,B):
    """does a partial's beating follow its neighbour's? 1: they sweep together, as no real piano's do"""
    fp=X.partials(x,f0,B); fp=fp[fp<6000][:36]; E,h=X.envs(x,fp,f0); t=np.arange(E.shape[1])*h/SR; q=(t>.08)&(t<2.4)
    Y=[]
    for n in range(3,len(fp)):
        d=20*np.log10(np.sqrt((E[n]**2).sum(1))+1e-9)[q][::5]; tt=t[q][::5]; 
        if d[-20:].mean()<-85: Y.append(None); continue
        Y.append(d-np.polyval(np.polyfit(tt,d,1),tt))
    c=[np.corrcoef(a,b)[0,1] for a,b in zip(Y[:-1],Y[1:]) if a is not None and b is not None]
    return np.median(c) if len(c)>4 else np.nan


def feats(x,f0,Bc):
    x=X.fix(S.onset_trim(x)); x=x/np.sqrt((x[:int(.5*SR)]**2).mean()); f={}
    fp=X.partials(x,f0,Bc); fp=fp[fp<8000]; n=np.arange(1,len(fp)+1); K=min(len(fp),40); fp=fp[:K]; n=n[:K]
    E,h=X.envs(x,fp,f0); En,_=X.envs(x,fp+.5*f0,f0); P=(E**2).sum(2); N=(En**2).sum(2); t=np.arange(P.shape[1])*h/SR
    sl=lambda a,b:(t>=a)&(t<b)
    p0=10*np.log10(P[:,sl(.06,.3)].mean(1)+1e-12)
    late=np.median(N[:,sl(2.4,3.0)],1)
    ok=P[:,sl(.06,.3)].mean(1)>10*late
    dB=10*np.log10(P+1e-12)
    band=[(fp>=a)&(fp<b)&ok for a,b in EB]
    # tone
    tot=(10**(p0/10)).sum()
    for i,(a,b) in enumerate(EB):
        w=(fp>=a)&(fp<b)
        f[f'level {a}-{b}']=10*np.log10((10**(p0[w]/10)).sum()/tot+1e-7) if w.any() else np.nan
    x2=np.log2(fp); 
    if ok.sum()>7: r=p0[ok]-np.polyval(np.polyfit(x2[ok],p0[ok],2),x2[ok]); f['level scatter']=r.std()
    # decay, fluctuation
    s1=np.full(K,np.nan);s2=s1.copy();fl=s1.copy();RR=[]
    m1=sl(.06,.4)
    for i in range(K):
        if not ok[i]: continue
        s1[i]=np.polyfit(t[m1],dB[i,m1],1)[0]
        g=sl(.06,2.4)&(P[i]>8*late[i]); 
        if g.sum()>200:
            q=np.polyval(np.polyfit(t[g],dB[i,g],3),t[g]); fl[i]=np.sqrt(np.mean((dB[i,g]-q)**2))
            g2=sl(1.0,2.4)&(P[i]>8*late[i])
            if g2.sum()>150: s2[i]=np.polyfit(t[g2],dB[i,g2],1)[0]
    for (a,b),w in zip(EB,band):
        if w.sum()>=1:
            f[f'decay early {a}-{b}']=np.nanmedian(s1[w]); 
            if np.isfinite(s2[w]).any(): f[f'decay late {a}-{b}']=np.nanmedian(s2[w])
            if np.isfinite(fl[w]).any(): f[f'beating {a}-{b}']=np.nanmedian(fl[w])
    if ok.sum()>7: f['decay scatter']=np.std(s1[ok]-np.polyval(np.polyfit(x2[ok],s1[ok],1),x2[ok]))
    # partial frequencies about the stiff string
    if ok.sum()>6:
        y=(fp[ok]/n[ok])**2; w=np.ones(ok.sum()); c=np.polyfit(n[ok]**2.,y,1); f['mistuning cents']=1200*np.median(abs(np.log2(np.sqrt(np.maximum(y/np.polyval(c,n[ok]**2.),1e-9)))))
    # between partials (energy half way, re the partials of the band)
    for lab,a,b in(('60-160 ms',.06,.16),('.2-.5 s',.2,.5),('.5-1.5 s',.5,1.5)):
        for (c,d),w in zip(EB,[(fp>=a_)&(fp<b_) for a_,b_ in EB]):
            if w.any(): f[f'between {lab} {c}-{d}']=10*np.log10(N[w][:,sl(a,b)].mean(1).sum()/P[w][:,sl(a,b)].mean(1).sum()+1e-9)
    # attack
    m=x; nyq=SR/2
    for a,b in EB:
        so=sig.butter(4,[max(a,30)/nyq,b/nyq],'band',output='sos'); y=(sig.sosfilt(so,m,axis=0)**2).sum(1)
        e=lambda u,v:y[int(u*SR):int(v*SR)].mean()+1e-12
        f[f'attack 0-20/40-120 ms {a}-{b}']=10*np.log10(e(.004,.024)/e(.044,.124))
        z=sig.sosfilt(so,m,axis=0)[int(.06*SR):int(.36*SR)]; pw=sig.fftconvolve((z**2),np.ones((97,1))/97,'same',axes=0); pw/=pw.mean(0)+1e-12
        f[f'pulsing {a}-{b}']=10*np.log10(np.percentile(pw,95,axis=0).mean())   # 2 ms envelope: how pulse-like the wave is
        f[f'band rate {a}-{b}']=(10*np.log10(e(.5,.7)/e(.06,.16)))
    if f0>60:
        so=sig.butter(4,[25/nyq,.75*f0/nyq],'band',output='sos'); y=(sig.sosfilt(so,m,axis=0)**2).sum(1); f['thump below f0']=10*np.log10(y[:int(.15*SR)].mean())
    f['neighbours beat together']=order(x,f0,Bc)
    return f


def b_default(m): return 1e-4 * 2.9 ** ((m - 48) / 12)


def job(a):
    p, m, d, f0, B, src, params = a
    if src:
        x = S.load(src)
    else:
        js = os.path.join(S.G["tmp"], f"r{os.getpid()}.json")
        json.dump({"patch": "init", "params": params, "length": 3.3, "events": [{"t": 0, "on": m, "vel": S.VEL[d]}]}, open(js, "w"))
        subprocess.run([os.path.join(S.G["build"], "piano_model_render"), js, "--out", js + ".wav"], check=True, capture_output=True)
        x = S.load(js + ".wav")
    return dict(piano=p, midi=m, dyn=d, **feats(X.fix2(x), f0, B))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = lambda k, v=None: next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{k}=")), v)
    if len(args) != 2 or not opt("vcsl"): sys.exit(__doc__)
    X.setup(args[0], args[1], opt("vcsl"))
    cache, step, real, J = opt("cache"), int(opt("step", 4)), None, []
    if cache and os.path.exists(cache): real = pd.read_csv(cache)
    else:
        where = {os.path.basename(q): q for q in glob.glob(os.path.join(opt("vcsl"), "**", "*.wav"), recursive=True)}
        for p, layers in LAYERS.items():
            for _, r in pd.read_csv(os.path.join(args[0], "data", "struck_string_measurements", f"piano_{p}_notes.csv")).iterrows():
                m = int(r.midi)
                if r.dyn not in layers or not 28 <= m <= 92 or (p == "iowa" and m % 2): continue
                src = str(X.F.get((m, r.dyn), "")) if p == "iowa" else where.get(r.file)
                if src: J.append((p, m, layers[r.dyn], r.f0_fit if r.f0_fit == r.f0_fit else r.f1_hz, r.B if r.B > 0 else b_default(m), src, None))
    params = json.loads(opt("params", "{}"))
    for m in range(28, 93, step):
        for d in ("mf", "ff"):
            f0, B = X.f0B(X.IN[(m, d)]) if (m, d) in X.IN else (440 * 2 ** ((m - 69) / 12), 0)
            J.append(("synth", m, d, f0, B or b_default(m), None, params))
    with Pool(os.cpu_count() or 1) as q: d = pd.DataFrame(q.map(job, J, chunksize=2))
    if real is None:
        real = d[d.piano != "synth"]
        if cache: real.to_csv(cache, index=False)
    d = pd.concat([real, d[d.piano == "synth"]])
    d["reg"] = pd.cut(d.midi, [0, 43, 55, 67, 79, 93], labels=REG)
    F = [c for c in d if c not in ("piano", "midi", "dyn", "reg")]
    M = d.groupby(["reg", "piano"], observed=True)[F].median()
    rows = []
    for reg in REG:
        for f in F:
            q = M.loc[reg][f].drop("synth").dropna(); y = M.loc[(reg, "synth"), f]
            if len(q) < 4 or y != y: continue
            w = .5 * np.nanmedian(d[(d.reg == reg) & (d.piano != "synth")].groupby("piano")[f].std())
            out = lambda v, k: min(max(v - k.max(), k.min() - v, 0) / max(k.std(), w, .25 if "together" not in f else .05), 10)
            rows.append(dict(reg=reg, f=f, synth=y, lo=q.min(), hi=q.max(), out=out(y, q), real=np.mean([out(q[p], q.drop(p)) for p in q.index])))
    z = pd.DataFrame(rows)
    print("mean distance outside the real pianos' range (sd):  " + "  ".join(f"{r} {g.out.mean():.2f} (a real one {g.real.mean():.2f})" for r, g in z.groupby("reg", sort=False)))
    print(f"all: {z.out.mean():.2f} (a real one against the others {z.real.mean():.2f})")
    for r in REG:
        print(f"\n{r}: furthest outside")
        for _, v in z[z.reg == r].nlargest(8, "out").iterrows():
            if v.out > .5: print(f"  {v.out:5.1f} sd  {v.f:36s} synth {v.synth:7.2f}   real {v.lo:7.2f} .. {v.hi:7.2f}")


if __name__ == "__main__":
    main()
