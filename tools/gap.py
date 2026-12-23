"""
Where the gap is: one ingredient of the real note at a time, put into the synth's render, scored with
tools/score.py's ear model, beside controls that say what the score's numbers mean. Analysis only:
nothing here is in the synth (the swaps use the recording, which strict physics rules out of it).

Every version is at the recording's early level (level-matched). Versions:
  synth                    the build as it plays
  EQ                       a cubic in log f per microphone, fitted to the partials' gains
  gains, both mics alike / per mic   a fixed gain per partial (30-500 ms), minimum phase
  random 5 dB scatter      a gain per partial drawn at random: unevenness of a real size, wrong places
  decays                   each partial's envelope after 80 ms made the recording's
  strike                   what lies between the partials in the first 0.3 s made the recording's
  controls                 Iowa one dynamic away; Iowa's neighbouring key moved to pitch; the VCSL Steinway B
Used by tools/listen/make_gap_test.py, which has the versions for the ear (stereo, corrected, mono).

Usage: python3 -I tools/gap.py <instrument-research> <build dir> --vcsl=<VCSL checkout> [--json=out.json]
         (VCSL: instrument-research's tools/fetch_vcsl_pianos.sh)
License: MIT.
"""
import csv, json, os, subprocess, sys, tempfile
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import scipy.signal as sig
import score as S

SR = 48000
L = int(3.1 * SR)
F, IN, VN = {}, {}, {}     # Iowa's files, its notes' measurements, the VCSL Steinway B's
C = {}                     # build, vcsl


def setup(research, build, vcsl):
    d = os.path.join(research, "data", "struck_string_measurements")
    rows = lambda f: {(int(r["midi"]), r["dyn"]): r for r in csv.DictReader(open(os.path.join(d, f)))}
    F.update(S.iowa_files(research)); IN.update(rows("piano_iowa_notes.csv")); VN.update(rows("piano_vcsl_steinway_b_notes.csv"))
    C.update(build=build, vcsl=os.path.join(vcsl, "Chordophones/Zithers/Grand Piano, Steinway B/NoSus"))
    S.G.update(research=research, build=build, files=F, tmp=tempfile.mkdtemp(prefix="pm_gap_"))
    ps = [np.median(S.band_powers(S.load(F[(m, "pp")])[-int(.4 * SR):], SR, .4), axis=1) for m in (105, 106, 107, 108) if (m, "pp") in F]
    S.G["floor"] = np.median(np.array(ps), axis=0)


def fix(x):
    x=np.asarray(x,float); x=np.repeat(x,2,1) if x.shape[1]==1 else x[:,:2]; x=x[:L]
    return np.concatenate([x,np.zeros((L-len(x),2))]) if len(x)<L else x


def fix2(x):
    x=x[:5*SR]; return np.repeat(x,2,1) if x.shape[1]==1 else x[:,:2]


def lvl(x,ref): return x*10**((S.early_db(ref)-S.early_db(x))/20)


def speed(x,r):   # play r x faster (pitch up by r)
    n=int(len(x)/r); t=np.arange(n)*r; i=np.arange(len(x)); return np.stack([np.interp(t,i,x[:,c]) for c in range(2)],1)


def f0B(r): return float(r['f0_fit'] or r['f1_hz']),float(r['B'] or 0)


def partials(x,f0,Bc,nmax=250):
    seg=x[int(.03*SR):int(1.0*SR)].copy(); seg*=np.hanning(len(seg))[:,None]
    N=1<<18; X=(np.abs(np.fft.rfft(seg,N,axis=0))**2).sum(1); df=SR/N; out=[]
    for n in range(1,nmax+1):
        f=n*f0*np.sqrt(1+Bc*n*n)
        if f>12000: break
        h=min(.25*f0,max(6,.008*f)); a,b=int((f-h)/df),int((f+h)/df)+1
        out.append((a+np.argmax(X[a:b]))*df)
    return np.array(out)


def bandE(x,fp,f0,t0=.03,t1=.5):
    seg=x[int(t0*SR):int(t1*SR)]*np.hanning(int(t1*SR)-int(t0*SR))[:,None]
    N=1<<17; X=np.abs(np.fft.rfft(seg,N,axis=0))**2; df=SR/N; h=max(6,.3*f0) if f0<200 else 40
    return np.array([[X[int((f-h)/df):int((f+h)/df)+1,c].sum() for c in range(2)] for f in fp])


def above_noise(x, fp, f0):
    """bandE less what lies halfway to the next partial (the room, the strike), so noise isn't taken for a partial"""
    e = bandE(x, fp, f0); mid = bandE(x, fp + .5 * f0, f0)
    return np.maximum(e - mid, .01 * e)


def gains(rec, syn, fr, fs, f0):
    return np.clip(10 * np.log10((above_noise(rec, fr, f0) + 1e-20) / (bandE(syn, fs, f0) + 1e-20)), -30, 30)


def envs(x,fp,f0):
    bw=min(.35*f0,25); w=sig.windows.hann(int(2*SR/bw/1)|1); w/=w.sum(); hop=240; t=np.arange(L)/SR; E=[]
    for f in fp:
        z=x*np.exp(-2j*np.pi*f*t)[:,None]; E.append(np.abs(sig.fftconvolve(z,w[:,None],mode='same',axes=0))[::hop])
    return np.array(E),hop


def decays(rec,syn,fr,fs,f0,t0=.08):
    """each synth partial's band times the ratio of the recording's envelope to its own after t0 (1 before)"""
    k=min(len(fr),len(fs),int(8000/f0)+1); fr,fs_=fr[:k],fs[:k]
    Er,h=envs(rec,fr,f0); Es,_=envs(syn,fs_,f0); En,_=envs(rec,fr+.5*f0,f0)
    N=2*L; f=np.fft.rfftfreq(N,1/SR); e=(fs_[1:]+fs_[:-1])/2; X=np.fft.rfft(syn,N,axis=0); out=np.zeros_like(syn); tot=np.zeros(len(f))
    th=np.arange(Er.shape[1])*h/SR; i0=np.searchsorted(th,t0)
    for n in range(k):
        lo=0 if n==0 else e[n-1]; hi=e[n] if n<k-1 else fs_[n]+.5*f0; d=.1*f0
        W=np.clip((f-lo+d)/(2*d),0,1) if n else np.ones(len(f)); W=W*np.clip((hi+d-f)/(2*d),0,1); W=np.sin(W*np.pi/2)**2; tot+=W
        y=np.fft.irfft(X*W[:,None],N,axis=0)[:L]
        # the recording's envelope over its own noise (measured halfway to the next partial); below it, both fade
        fl = np.median(En[n], axis=0) + 1e-9
        G = (np.sqrt(np.maximum(Er[n] ** 2 - En[n] ** 2, 0)) + .5 * fl) / (Es[n] + .5 * fl)
        G = G / np.maximum(G[i0], 1e-6); G[:i0] = 1; G = np.clip(G, 1e-3, 10)
        for c in range(2): y[:,c]*=np.interp(np.arange(L)/SR,th,G[:,c])
        out+=y
    out+=np.fft.irfft(X*np.clip(1-tot,0,1)[:,None],N,axis=0)[:L]
    return out


def notch(x,fp,f0,Bc,n0=1):
    """the strike: what lies between the partials (10d6/piano's analyze_strike.py), first 0.3 s"""
    N=2*L; f=np.fft.rfftfreq(N,1/SR); H=np.ones(len(f)); n=1
    fs=list(fp)
    n=len(fp)+1
    while True:
        q=n*f0*np.sqrt(1+Bc*n*n)
        if q>22000: break
        fs.append(q); n+=1
    for q in fs:
        w=max(16,.04*f0); d=np.abs(f-q); H=np.minimum(H,np.clip((d-w)/(.5*w),0,1))
    y=np.fft.irfft(np.fft.rfft(x,N,axis=0)*(np.sin(H*np.pi/2)**2)[:,None],N,axis=0)[:L]
    t=np.arange(L)/SR; return y*np.clip((.3-t)/.15,0,1)[:,None]


def smooth(g,fp,deg=3):
    x=np.log2(fp); m=np.array([np.polyval(np.polyfit(x,g[:,c],min(deg,max(1,len(fp)-2))),x) for c in range(2)]).T if len(fp)>3 else g; return m


def minphase(mag):   # one-sided magnitude -> minimum-phase spectrum
    N=2*(len(mag)-1); c=np.fft.irfft(np.log(np.maximum(mag,1e-4)),N); c[1:N//2]*=2; c[N//2+1:]=0
    return np.exp(np.fft.rfft(c))


def filt(x,mags):
    N=2*L; X=np.fft.rfft(x,N,axis=0); return np.stack([np.fft.irfft(X[:,c]*minphase(mags[c]),N)[:L] for c in range(2)],1)


def lti_mags(fs,g):
    N=2*L; f=np.fft.rfftfreq(N,1/SR); e=(fs[1:]+fs[:-1])/2; d=np.diff(fs)*.3
    kx=np.concatenate([[0]]+[[a+w,b-v] for a,w,b,v in zip(np.r_[0,e],np.r_[0,d],np.r_[e,fs[-1]*1.2],np.r_[d,0])]+[[fs[-1]*1.3]])
    return [10**(np.interp(f,kx,np.r_[g[0,c],np.repeat(g[:,c],2),np.median(g[-6:,c])])/20) for c in range(2)]


def fade_in(x): x=x.copy(); n=int(.002*SR); a=int(.0025*SR); x[:a]=0; x[a:a+n]*=np.linspace(0,1,n)[:,None]; return x


def relphase(x,fp):
    a,b=int(.03*SR),int(.5*SR); w=np.hanning(b-a); t=np.arange(a,b)/SR
    return np.array([np.angle((lambda z:(z[0]*np.conj(z[1])))((x[a:b]*(w*np.exp(-2j*np.pi*f*t))[:,None]).sum(0))) for f in fp])


def phases(x,fs,want,have):
    N=2*L; f=np.fft.rfftfreq(N,1/SR); e=(fs[1:]+fs[:-1])/2; i=np.searchsorted(e,f); d=np.angle(np.exp(1j*(want-have)))
    p=np.exp(.5j*d)[i]; X=np.fft.rfft(x,N,axis=0); return np.stack([np.fft.irfft(X[:,0]*p,N)[:L],np.fft.irfft(X[:,1]*np.conj(p),N)[:L]],1)


def monoed(ref,fr,f0):
    '''one microphone in both ears, each partial at the two microphones' mean power: the tone without the image'''
    e=bandE(ref,fr,f0); c=int(np.argmax(e[:3].sum(0))); g=np.clip(10*np.log10((e.mean(1)+1e-20)/(e[:,c]+1e-20)),-6,20)[:,None].repeat(2,1)
    return filt(ref[:,[c]].repeat(2,1),lti_mags(fr,g))


# the synth's own generated plate (src/model/Soundboard.h: its modes, bridge nodes and microphones), carried on
# to 12 kHz: how differently the two microphones hear a key at each frequency
NX=[.80,.70,.62,.53,.44,.35,.27,.20]; NY=[.22,.38,.30,.42,.53,.63,.72,.80]; MX=[.58,.33]; MY=[.31,.66]
def modes(ftop=12000,eta=.05,seed=5):
    a,b=1.55,1.25; dx=2.5**.5; m,n=np.meshgrid(np.arange(1,90),np.arange(1,90),indexing='ij'); km,kn=m/a,n/b
    f=np.sqrt(dx*km**4+2*km**2*kn**2+kn**4/dx).ravel(); o=np.argsort(f); f=f[o]; m=m.ravel()[o]; n=n.ravel()[o]
    s=1100/f[int(.035*1100+.5)]; f=np.hypot(f*s,50); k=f<ftop
    return f[k],m[k],n[k],eta*np.exp(.3*np.random.default_rng(seed).normal(size=k.sum()))
MO=modes()


def board(key,f):
    fm,m,n,eta=MO
    pos=np.clip((key-21)/19,0,1) if key<=40 else 2+np.clip((key-41)/67,0,1)*5
    i=min(int(pos),7); j=min(i+1,1 if key<=40 else 7); w=pos-i; sh=lambda x,y:2*np.sin(m*np.pi*x)*np.sin(n*np.pi*y)
    dr=(1-w)*sh(NX[i],NY[i])+w*sh(NX[j],NY[j]); H=[]
    for c in range(2):
        A=dr*sh(MX[c],MY[c]); h=np.zeros(len(f),complex)
        for a_,f_,e_ in zip(A,fm,eta): h+=a_*1j*f/(f_**2-f**2+1j*e_*f_*f)
        H.append(h)
    return np.array(H)


def stereo_mags(key):
    """only the difference between the two microphones: summed power at every frequency unchanged"""
    N=2*L; f=np.fft.rfftfreq(N,1/SR); fg=np.arange(20,14000,4.); H=np.abs(board(key,fg))**2
    r=H/(H.mean(0)+1e-30); r=np.maximum(r,1e-3); return [np.interp(f,fg,np.sqrt(r[c])) for c in range(2)]


def recording(m, dyn): return fix(S.onset_trim(S.load(F[(m, dyn)])))


def steinway2(m, dyn):
    k = (m, {"pp": "v2", "mf": "v3", "ff": "v4"}[dyn])
    if k not in VN: return None
    x = fix2(S.onset_trim(S.load(os.path.join(C["vcsl"], VN[k]["file"]))))
    return fix(speed(x, f0B(IN[(m, dyn)])[0] / f0B(VN[k])[0]))


def base(m, dyn):
    """the recording, the synth, their partials' frequencies, f0 and B"""
    ref = recording(m, dyn); f0, Bc = f0B(IN[(m, dyn)])
    Bc = Bc or 1e-4 * 2.9 ** ((m - 48) / 12)
    syn = lvl(fix(S.onset_trim(S.render(m, dyn))), ref)
    fr, fs = partials(ref, f0, Bc), partials(syn, f0, Bc); k = min(len(fr), len(fs))
    return ref, syn, fr[:k], fs[:k], f0, Bc


def variants(m, dyn):
    ref, syn, fr, fs, f0, Bc = base(m, dyn)
    g = gains(ref, syn, fr, fs, f0)
    both = 10 * np.log10((bandE(ref, fr, f0).sum(1) + 1e-20) / (bandE(syn, fs, f0).sum(1) + 1e-20)).clip(-30, 30)[:, None].repeat(2, 1)
    ap = lambda q: filt(syn, lti_mags(fs, q))
    strike = lambda x: x + notch(ref, fr, f0, Bc) - notch(x, fs, f0, Bc)
    gp = ap(g); gd = decays(ref, gp, fr, fs, f0)
    V = {"synth": syn, "EQ": ap(smooth(g, fs)), "gains, both mics alike": ap(both), "gains, per mic": gp,
         "random 5 dB scatter": ap(np.random.default_rng(m).normal(0, 5, g.shape)),
         "decays": decays(ref, syn, fr, fs, f0), "strike": strike(syn), "gains + strike": strike(gp),
         "gains + decays": gd, "gains + decays + strike": strike(gd)}
    if (m, S.NEXT[dyn]) in F: V["CONTROL Iowa, next dynamic"] = recording(m, S.NEXT[dyn])
    q = next((q for q in (m + 1, m - 1) if (q, dyn) in F and (q, dyn) in IN), None)
    if q: V["CONTROL Iowa, neighbouring key"] = fix(speed(fix2(S.onset_trim(S.load(F[(q, dyn)]))), f0 / f0B(IN[(q, dyn)])[0]))
    v = steinway2(m, dyn)
    if v is not None: V["CONTROL VCSL Steinway B"] = v
    return ref, {k: lvl(v, ref) for k, v in V.items()}


def listening(m, dyn):
    """the versions for the ear (make_gap_test.py)"""
    ref, syn, fr, fs, f0, Bc = base(m, dyn)
    V = {"synth": syn, "synth_stereo": filt(syn.mean(1, keepdims=True).repeat(2, 1), stereo_mags(m))}
    g = gains(ref, syn, fr, fs, f0); gp = filt(syn, lti_mags(fs, g))
    gp = filt(syn, lti_mags(fs, np.clip(g + gains(ref, gp, fr, fs, f0), -30, 30)))   # once more: the filter's own error
    al = decays(ref, gp, fr, fs, f0)
    if m >= 45: al = al + notch(ref, fr, f0, Bc) - notch(al, fs, f0, Bc)   # below A2 the partials leave nothing between them
    V["synth_corrected"] = fade_in(phases(al, fs, relphase(ref, fr), relphase(al, fs)))
    V["recording_mono"] = monoed(ref, fr, f0)
    v = steinway2(m, dyn)
    if v is not None: V["other_steinway"] = v
    return ref, {k: lvl(v, ref) for k, v in V.items()}


def job(a):
    ref, V = variants(*a); Nr = S.specific_loudness(S.band_powers(ref))
    return [dict(midi=a[0], dyn=a[1], version=k, **S.distance(Nr, S.specific_loudness(
        S.band_powers(v) + (0 if k.startswith("CONTROL") else S.G["floor"][:, None, :])))) for k, v in V.items()]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = lambda k: next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{k}=")), None)
    if len(args) != 2 or not opt("vcsl"): sys.exit(__doc__)
    setup(args[0], args[1], opt("vcsl"))
    jobs = [(m, d) for m in range(28, 100, 6) for d in ("pp", "mf", "ff") if (m, d) in F and (m, d) in IN]
    with Pool(os.cpu_count() or 1) as p: rows = sum(p.map(job, jobs, chunksize=1), [])
    if opt("json"): json.dump(rows, open(opt("json"), "w"), indent=0)
    cols = [("all", lambda r: 1), ("A0-B2", lambda r: r["midi"] < 48), ("C3-B4", lambda r: 48 <= r["midi"] < 72), ("C5 up", lambda r: r["midi"] >= 72)]
    print(f"{len(jobs)} notes, median % (level-matched)\n| version | attack | early | sustain | " + " | ".join(c for c, _ in cols) + " |\n|" + "---|" * 8)
    for v in dict.fromkeys(r["version"] for r in rows):
        rs = [r for r in rows if r["version"] == v]; med = lambda k, f=lambda r: 1: np.median([r[k] for r in rs if f(r)])
        print(f"| {v} | " + " | ".join(f"{x:.1f}" for x in [med("attack"), med("early"), med("sustain")] + [med("score", f) for _, f in cols]) + " |")


if __name__ == "__main__":
    main()
