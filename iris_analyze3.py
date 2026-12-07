#!/usr/bin/env python3
"""
iris_analyze3.py -- IRIS transfer-function analysis, SEPARATED sensors

    python iris_analyze3.py event.csv

MOUNTING THIS ASSUMES  (v2 wrongly assumed the sensors were co-located)
    ADXL375  -> OUTER, bonded to the helmet shell        = a_out
    KX134    -> INNER, on the liner face toward the head = a_in
    foam/EPS liner in the path between them.

WHAT THAT CHANGES
    The differential a_out - a_in and the ratio H(f) are no longer artefacts
    to be warned about -- they are the measurement the project exists for.

    It also invalidates the scalar-correlation test used in v2. With foam
    between the sensors, LOW broadband correlation is EXPECTED: decoupling
    the two faces at high frequency is precisely what a liner does. Reading
    r ~ 0 as "a sensor is lying" was the wrong test for this geometry.

THE RIGHT TEST IS COHERENCE, RESOLVED BY FREQUENCY
    gamma^2(f) = |Pxy|^2 / (Pxx * Pyy),  0 to 1.

    It answers: at THIS frequency, is the inner signal actually caused by the
    outer one? Expect:
        low f       whole helmet moves as one rigid body -> coherence HIGH
        200-600 Hz  the liner decouples the faces        -> coherence FALLS
        where gamma^2 < ~0.5, H(f) is a ratio of two noise floors and must
        NOT be reported as a transfer function.

    This is the guard v1 and v2 lacked: H(f) always produced a number, and
    the number was meaningless wherever the two channels were unrelated.

SUMMARY STATISTIC -- energy-weighted, not mean-of-ratios
    mean|H| over bins treats a bin with no signal the same as a bin carrying
    the impact. Tiny denominators produce huge ratios and drag the mean above
    1. On analyse_5.csv the mean said +0.7 dB (amplifies) while the energy
    ratio said -1.7 dB (attenuates) -- opposite conclusions, same data.
    The energy-weighted form is reported as the headline.

STILL ENFORCED FROM v2
    Step 1 refuses to compute impact metrics on a capture with no impact.
"""
import sys, glob, math
import numpy as np
from scipy import signal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BAND       = (200.0, 600.0)
COH_MIN    = 0.5
C_OUT, C_IN, C_H = "#2a78d6", "#eb6834", "#1baf7a"
INK, MUTED, GRID = "#1a1a1a", "#5c5c5c", "#d8d8d6"
DENS = {"outer_ADXL375": 5.0e-3, "inner_KX134": 300e-6*8}


def load(path):
    t,a,k,g = [],[],[],[]
    for line in open(path):
        line=line.strip()
        if not line or line[0]=="#" or line.startswith("i,"): continue
        p=line.split(",")
        if len(p)<5: continue
        try:
            t.append(float(p[1])); a.append(float(p[2]))
            k.append(float(p[3])); g.append(float(p[4]))
        except ValueError: continue
    if len(t)<64: raise ValueError(f"{path}: only {len(t)} samples")
    return map(np.array,(t,a,k,g))


def nfloor(x):
    return 1.4826*np.median(np.abs(x-np.median(x)))


def analyse(path):
    t,OUT,IN,G = load(path)
    dt=np.diff(t)/1000.0
    fs=1.0/np.median(dt[dt>0]); n=len(t)

    print("\n"+"="*72)
    print(f"  {path}")
    print("  MOUNTING: ADXL375 = OUTER shell,  KX134 = INNER liner face")
    print("="*72)
    print(f"  {n} samples, {t[-1]-t[0]:.1f} ms, {fs:.0f} Hz, Nyquist {fs/2:.0f} Hz")

    # ---- STEP 1 : is there an impact ----
    print("\n  STEP 1 -- IS THERE AN IMPACT?")
    ev={}
    for nm,x in (("outer_ADXL375",OUT),("inner_KX134",IN)):
        nf=nfloor(x); pk=float(np.abs(x-np.median(x)).max())
        s=pk/nf if nf>0 else 0
        ev[nm]=dict(nf=nf,pk=pk,snr=s,ok=s>=8)
        print(f"    {nm:14s} peak {pk:7.2f} g  floor {nf:6.3f} g"
              f"  ratio {s:6.1f}  {'EVENT' if s>=8 else 'no event'}")
    # rail check -- the KX134 is +-64 g PER AXIS. |a| can legitimately reach
    # 64*sqrt(3) = 110.9 g with three unrailed axes, so a large magnitude is
    # not proof of clipping -- but it is a warning. Only the sketch's per-axis
    # counter can settle it.
    if ev['inner_KX134']['pk'] > 62:
        print(f"\n    ! inner peak {ev['inner_KX134']['pk']:.1f} g is near/above the")
        print( "      KX134's +-64 g PER-AXIS rail. |a| up to 110.9 g is possible")
        print( "      without clipping, so check the sketch's clip counter. A")
        print( "      flat-topped peak corrupts peak g AND the whole spectrum.")
    have=any(v['ok'] for v in ev.values())
    if not have:
        print("\n    *** NO IMPACT. A hammer strike gives peak/noise in the")
        print("        HUNDREDS. Steps 3-5 skipped -- they would describe noise.")

    # ---- STEP 2 : attenuation ----
    print("\n  STEP 2 -- PEAK ATTENUATION ACROSS THE LINER")
    po,pi = ev['outer_ADXL375']['pk'], ev['inner_KX134']['pk']
    print(f"    outer {po:7.2f} g   inner {pi:7.2f} g")
    if po>0:
        print(f"    inner/outer {pi/po:6.3f}   ->  liner removed {100*(1-pi/po):.1f}%"
              " of PEAK acceleration")
    print("    (peak ratio is a single number; H(f) below is the real result)")

    if not have:
        print("\n  STEPS 3-5 SKIPPED (no event)\n")
        return None

    # ---- STEP 3 : coherence ----
    print("\n  STEP 3 -- COHERENCE: where is H(f) TRUSTWORTHY?")
    nper=min(256,n//8)
    f,coh = signal.coherence(OUT-OUT.mean(), IN-IN.mean(), fs=fs, nperseg=nper)
    sel=(f>=BAND[0])&(f<BAND[1])
    print(f"    mean coherence in {BAND[0]:.0f}-{BAND[1]:.0f} Hz: {coh[sel].mean():.3f}")
    good=coh[sel]>=COH_MIN
    print(f"    bins above {COH_MIN}: {good.sum()} of {sel.sum()}"
          f"  ({100*good.mean():.0f}%)")
    if good.mean()<0.3:
        print("    *** LOW. Most of the band is NOT causally linked outer->inner.")
        print("        H(f) there is a ratio of noise floors, not a transfer")
        print("        function. Either the impact was too weak, or the inner")
        print("        sensor is not mechanically coupled to what you think.")
    else:
        print("    -> enough of the band is coherent for H(f) to mean something.")

    # ---- STEP 4 : H(f) ----
    print("\n  STEP 4 -- TRANSFER FUNCTION H(f) = |FFT_in| / |FFT_out|")
    fo,Po = signal.welch(OUT-OUT.mean(), fs=fs, nperseg=nper)
    fi,Pi = signal.welch(IN -IN.mean(),  fs=fs, nperseg=nper)
    H = np.sqrt(Pi/(Po+1e-18))
    Hb = H[(fo>=BAND[0])&(fo<BAND[1])]
    cb = coh[(f>=BAND[0])&(f<BAND[1])]
    trust = Hb[cb>=COH_MIN]
    # *** Which average? This is not cosmetic. ***
    # mean|H| weights every bin equally, so bins where the OUTER signal is
    # nearly noise (tiny denominator -> huge ratio) count as much as bins
    # carrying the real impact energy. That drags the mean above 1 and can
    # invert the conclusion. The energy-weighted form weights each bin by the
    # signal actually in it, and is the defensible summary for a transfer
    # function. Reported side by side so any disagreement is visible.
    bsel = (fo>=BAND[0])&(fo<BAND[1])
    ew   = float(np.sqrt(Pi[bsel].sum()/(Po[bsel].sum()+1e-18)))
    print(f"    energy-weighted |H|  {ew:.3f}   -> {20*np.log10(ew+1e-9):+.1f} dB"
          "   <- USE THIS")
    print(f"    mean of bin ratios   {Hb.mean():.3f}   (inflated by low-signal bins)")
    print(f"    median of bin ratios {np.median(Hb):.3f}   (robust)")
    if len(trust):
        print(f"    coherent bins, mean  {trust.mean():.3f}")
    if (ew-1.0)*(Hb.mean()-1.0) < 0:
        print("\n    *** mean and energy-weighted DISAGREE ON DIRECTION.")
        print("        One says the liner amplifies, the other says it")
        print("        attenuates. Trust the energy-weighted number: the mean")
        print("        is being dragged by bins with almost no signal in them.")
    # A verdict is only meaningful where the two channels are causally
    # linked. Step 3 already measured that. Printing "attenuates 59%" under
    # 0% coherence -- as this script previously did -- states a conclusion
    # the data cannot support, and it is the number a reader will quote.
    if good.mean() < 0.25:
        print(f"\n    *** NO VERDICT. Only {100*good.mean():.0f}% of the band is coherent,")
        print( "        so |H| here is a ratio of two noise floors, not a")
        print( "        transfer function. The number above is arithmetic, not")
        print( "        physics. Hit harder or fix the SNR, then re-measure.")
    else:
        print(f"\n    verdict: liner {'ATTENUATES' if ew<1 else 'AMPLIFIES'} the band by"
              f" {abs(1-ew)*100:.0f}%   [{100*good.mean():.0f}% of band coherent]")
    print("\n    NOTE: ADXL375 and KX134 are still DIFFERENT parts. Their noise")
    print("    floors differ ~27x, and that sits inside H(f) wherever signal is")
    print("    weak. Two matched KX134s remove this. Coherence gating is the")
    print("    honest workaround until then.")

    # ---- STEP 5 : bands ----
    print("\n  STEP 5 -- ENERGY BY BAND")
    print(f"    {'band':14s} {'outer':>10s} {'inner':>10s} {'ratio':>8s}")
    for lo,hi in ((20,200),(200,600),(600,1600)):
        s=(fo>=lo)&(fo<hi)
        eo,ei = Po[s].sum(), Pi[s].sum()
        print(f"    {f'{lo}-{hi} Hz':14s} {eo:10.4f} {ei:10.4f} {ei/(eo+1e-18):8.3f}"
              + ("   <- the band" if lo==200 else ""))

    plot(path,t,OUT,IN,fs,f,coh,fo,H,ev)
    return True


def plot(path,t,OUT,IN,fs,fc,coh,fo,H,ev):
    fig,ax=plt.subplots(4,1,figsize=(11.5,13.5))
    tt=t-t[0]
    for a in ax:
        a.grid(alpha=.25,color=GRID,linewidth=.8); a.set_facecolor("#fcfcfb")
        for s in ("top","right"): a.spines[s].set_visible(False)
        for s in ("bottom","left"): a.spines[s].set_color(GRID)
        a.tick_params(colors=MUTED,labelsize=9)
    fig.suptitle(f"IRIS  —  {path}\nADXL375 outer shell  ·  KX134 inner liner face",
                 fontweight="bold",color=INK,fontsize=13)

    ax[0].plot(tt,OUT,lw=1.1,color=C_OUT,label="outer (ADXL375)")
    ax[0].plot(tt,IN, lw=1.1,color=C_IN, label="inner (KX134)")
    ax[0].set_title("1. Time domain — the gap between these two IS the liner's work",
                    color=INK,fontsize=10,loc="left")
    ax[0].set_ylabel("|a| (g)",color=MUTED); ax[0].set_xlabel("time (ms)",color=MUTED)
    ax[0].legend(frameon=False,labelcolor=INK)

    ax[1].specgram(OUT-OUT.mean(),NFFT=256,Fs=fs,noverlap=192,cmap="Blues")
    ax[1].set_title("2. Outer spectrogram — impact = bright vertical stripe",
                    color=INK,fontsize=10,loc="left")
    ax[1].set_ylabel("frequency (Hz)",color=MUTED); ax[1].set_xlabel("time (s)",color=MUTED)

    ax[2].plot(fc,coh,lw=1.4,color=C_H)
    ax[2].axhline(COH_MIN,color=MUTED,ls="--",lw=1)
    ax[2].axvspan(*BAND,color="#f0a05a",alpha=.15)
    ax[2].text(BAND[1]+30,COH_MIN+.03,f"γ² = {COH_MIN} — below this H(f) is noise",
               fontsize=9,color=INK)
    ax[2].set_ylim(0,1.02); ax[2].set_xlim(0,min(fs/2,1600))
    ax[2].set_title("3. Coherence — where the inner signal is genuinely CAUSED by the outer",
                    color=INK,fontsize=10,loc="left")
    ax[2].set_ylabel("γ²",color=MUTED); ax[2].set_xlabel("frequency (Hz)",color=MUTED)

    ax[3].semilogy(fo,H+1e-9,lw=1.4,color=C_H)
    ax[3].axvspan(*BAND,color="#f0a05a",alpha=.15)
    ax[3].axhline(1.0,color=MUTED,ls="--",lw=1)
    ax[3].text(sum(BAND)/2,ax[3].get_ylim()[1],"200–600 Hz band",
               ha="center",va="top",fontsize=9,color=MUTED)
    ax[3].set_xlim(0,min(fs/2,1600))
    ax[3].set_title("4. H(f) = inner / outer — below 1 means the liner attenuates",
                    color=INK,fontsize=10,loc="left")
    ax[3].set_ylabel("|H|",color=MUTED); ax[3].set_xlabel("frequency (Hz)",color=MUTED)

    plt.tight_layout(rect=[0,0,1,.965])
    out=path.rsplit(".",1)[0]+"_Hf.png"
    plt.savefig(out,dpi=110,facecolor="white")
    print(f"\n  plot -> {out}\n")


def main():
    args=sys.argv[1:]
    if not args: sys.exit(__doc__)
    files=[]
    for p in args: files.extend(sorted(glob.glob(p)) or [p])
    for p in files:
        try: analyse(p)
        except Exception as e: print(f"\n  {p}: {e}")

if __name__=="__main__": main()
