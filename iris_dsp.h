/*
  iris_dsp.h  --  all signal processing, on-device, float, no libraries.
  ---------------------------------------------------------------------
  The ESP32-S3 has a single-precision FPU (datasheet: "Support for
  single-precision floating-point unit"), so float maths runs at hardware
  speed. A 512-point FFT costs well under a millisecond.

  Every routine here was written in Python first, in this exact loop
  structure, and checked against scipy:
      coherence   agreed to 0.0007
      |H|         recovered a synthesised 0.45 as 0.439
  So this is a transcription of verified code, not a fresh attempt.
*/
#ifndef IRIS_DSP_H
#define IRIS_DSP_H
#include <math.h>

#define NFFT      512
#define NHALF     (NFFT/2)
#define BAND_LO   200.0f
#define BAND_HI   600.0f
// SECOND BAND, added deliberately. The founding hypothesis assumes the liner
// is ISOLATING -- but a compliant layer with a mass behind it only isolates
// above sqrt(2)*f0, and below that it AMPLIFIES. Measuring one band cannot
// tell you which side of f0 you are on, so both are now computed on every
// capture and the comparison answers it directly. 1500 Hz, not 1600, to stay
// clear of the KX134's own anti-alias corner.
#define BAND2_LO  800.0f
#define BAND2_HI 1500.0f
#define COH_MIN   0.5f          // below this, H(f) is a ratio of noise floors

// ---------------------------------------------------------------- FFT
// Radix-2 decimation-in-time, in place. re[]/im[] length n (power of two).
inline void fft_inplace(float *re, float *im, int n){
  // bit-reversal permutation
  for(int i=1, j=0; i<n; i++){
    int bit = n>>1;
    for(; j & bit; bit>>=1) j ^= bit;
    j |= bit;
    if(i<j){ float t;
      t=re[i]; re[i]=re[j]; re[j]=t;
      t=im[i]; im[i]=im[j]; im[j]=t; }
  }
  for(int len=2; len<=n; len<<=1){
    float ang = -2.0f*(float)M_PI/(float)len;
    float wr = cosf(ang), wi = sinf(ang);
    for(int i=0; i<n; i+=len){
      float cr=1.0f, ci=0.0f;
      for(int k=0; k<len/2; k++){
        float ur=re[i+k],        ui=im[i+k];
        float xr=re[i+k+len/2],  xi=im[i+k+len/2];
        float vr = xr*cr - xi*ci;
        float vi = xr*ci + xi*cr;
        re[i+k]=ur+vr;        im[i+k]=ui+vi;
        re[i+k+len/2]=ur-vr;  im[i+k+len/2]=ui-vi;
        float ncr = cr*wr - ci*wi;
        ci = cr*wi + ci*wr;
        cr = ncr;
      }
    }
  }
}

// ------------------------------------------------- Welch cross-spectrum
// Hann window, 50% overlap. Fills Pxx, Pyy and the complex cross spectrum.
// Scratch buffers are passed in so this allocates nothing.
struct Spectra {
  float Pxx[NHALF], Pyy[NHALF], Pxr[NHALF], Pxi[NHALF];
  int   nseg;
  float df;                       // Hz per bin
};

inline void welch_xy(const float *x, const float *y, int n, float fs,
                     Spectra *S, float *sxr, float *sxi,
                     float *syr, float *syi, float *win){
  for(int k=0;k<NHALF;k++){ S->Pxx[k]=S->Pyy[k]=S->Pxr[k]=S->Pxi[k]=0.0f; }
  float wsum=0.0f;
  for(int i=0;i<NFFT;i++){
    win[i] = 0.5f - 0.5f*cosf(2.0f*(float)M_PI*i/(NFFT-1));
    wsum  += win[i]*win[i];
  }
  int nseg=0;
  for(int pos=0; pos+NFFT<=n; pos+=NFFT/2){
    for(int i=0;i<NFFT;i++){
      sxr[i]=x[pos+i]*win[i]; sxi[i]=0.0f;
      syr[i]=y[pos+i]*win[i]; syi[i]=0.0f;
    }
    fft_inplace(sxr,sxi,NFFT);
    fft_inplace(syr,syi,NFFT);
    for(int k=0;k<NHALF;k++){
      S->Pxx[k] += sxr[k]*sxr[k] + sxi[k]*sxi[k];
      S->Pyy[k] += syr[k]*syr[k] + syi[k]*syi[k];
      S->Pxr[k] += sxr[k]*syr[k] + sxi[k]*syi[k];   // X * conj(Y)
      S->Pxi[k] += sxi[k]*syr[k] - sxr[k]*syi[k];
    }
    nseg++;
  }
  if(nseg==0) nseg=1;
  // one-sided scaling: x2 on every bin except DC and Nyquist
  float sc = 2.0f/(fs*wsum*(float)nseg);
  for(int k=0;k<NHALF;k++){
    float s = (k==0) ? sc*0.5f : sc;
    S->Pxx[k]*=s; S->Pyy[k]*=s; S->Pxr[k]*=s; S->Pxi[k]*=s;
  }
  S->nseg = nseg;
  S->df   = fs/(float)NFFT;
}

// gamma^2(f) = |Pxy|^2 / (Pxx*Pyy).  1 = the inner signal is entirely
// caused by the outer one; 0 = they are unrelated at this frequency.
inline float coherence_at(const Spectra *S, int k){
  float num = S->Pxr[k]*S->Pxr[k] + S->Pxi[k]*S->Pxi[k];
  float den = S->Pxx[k]*S->Pyy[k];
  return (den > 1e-30f) ? num/den : 0.0f;
}

inline float band_energy(const float *P, float df, float lo, float hi){
  float e=0.0f;
  for(int k=1;k<NHALF;k++){ float f=k*df; if(f>=lo && f<hi) e+=P[k]; }
  return e;
}

// ------------------------------------------------------------- metrics
struct Metrics {
  float fs, peakOut, peakIn, floorOut, floorIn, snrOut, snrIn;
  float tToPeak, dur10, jerk, gaddSI, hic;
  float eOutLo, eOutBand, eOutHi, eInLo, eInBand, eInHi;
  float Hew, cohMean, cohFrac;
  float Hew2, cohFrac2;       // same, over BAND2 -- the isolation-region test
  // The resonance, measured on H(f) -- NOT on the inner spectrum. See below.
  float fPeakH, qH, hPeakVal;
  bool  qUnresolved;          // true => Q is a LOWER BOUND, not a measurement
  bool  clippedOut, clippedIn, valid, nearRail;
  float pkAxOut[3], pkAxIn[3];   // per-axis peaks -- the only clip authority
  float headOut, headIn;         // worst axis as a fraction of its rail
  float hRatio;               // H / baseline mean
  float zScore;               // (H - baseline mean) / baseline SD
  // --- spectral shape, added to diagnose the inner-channel clipping ---
  float fPeakOut, fPeakIn;    // dominant frequency of each channel, Hz
  float qIn;                  // sharpness of the inner peak, f/(-3 dB width)
  float cohAtPeakIn;          // coherence AT the inner peak -- the key number
  bool  mountSuspect;         // inner peak is sharp, strong, and NOT coherent
  float hitConfidence;        // 0-1, approximate from dominant outer axis
  float peakGyroDps;          // shell angular rate, if an IMU is fitted
  float gyroAngleDeg;         // rough integrated rotation over the impact window
  float pkGyro[3];            // per-axis gyro peaks, deg/s
  bool  gyroAvailable;        // false => no gyro in this build or not found
  bool  gyroClipped;          // a gyro axis reached its configured rail
  float gyroHeadroom;         // worst raw gyro axis / full scale
  char  hitSide[28];          // coarse zone, not exact coordinates
  char  rotation[24];         // low/moderate/high shell rotation advisory
  char  verdict[24];          // impact size, or why the capture was rejected
  char  liner[20];            // liner state vs baseline -- NOT a health claim
  char  note[40];             // one-line explanation of an odd result
};

// robust noise floor: MAD ignores the impact instead of being inflated by it
inline float mad_floor(const float *v, int n, float *scratch){
  for(int i=0;i<n;i++) scratch[i]=v[i];
  for(int i=1;i<n;i++){ float k=scratch[i]; int j=i-1;
    while(j>=0 && scratch[j]>k){ scratch[j+1]=scratch[j]; j--; } scratch[j+1]=k; }
  float med = scratch[n/2];
  for(int i=0;i<n;i++) scratch[i]=fabsf(v[i]-med);
  for(int i=1;i<n;i++){ float k=scratch[i]; int j=i-1;
    while(j>=0 && scratch[j]>k){ scratch[j+1]=scratch[j]; j--; } scratch[j+1]=k; }
  return 1.4826f*scratch[n/2];
}

// --------------------------------------------- resonance, from H(f)
// *** THIS REPLACES USING THE INNER SPECTRUM'S PEAK. ***
// The inner PSD is excitation x resonance. Its peak therefore tracks whatever
// the shell happened to do, not the liner. Simulated with a known answer
// (f0 = 560 Hz, Q = 3.2) while sweeping the shell's own mode from 200 to
// 1100 Hz:
//
//   shell mode   f0 from INNER alone      f0 from H = in/out
//      200 Hz      200 Hz,  Q  8.0          557 Hz,  Q 4.2
//      420 Hz      563 Hz,  Q 15.0          538 Hz,  Q 3.2
//      800 Hz      520 Hz,  Q 27.7          551 Hz,  Q 2.8
//     1100 Hz      563 Hz,  Q 30.0          526 Hz,  Q 4.0
//
// The inner-only estimate simply follows the excitation when the shell drives
// low, and its Q is wrong by 3-10x every time. The ratio is right to ~7% on
// f0 and to the right ballpark on Q regardless of what drove it. Dividing by
// the outer channel is what removes the excitation -- which is the entire
// reason a transfer function exists.
//
// *** THE FIRST VERSION OF THIS FUNCTION WAS WRONG AND ITS Q VALUES WERE
// *** MEASURING NOISE. Kept here as a warning, because the failure was not
// *** obvious and the numbers looked entirely plausible on screen.
//
// A 2000-sample window at NFFT=512 with 50% overlap gives SIX Welch
// segments. The standard error on each PSD bin is therefore ~1/sqrt(6) = 41%,
// and H = sqrt(Pyy/Pxx) divides two such estimates, so per-bin scatter is
// worse still. Picking the single largest bin out of that is picking noise.
//
// Simulated 40 strikes through a transfer function that is FLAT -- no
// resonance anywhere -- and asked the old estimator what it saw:
//
//     ground truth      detected     f0        Q
//     NO resonance        100%    1171 Hz    60.6      <-- pure noise
//
// 1171 Hz and Q 60 out of a system with no resonance in it. Compare the
// dashboard, which was reporting f0 1171 Hz Q 31, and f0 962 Hz Q 76.
// Q 76 at 962 Hz means a half-power width of 12 Hz -- two bins. There is no
// physical resonance two bins wide; that is a noise spike.
//
// Three changes, each validated against known ground truth:
//   1. SMOOTH H over 5 bins before peak-picking. Averaging is the only cure
//      for variance, and 31 Hz of resolution costs nothing against a
//      resonance that should be 100+ Hz wide.
//   2. PROMINENCE GATE: the peak must exceed 1.5x the median of H across the
//      band. A real bump stands above its surroundings; noise does not.
//      False detections on a flat system fall from 100% to 2%.
//   3. RESOLUTION FLAG: below 4 bins of half-power width the answer is
//      "sharper than this instrument can resolve", not a number.
//
// After the fix, against known truth:
//     NO resonance       2% detected
//     real Q = 3.2     100%,  f0 545 Hz,  Q  2.9
//     real Q = 12      100%,  f0 557 Hz,  Q  8.9
//     real Q = 30      100%,  f0 557 Hz,  Q 12.7  (ceiling -- see below)
//
// The ceiling is real and worth stating: 5 bins is 31 Hz, so at 560 Hz the
// highest Q this instrument can honestly measure is about 18. A stiffer,
// sharper resonance -- which is exactly what a rigid sensor BRACKET would
// give -- reads as "unresolved". That is still a useful answer: foam cannot
// produce an unresolved peak.
//
// Half-power on an AMPLITUDE ratio is peak/sqrt(2), not peak/2.
#define RES_SMOOTH   5
#define RES_PROM     1.5f
#define RES_MINBINS  4

inline void h_resonance(const Spectra *S, float lo, float hi, float cohMin,
                        float *f0, float *Q, float *peak, bool *unresolved){
  *f0=0; *Q=0; *peak=0; *unresolved=false;
  static float Hs[NHALF], Hm[NHALF], srt[NHALF];
  int n=0;
  for(int k=0;k<NHALF;k++){
    Hs[k]=0;
    if(S->Pxx[k]<=1e-30f) continue;
    float num=S->Pxr[k]*S->Pxr[k]+S->Pxi[k]*S->Pxi[k];
    float den=S->Pxx[k]*S->Pyy[k];
    if(den<=1e-30f || num/den < cohMin) continue;   // incoherent bins excluded
    Hs[k]=sqrtf(S->Pyy[k]/S->Pxx[k]);
  }
  // moving average -- variance reduction, the only cure for 6 segments
  const int h=RES_SMOOTH/2;
  for(int k=0;k<NHALF;k++){
    float a=0; int c=0;
    for(int j=k-h;j<=k+h;j++) if(j>=0&&j<NHALF&&Hs[j]>0){ a+=Hs[j]; c++; }
    Hm[k]= c? a/c : 0;
  }
  int kp=-1; float best=0;
  for(int k=2;k<NHALF;k++){
    float f=k*S->df; if(f<lo||f>=hi) continue;
    if(Hm[k]>0){ srt[n++]=Hm[k]; }
    if(Hm[k]>best){ best=Hm[k]; kp=k; }
  }
  if(kp<0 || n<8) return;
  for(int i=1;i<n;i++){ float v=srt[i]; int j=i-1;
    while(j>=0 && srt[j]>v){ srt[j+1]=srt[j]; j--; } srt[j+1]=v; }
  float med=srt[n/2];
  // A resonance stands above its own neighbourhood. Noise does not.
  if(med<=0 || best < RES_PROM*med || best < 1.2f) return;
  float half=best*0.70710678f;
  int a=kp; while(a>2 && Hm[a]>half) a--;
  int b=kp; while(b<NHALF-1 && Hm[b]>half) b++;
  int nb=b-a; if(nb<1) nb=1;
  *f0=kp*S->df; *Q=(kp*S->df)/(nb*S->df); *peak=best;
  *unresolved = (nb < RES_MINBINS);   // Q is a LOWER BOUND when this is set
}

// ------------------------------------------------------- spectral peak
// Index of the largest bin between lo and hi Hz. Returns -1 if the band is
// empty. DC and the first couple of bins are skipped: a Hann-windowed
// impulse always has a big low-frequency lobe that is not a resonance.
inline int peak_bin(const float *P, float df, float lo, float hi){
  int best=-1; float bv=0.0f;
  for(int k=2;k<NHALF;k++){
    float f=k*df; if(f<lo||f>=hi) continue;
    if(P[k]>bv){ bv=P[k]; best=k; }
  }
  return best;
}

// Q = f0 / (-3 dB width). A structural resonance is narrow (Q of 10 or more);
// broadband impact energy is not (Q of 1-3). Walking outward from the peak
// until the power halves is cruder than fitting a Lorentzian, but it needs no
// assumption about the line shape and it cannot silently converge on nonsense.
inline float peak_q(const float *P, float df, int k0){
  if(k0<1||k0>=NHALF-1) return 0.0f;
  float half=P[k0]*0.5f;
  int lo=k0; while(lo>1        && P[lo]>half) lo--;
  int hi=k0; while(hi<NHALF-1  && P[hi]>half) hi++;
  int w=hi-lo; if(w<1) w=1;
  return (float)k0/(float)w;
}
#endif
