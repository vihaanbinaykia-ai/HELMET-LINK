#!/usr/bin/env python3
"""
iris_calibrate.py -- ellipsoid fit for the IRIS tumble data

    python iris_calibrate.py tumble.txt

INPUT   the serial output of IRIS_13_Calibrate, saved to a file.
        '#' comment lines and the header are ignored.

WHAT IT DOES
    Gravity is 1 g in every static orientation, so a perfect sensor puts
    every stationary reading on a unit SPHERE. A real one puts them on an
    offset, stretched ELLIPSOID:

        ((x-ox)/gx)^2 + ((y-oy)/gy)^2 + ((z-oz)/gz)^2 = 1

    Six unknowns. Expanded it is linear in its coefficients, so it solves
    by ordinary least squares -- no iteration, no initial guess:

        A x^2 + B y^2 + C z^2 + D x + E y + F z = 1

    then  ox = -D/2A,  gx = sqrt(K/A)  with K = 1 + D^2/4A + E^2/4B + F^2/4C.

WHY THIS AND NOT THE DATASHEET'S SINGLE-POINT METHOD
    That one needs an axis aligned to gravity. These sensors are BONDED TO
    A HELMET at different angles, so you cannot align both at once. The
    tumble needs no alignment at all.

    24 orientations, each averaged over 250 samples, is the target.
    Long averages matter more than many points: |a| is a magnitude,
    so per-axis noise inflates it as sqrt(1+3*sigma^2), and only
    averaging beats that down.

WHAT MATTERS
    The GAINS, not the offsets. H(f) is a ratio of the two sensors, so gain
    errors compound instead of cancelling: +-10% on the ADXL and +-8% on the
    KX is up to +-20% of systematic error in H(f) -- the same size as the
    liner attenuation being measured.
"""
import sys, numpy as np

def load(path):
    A,K=[],[]
    for ln in open(path):
        ln=ln.strip()
        if not ln or ln[0]=='#' or ln.startswith('ax,'): continue
        p=ln.split(',')
        if len(p)<6: continue
        try: v=[float(x) for x in p[:6]]
        except ValueError: continue
        A.append(v[:3]); K.append(v[3:])
    return np.array(A), np.array(K)

def fit(P, name, unit, nominal):
    """Least-squares diagonal ellipsoid. Returns offsets, gains, residual.

    PRECONDITIONING IS NOT OPTIONAL. The design matrix holds x^2 next to x.
    The ADXL375 sits at an offset of ~30 counts with a gain of ~20, so the
    squared column is ~2500 while the linear one is ~50 -- a condition
    number bad enough that lstsq returns a non-positive axis and the fit
    collapses. Centre and scale first, fit on the normalised cloud, then
    transform back exactly:
        P' = (P-m)/s   ->   off = m + s*off',   gain = s*gain'
    A synthetic tumble with known constants caught this; without the test
    it would have silently reported garbage for the ADXL only.
    """
    m = P.mean(axis=0)
    s = np.sqrt(((P-m)**2).sum(axis=1).mean())      # RMS radius
    Q = (P-m)/s
    x,y,z = Q[:,0],Q[:,1],Q[:,2]
    M = np.column_stack([x*x, y*y, z*z, x, y, z])
    coef,*_ = np.linalg.lstsq(M, np.ones(len(x)), rcond=None)
    A,B,C,D,E,F = coef
    if min(A,B,C) <= 0:
        print(f"  {name}: FIT FAILED (non-positive axis). Coverage too poor.")
        return None
    off = np.array([-D/(2*A), -E/(2*B), -F/(2*C)])
    K   = 1 + D*D/(4*A) + E*E/(4*B) + F*F/(4*C)
    gain= np.sqrt(K/np.array([A,B,C]))
    off  = m + s*off                                 # undo the scaling
    gain = s*gain

    # ---- robust pass: refit without the outliers -------------------------
    # A single non-stationary point drags a least-squares ellipsoid a long
    # way. Fit, measure each point's distance from the unit sphere, drop
    # anything beyond 2 sigma, refit. Twice is enough; more starts eating
    # good data.
    keep = np.ones(len(P), bool)
    for _ in range(2):
        r = np.linalg.norm((P-off)/gain, axis=1)
        bad = np.abs(r-r[keep].mean()) > 2*r[keep].std()
        # keep at least 70% of the points, and never fewer than 14 --
        # with 24 orientations a fixed floor of 12 would refuse to trim
        # even one genuine outlier.
        if bad.sum()==0 or (~bad).sum() < max(14, int(0.7*len(P))): break
        keep = ~bad
        Q2=(P[keep]-m)/s
        x2,y2,z2=Q2[:,0],Q2[:,1],Q2[:,2]
        M2=np.column_stack([x2*x2,y2*y2,z2*z2,x2,y2,z2])
        cf,*_=np.linalg.lstsq(M2,np.ones(keep.sum()),rcond=None)
        A,B,C,D,E,F=cf
        if min(A,B,C)<=0: break
        off=np.array([-D/(2*A),-E/(2*B),-F/(2*C)])
        K=1+D*D/(4*A)+E*E/(4*B)+F*F/(4*C)
        gain=np.sqrt(K/np.array([A,B,C]))
        off=m+s*off; gain=s*gain
    dropped = (~keep).sum()
    P = P[keep]
    # residual: how far each corrected point sits from the unit sphere
    n = np.linalg.norm((P-off)/gain, axis=1)
    print(f"\n  --- {name} ---")
    print(f"    offset  X {off[0]:+9.3f}  Y {off[1]:+9.3f}  Z {off[2]:+9.3f}   {unit}")
    print(f"    gain    X {gain[0]:9.3f}  Y {gain[1]:9.3f}  Z {gain[2]:9.3f}   {unit} per g")
    print(f"    axis spread  {100*(gain.max()-gain.min())/gain.mean():5.1f}%"
          "   (cross-axis gain mismatch)")
    print(f"    residual |a| = {n.mean():.4f} +/- {n.std():.4f}  (want 1.000 +/- <0.02)")

    # *** ABSOLUTE SCALE CHECK -- the one this script used to skip ***
    # The ellipsoid fit is SCALE-INVARIANT: it normalises any cloud to unit
    # norm, so a sensor reading 25x too small still produces a perfect
    # sphere and a residual of 1.000. Shape without size is the wrong half
    # of the problem. Gravity is 1 g, so the fitted gain must land near the
    # part's nominal counts-per-g. Anything far off is a CONFIG fault --
    # wrong range, wrong resolution, a filter eating DC -- not a calibration
    # result, and calibrating on top of it would bake the fault in.
    ratio = gain.mean()/nominal
    print(f"    fitted gain / nominal = {ratio:.3f}  (nominal {nominal:g} {unit}/g)")
    if not 0.7 < ratio < 1.4:
        print(f"    *** CONFIGURATION FAULT, not a calibration result.")
        if ratio < 1: print(f"        This sensor reports {1/ratio:.1f}x TOO SMALL.")
        else:          print(f"        This sensor reports {ratio:.1f}x TOO LARGE.")
        print(f"        The points may sit on a perfect sphere -- but it is the")
        print(f"        WRONG SIZE, and gravity is 1 g. Fix the sensor setup")
        print(f"        before calibrating: check range, resolution bit, and")
        print(f"        that no high-pass filter is removing DC.")
        return None
    if dropped: print(f"    ({dropped} outlier point(s) dropped before the final fit)")
    if n.std() > 0.05:
        print("    *** REJECT THIS FIT. Residual scatter is >2.5x the accept")
        print("        threshold, which means the points do not lie on an")
        print("        ellipsoid at all -- so offsets and gains are both")
        print("        meaningless. Almost always: not enough samples averaged")
        print("        per orientation, or the helmet was moving.")
        return None
    return off, gain

def main():
    if len(sys.argv)<2: sys.exit(__doc__)
    A,K = load(sys.argv[1])
    print("="*66)
    print(f"  {len(A)} stationary samples")
    print("="*66)
    # near-duplicate poses add rows without adding information; the fit
    # needs DIFFERENT directions, not more samples of one.
    tol = 0.04*np.abs(A).max()
    seen=[]                                    # indices of distinct poses
    for i in range(len(A)):
        if not any(np.linalg.norm(A[i]-A[j]) < tol for j in seen):
            seen.append(i)
    uniq=len(seen)
    if uniq < len(A):
        print(f"  {uniq} DISTINCT orientations ({len(A)-uniq} near-duplicates)")
        if uniq < 12:
            print("  *** too few distinct directions -- the fit has 6 parameters")
    # 6 parameters in the fit, so 16 well-averaged orientations is already
    # ~2.5x overdetermined. The old floor of 50/100 was written when each
    # point was a 12-sample window; now each is a 250-sample average and
    # 24 points is a BETTER dataset than 400 noisy ones. Quality of each
    # point, not count, is what the fit needs.
    if len(A) < 16:
        sys.exit(f"  only {len(A)} orientations -- need at least 16 "
                 "(6 parameters to fit), spread over the sphere")

    # nominal gains: ADXL375 = 1/0.049 = 20.4 counts/g; the KX library
    # already returns g, so its nominal gain is 1.0 g per g.
    ra = fit(A,"ADXL375 (outer)","counts",20.408)
    rk = fit(K,"KX134 (inner)","g",1.0)
    if not ra or not rk: return

    offA,gA = ra; offK,gK = rk
    mgA = 1000.0/gA                      # counts/g -> mg per count
    print("\n" + "="*66)
    print("  WHAT THIS MEANS")
    print("="*66)
    print(f"  ADXL375 measured scale : {mgA.mean():.1f} mg/LSB"
          f"   (datasheet 44 / 49 / 54)")
    print(f"           error vs nominal 49: {100*(mgA.mean()-49)/49:+.1f}%")
    print(f"  KX134   gain correction: {gK.mean():.4f}"
          f"   ({100*(gK.mean()-1):+.1f}% vs the library's assumption)")
    net = gK.mean()/(mgA.mean()/49)
    print(f"\n  NET EFFECT ON H(f): x{net:.4f}  ({100*(net-1):+.1f}%)")
    print("  Every H(f) measured so far is wrong by this factor. It is a")
    print("  SYSTEMATIC error -- it does not average out over repeats.")

    print("\n" + "="*66)
    print("  PASTE INTO THE CAPTURE SKETCH")
    print("="*66)
    print(f"""
// --- calibration, from iris_calibrate.py ---
// Offsets are re-measured by 'z' at runtime; GAINS are the part-specific
// numbers that 'z' cannot find, and the ones H(f) actually depends on.
const float ADXL_GAIN[3] = {{ {1/gA[0]*gA.mean():.5f}f, {1/gA[1]*gA.mean():.5f}f, {1/gA[2]*gA.mean():.5f}f }};
const float ADXL_G_PER_LSB_CAL = {mgA.mean()/1000:.6f}f;   // was 0.049 nominal
const float KX_GAIN[3]   = {{ {1/gK[0]:.5f}f, {1/gK[1]:.5f}f, {1/gK[2]:.5f}f }};
""")

if __name__=="__main__": main()
