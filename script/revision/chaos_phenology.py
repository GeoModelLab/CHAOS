"""Sonified phenology: transition dates of the per-ring RMS envelope.
The paper fitted the curve with phenofit (Klosterman double logistic) and extracted the four dates of Gu et al.
(upturn, stabilisation, downturn, recession).  This module is an independent re-implementation: a smoothing spline of the
envelope and the same geometric definition of the dates.  It is validated against the dates stored
with the paper (see tests), with which it agrees to within a few days, not exactly."""
import numpy as np
from scipy.interpolate import UnivariateSpline

RING_DAYS = 365.0 / 60.0

def ring_doy(n=60): return (np.arange(n) + 0.5) * RING_DAYS

def norm01(v):
    v = np.asarray(v, float); r = np.nanmax(v) - np.nanmin(v)
    return np.zeros_like(v) if r < 1e-12 else (v - np.nanmin(v)) / r

def smooth_curve(rms, smoothing=0.005):
    """Daily curve from the 60 ring values: smoothing spline on the 0-1 scaled envelope."""
    t = ring_doy(len(rms)); td = np.arange(1, 366, dtype=float)
    return UnivariateSpline(t, norm01(rms), s=smoothing)(td), td

def gu_dates(curve, t):
    """Upturn (SGS), stabilisation (MAT), downturn (SEN), recession (EGS): intersections of the steepest
    recovery and senescence lines with the base line, the maximum line and the plateau trend line (Gu et al.)."""
    d1 = np.gradient(curve, t); ipk = int(np.argmax(curve))
    i_r = int(np.argmax(d1[:max(ipk, 2)])); i_s = ipk + int(np.argmin(d1[ipk:]))
    prr, psr = d1[i_r], d1[i_s]; rb = curve[i_r] - prr * t[i_r]; sb = curve[i_s] - psr * t[i_s]
    base, top = float(np.min(curve)), float(np.max(curve))
    ud, sd, dd, rd = (base - rb) / prr, (top - rb) / prr, (top - sb) / psr, (base - sb) / psr
    m = (t >= sd) & (t <= dd)
    if m.sum() > 3:
        a, b = np.polyfit(t[m], curve[m], 1)
        if abs(psr - a) > 1e-9: dd = (b - sb) / (psr - a)
    return {"SGS": float(ud), "MAT": float(sd), "SEN": float(dd), "EGS": float(rd)}

def sonified_phenology(rms):
    curve, td = smooth_curve(rms)
    return gu_dates(curve, td)

def phenophase_of_rings(dates, n=60):
    t = ring_doy(n); ph = np.full(n, "DOR", dtype=object)
    ph[(t >= dates["SGS"]) & (t < dates["MAT"])] = "GRO"; ph[(t >= dates["MAT"]) & (t < dates["SEN"])] = "GRD"
    ph[(t >= dates["SEN"]) & (t < dates["EGS"])] = "DEC"
    return ph
