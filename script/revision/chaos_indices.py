"""Per-ring ecoacoustic indices of a CHAOS soundscape, ported from the R pipeline of the paper
(seewave 'meanspec' and 'env', soundecology 'acoustic_complexity').  One ring = one second = 1/60 of the year."""
import numpy as np, wave
from scipy.signal import hilbert

RINGS = 60
BANDS = {"nee": (27.5, 55), "gpp": (55, 110), "reco": (220, 330), "evi": (440, 880)}

def read_wav(path):
    with wave.open(str(path), "rb") as w:
        sr = w.getframerate(); x = np.frombuffer(w.readframes(w.getnframes()), dtype="<i2").astype(np.float64)
    return x, sr

def ring_segments(x, sr, rings=RINGS):
    """Second r covers samples [r*sr, (r+1)*sr). If the last second is incomplete the previous one is reused,
    as in Sonification_analysis.R."""
    segs = []
    for r in range(rings):
        s = x[r * sr:(r + 1) * sr]
        if len(s) < sr and r > 0: s = x[(r - 1) * sr:r * sr]
        segs.append(s)
    return segs

def _window(wl, name):
    k = np.arange(wl)
    return 0.54 - 0.46 * np.cos(2 * np.pi * k / (wl - 1)) if name == "hamming" else 0.5 - 0.5 * np.cos(2 * np.pi * k / (wl - 1))

def _stdft(x, wl, wn):
    """seewave::stdft with ovlp = 0: columns of 2*|FFT|/wl, first wl/2 bins."""
    starts = np.arange(0, len(x) + 1 - wl, wl); w = _window(wl, wn)
    return np.array([2 * np.abs(np.fft.fft(x[s:s + wl] * w))[:wl // 2] / wl for s in starts]).T

def meanspec(x, wl=512):
    """seewave::meanspec(wl=512, norm=TRUE): mean amplitude spectrum scaled to a maximum of 1."""
    a = _stdft(x, wl, "hanning").mean(axis=1)
    return a / a.max()

def acoustic_complexity(x, sr, max_freq=1200.0, min_freq=0.0, j=0.2, fft_w=512):
    """soundecology::acoustic_complexity, mono branch (AciTotAll_left).
    max_freq = 1200 Hz reproduces the values stored with the paper; the R script in the repository says 3000."""
    z = _stdft(x, fft_w, "hamming"); z = z / z.max()
    fk = np.arange(fft_w // 2) * sr / fft_w / 1000.0
    lo = int(np.argmin(np.abs(fk - min_freq / 1000))); hi = int(np.argmin(np.abs(fk - max_freq / 1000)))
    a = z[lo:hi + 1]; cols = a.shape[1]; dur = len(x) / sr
    n_j = int(np.floor(dur / j)); per_j = int(np.floor(j / (dur / cols))); tot = 0.0
    for q in range(n_j):
        s = a[:, q * per_j:(q + 1) * per_j]
        tot += float(np.sum(np.abs(np.diff(s, axis=1)).sum(axis=1) / s.sum(axis=1)))
    return tot

def band_rms(x, sr, lo, hi):
    """RMS of the signal after an ideal FFT band-pass, as band_rms() in the R script (signal scaled to [-1, 1])."""
    s = x / 32768.0; n = len(s); sp = np.fft.rfft(s); f = np.arange(len(sp)) * sr / n
    sp[(f < lo) | (f > hi)] = 0
    return float(np.sqrt(np.mean(np.fft.irfft(sp, n) ** 2)))

def ring_indices(x, sr):
    s = x / 32768.0
    a = meanspec(x); p = a / (a.sum() + 1e-20); pe = p[p > 1e-12]
    env = np.abs(hilbert(x)); e = env / (env.sum() + 1e-20); ee = e[e > 1e-12]
    out = {"rms": float(np.sqrt(np.mean(s ** 2))), "zcr": float(np.sum(np.abs(np.diff(np.sign(s)))) / (2 * len(s))),
           "aci": acoustic_complexity(x, sr), "SFM": float(np.exp(np.mean(np.log(a + 1e-20))) / (np.mean(a) + 1e-20)),
           "Hf": float(-np.sum(pe * np.log2(pe)) / np.log2(len(a))), "Ht": float(-np.sum(ee * np.log2(ee)) / np.log2(len(env)))}
    for k, (lo, hi) in BANDS.items(): out["e_" + k] = band_rms(x, sr, lo, hi)
    return out

def soundscape_indices(path):
    import pandas as pd
    x, sr = read_wav(path)
    return pd.DataFrame([dict(second=r + 1, **ring_indices(s, sr)) for r, s in enumerate(ring_segments(x, sr))])
