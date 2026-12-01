"""Apollo waveform preprocessing and NCC helpers used by the March 23 stack test."""
from pathlib import Path
import numpy as np
from obspy import read as read_seed
from scipy import signal, ndimage
ROOT=Path(__file__).resolve().parent
FS=6.625
DAY=round(86400*FS)
LENGTH=round(300*FS)
CHANNELS=("mh1","mh2","mhz")
def raw_path(filename):
    packaged=ROOT/"raw"/filename
    if packaged.exists():return packaged
    return ROOT.parent.parent/"network-test"/"raw"/filename

def series(day, channel, station="s14"):
    path = raw_path(f"xa.{station}.00.{channel}.1971.{day}.0.mseed")
    x = np.full(DAY, np.nan)
    if not path.exists():
        return x
    for tr in read_seed(str(path)):
        start = round((float(tr.stats.starttime) - float(tr.stats.starttime.replace(
            hour=0, minute=0, second=0, microsecond=0))) * FS)
        a, b = max(0, start), min(DAY, start+len(tr))
        if a < b:
            x[a:b] = tr.data[a-start:b-start]
    valid = np.isfinite(x) & (x > 0) & (x < 1023)
    if valid.sum() < LENGTH:
        return np.full(DAY, np.nan)
    index = np.arange(DAY)
    x = np.interp(index, index[valid], x[valid])
    median = ndimage.median_filter(x, size=9)
    mad = ndimage.median_filter(abs(x-median), size=9)
    x = np.where(abs(x-median) > np.maximum(4, 7*mad), median, x)
    # Balance the station resonance using the day's typical noise spectrum.
    f, psd = signal.welch(x, FS, nperseg=512, average="median")
    smooth = ndimage.gaussian_filter1d(psd, 3)
    floor = max(1e-8, np.median(smooth[(f>.30) & (f<1.1)])*.02)
    gain = np.interp(f, [0,.25,.35,.95,1.05,FS/2], [0,0,1,1,0,0]) / np.sqrt(np.maximum(smooth, floor))
    kernel = signal.firwin2(129, f, gain, fs=FS)
    out = signal.oaconvolve(x-np.median(x), kernel, mode="same")
    # Discard padding adjacent to gaps of at least 5 s. Isolated missing samples
    # are interpolated but still count against the window's 98% coverage rule.
    labels,nlabels = ndimage.label(~valid)
    lengths = np.bincount(labels, minlength=nlabels+1)
    long_gap = (labels > 0) & (lengths[labels] >= round(5*FS))
    bad = (~valid) | ndimage.maximum_filter1d(long_gap, size=129)
    out[bad] = np.nan
    out[:65] = out[-65:] = np.nan
    return out


def correlation(x, ref):
    ok = np.isfinite(x)
    y = np.where(ok, x, 0)
    # Tolerate occasional dropout while computing normalized correlations.
    v = np.where(np.isfinite(ref), ref, 0)
    v = v - v.mean()
    def rolling_sum(z):
        s = np.r_[0., np.cumsum(z, dtype=float)]
        return s[LENGTH:] - s[:-LENGTH]
    total = rolling_sum(y)
    energy = rolling_sum(y*y) - total*total/LENGTH
    count = rolling_sum(ok)
    denom = np.sqrt(np.maximum(energy, 0))*np.linalg.norm(v)
    numerator = signal.oaconvolve(y, v[::-1], mode="valid")
    result = np.full(numerator.shape, np.nan)
    np.divide(numerator, denom, out=result, where=(count >= .98*LENGTH) & (denom > 1e-8))
    return result


