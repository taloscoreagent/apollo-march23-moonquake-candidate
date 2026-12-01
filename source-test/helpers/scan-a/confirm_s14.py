"""Independent station test at a frozen list of S12 peaks; uses ObsPy, SciPy and NumPy."""
import csv
import json
from collections import defaultdict

import numpy as np
from obspy import read as read_seed
from scipy import ndimage, signal

from select_windows import ROOT, iso, read

FS = 6.625
DAY = round(86400 * FS)
LENGTH = round(300 * FS)
LAG = round(20 * FS)
CHANNELS = ("mh1", "mh2", "mhz")


def sample(utc):
    t = iso(utc)
    return round((t.hour*3600 + t.minute*60 + t.second + t.microsecond/1e6)*FS)


def series(day, channel, station="s14"):
    path = ROOT / "raw" / f"xa.{station}.00.{channel}.1971.{day}.0.mseed"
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


def score_at(scores, center):
    first, last = center-LAG, center+LAG+1
    if first < 0 or last > len(scores):
        return None
    seg = scores[first:last]
    if not np.isfinite(seg).any():
        return None
    j = np.nanargmax(seg)
    return first+int(j), float(seg[j])


def main():
    rows = read(ROOT / "windows.csv")
    ref = next(row for row in rows if row["kind"] == "reference")
    refday = iso(ref["utc"]).strftime("%j")
    start = sample(ref["utc"])
    templates = [series(refday, ch)[start:start+LENGTH] for ch in CHANNELS]
    for trace in templates:
        if np.isfinite(trace).mean() < .98:
            raise ValueError("Reference lacks coverage")
    by_day = defaultdict(list)
    for row in rows:
        if row["kind"] != "reference":
            by_day[iso(row["utc"]).strftime("%j")].append(row)
    out = []
    for day, group in sorted(by_day.items()):
        cc = np.stack([correlation(series(day, ch), tpl) for ch, tpl in zip(CHANNELS, templates)])
        # All three channels must be present and share one lag.
        scores = np.mean(cc, axis=0)
        rng = np.random.default_rng(10407 + int(day))
        for row in group:
            center = sample(row["utc"])
            record = dict(row, s14_score=None, lag_s=None, mh1=None, mh2=None, mhz=None,
                          valid_controls=0, controls_ge=None, controls_q99=None)
            real = score_at(scores, center)
            if real is not None:
                j, statistic = real
                control = []
                for q in rng.integers(LAG, len(scores)-LAG, size=1600):
                    if abs(q-center) <= FS*1800:
                        continue
                    r = score_at(scores, q)
                    if r:
                        control.append(r[1])
                record.update(s14_score=round(statistic,5),lag_s=round((j-center)/FS,3),
                              **{ch:round(float(v),5) for ch,v in zip(CHANNELS,cc[:,j])},
                              valid_controls=len(control), controls_ge=sum(v >= statistic for v in control),
                              controls_q99=round(float(np.quantile(control,.99)),5) if control else None)
            out.append(record)
    out.sort(key=lambda r:(r["kind"], -(r["s14_score"] or -1)))
    with (ROOT/"station14_results.csv").open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
