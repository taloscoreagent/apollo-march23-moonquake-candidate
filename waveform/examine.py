"""Run the preregistered, local physical checks on the 1971-03-23 A1 candidate."""
import itertools
import json
import os
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy import signal
from pds_waveform import RATE, preprocess, read_raw_day

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
RAW = Path(os.environ.get("APOLLO_WAVEFORM_DIR", BASE / "scan-a" / "raw"))

CHANNELS = ("mh1", "mh2", "mhz")
TIMES = {"candidate": "1971-03-23T12:44:20.226", "feb": "1971-02-22T15:53:50.188",
         "june": "1971-06-12T06:39:57.283"}
STATIONS = ("s12", "s14")
N = round(450 * RATE)
LAG = round(8 * RATE)


def filter_band(values, low, high, kind="bandpass"):
    sos = signal.butter(4, [low, high], fs=RATE, btype=kind, output="sos")
    return signal.sosfiltfilt(sos, values, axis=1)


def subset(data, start, seconds, center):
    a = center + round(start * RATE)
    return data[:, a:a + round(seconds * RATE)]


def pearson(x, y):
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=1, keepdims=True)
    return (x * y).sum(axis=1) / np.sqrt((x*x).sum(axis=1) * (y*y).sum(axis=1))


def best_lag(target, template, center, refcenter):
    ref = template[:, refcenter:refcenter + N]
    scores = [pearson(target[:, center + d:center + d + N], ref).mean()
              for d in range(-LAG, LAG + 1)]
    idx = int(np.argmax(scores))
    return idx - LAG, float(scores[idx])


def read_record(station, timestamp):
    date = datetime.fromisoformat(timestamp).replace(tzinfo=timezone.utc)
    midnight = date.replace(hour=0, minute=0, second=0, microsecond=0)
    center = round((date - midnight).total_seconds() * RATE)
    raw = []
    for channel in CHANNELS:
        path = RAW / f"xa.{station}.00.{channel}.1971.{date:%j}.0.mseed"
        raw.append(read_raw_day(path, midnight))
    raw = np.array(raw)
    white, safe = zip(*(preprocess(trace.copy()) for trace in raw))
    clean = np.array([np.where(x != -1, x - np.median(x[x != -1]), 0) for x in raw])
    filtered = filter_band(clean, 0.25, 1.00)
    # Crop after whole-day preprocessing. Times in the crop use the original window start.
    lo = center - round(18100 * RATE)
    hi = center + round(1000 * RATE)
    return {"center": center - lo, "white": np.array(white)[:, lo:hi],
            "safe": np.array(safe)[:, lo:hi], "filtered": filtered[:, lo:hi], "raw": raw[:, lo:hi]}


def background_energy(record, step):
    center = record["center"]
    energies = []
    for offset in range(-18000, -1200 - step + 1, step):
        window = subset(record["filtered"], offset, step, center)
        safe = subset(record["safe"], offset, step, center)
        if safe.mean(axis=1).min() >= 0.98:
            energies.append(np.mean(window * window, axis=1))
    return np.array(energies)


def quality(record):
    raw = subset(record["raw"], 0, 450, record["center"])
    result = {}
    for ch, x in zip(CHANNELS, raw):
        valid = x != -1
        runs = [sum(1 for _ in g) for value, g in itertools.groupby(x) if value != -1]
        # An isolated raw change with two >8 DU opposite steps and nearly equal neighboring values.
        diffs = np.diff(x)
        spikes = ((np.abs(diffs[:-1]) > 8) & (np.abs(diffs[1:]) > 8)
                  & (diffs[:-1] * diffs[1:] < 0) & (np.abs(x[2:] - x[:-2]) < 3)
                  & valid[:-2] & valid[1:-1] & valid[2:])
        result[ch] = {"live_fraction": float(valid.mean()), "rail_count": int(np.isin(x, (0,1023)).sum()),
                      "longest_identical_run_s": max(runs) / RATE, "isolated_steps": int(spikes.sum())}
    return result


def energy_test(record):
    broad = record["filtered"]
    center = record["center"]
    background = background_energy(record, 120)
    baseline = np.median(background, axis=0)
    bg_score = np.mean(background / baseline, axis=1)
    result = {"eligible_120s_background_blocks": len(background), "early_to_late": []}
    for start in (30, 150, 270):
        piece = subset(broad, start, 120, center)
        score_ch = np.mean(piece*piece, axis=1) / baseline
        score = float(np.mean(score_ch))
        result["early_to_late"].append({"offset_from_nominal_s": start-30, "component_energy_ratio": score_ch.tolist(),
                                        "mean_ratio": score, "fraction_background_at_least": float((bg_score>=score).mean())})
    fast = background_energy(record, 10)
    scale = np.median(fast, axis=0)
    fast_bg = np.mean(fast / scale, axis=1)
    offsets = list(range(-90, 91, 10))
    observed = []
    for offset in offsets:
        window = subset(broad, 30+offset, 10, center)
        observed.append(float(np.mean(np.mean(window*window, axis=1) / scale)))
    result["eligible_10s_background_blocks"] = len(fast)
    result["onset_s_relative_to_nominal"] = {}
    for q in (0.9,0.95,0.99):
        cutoff = float(np.quantile(fast_bg,q))
        starts = [offsets[i] for i in range(len(offsets)-2) if min(observed[i:i+3]) > cutoff]
        result["onset_s_relative_to_nominal"][str(q)] = starts[0] if starts else None
    return result


def dominant_band(record):
    piece = subset(record["filtered"], 30, 120, record["center"])
    freq, spec = signal.welch(piece, fs=RATE, nperseg=round(60*RATE), axis=1)
    usable = (freq>=0.25)&(freq<=1)
    spec = spec / spec[:,usable].sum(axis=1,keepdims=True)
    edges = np.linspace(.25,1,16)
    power = [np.mean(spec[:,(freq>=a)&(freq<b)].sum(axis=1)) for a,b in zip(edges,edges[1:])]
    i = int(np.argmax(power))
    return float(edges[i]),float(edges[i+1]),float(power[i])


def eigenaxis(piece):
    vals, vecs = np.linalg.eigh(np.cov(piece))
    return vecs[:,-1], float(vals[-1] / vals.sum())


def angle(a, b):
    return float(np.rad2deg(np.arccos(np.clip(abs(np.dot(a,b)), 0, 1))))


def main():
    records = {(k,st): read_record(st,ts) for k,ts in TIMES.items() for st in STATIONS}
    result = {}
    for station in STATIONS:
        current = records["candidate",station]
        c = current["center"]
        x = current["white"]
        lo,hi,share = dominant_band(current)
        early_axis, early_share = eigenaxis(subset(current["filtered"],30,120,c))
        late_axis, late_share = eigenaxis(subset(current["filtered"],150,120,c))
        noise_axis, noise_share = eigenaxis(subset(current["filtered"],-300,120,c))
        result[station] = entry = {
            "quality": quality(current), "energy": energy_test(current),
            "strongest_early_band_hz": [lo,hi], "band_energy_fraction": share,
            "principal_energy_axis": {"leading_variance_fractions_early_late_pre": [early_share,late_share,noise_share],
                                      "early_vs_late_deg": angle(early_axis,late_axis),
                                      "early_vs_pre_deg": angle(early_axis,noise_axis)},
            "reference_matches": {},
        }
        for label in ("feb","june"):
            reference = records[label,station]
            ref, rc = reference["white"], reference["center"]
            lag, broad = best_lag(x, ref, c, rc)
            a, b = x[:,c+lag:c+lag+N], ref[:,rc:rc+N]
            valid_pair = current["safe"][:,c+lag:c+lag+N] & reference["safe"][:,rc:rc+N]
            complete = [float(np.corrcoef(ac[valid], bc[valid])[0,1])
                        for ac,bc,valid in zip(a,b,valid_pair)]
            by_band = {}
            for low,high in ((.25,.45),(.45,.70),(.70,1.0)):
                first = filter_band(x,low,high)[:,c+lag:c+lag+N]
                second = filter_band(ref,low,high)[:,rc:rc+N]
                by_band[f"{low:.2f}-{high:.2f}"] = float(pearson(first,second).mean())
            first = filter_band(x,lo,hi,"bandstop")[:,c+lag:c+lag+N]
            second = filter_band(ref,lo,hi,"bandstop")[:,rc:rc+N]
            reverse = ref[:,rc:rc+N][:,::-1]
            _, reverse_score = best_lag(x,reverse,c,0)
            other = records[label, "s14" if station=="s12" else "s12"]
            _, swapped = best_lag(x,other["white"],c,other["center"])
            ref_axis,_ = eigenaxis(subset(reference["filtered"],30,120,rc))
            time_chunks = [float(pearson(a[:,start:end],b[:,start:end]).mean())
                           for start,end in zip(np.linspace(0,N,4,dtype=int)[:-1],np.linspace(0,N,4,dtype=int)[1:])]
            entry["reference_matches"][label] = {
                "lag_s": lag / RATE, "broad_mean": broad, "broad_channels": pearson(a,b).tolist(),
                "valid_paired_fraction_per_channel": valid_pair.mean(axis=1).tolist(),
                "mean_on_paired_live_samples": float(np.mean(complete)),
                "fixed_lag_band_means": by_band, "mean_after_notch": float(pearson(first,second).mean()),
                "time_thirds_mean": time_chunks, "reversed_template_best": reverse_score,
                "other_station_template_best": swapped, "early_motion_axis_angle_deg": angle(early_axis,ref_axis),
            }
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
