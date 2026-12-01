"""Rescore the March 23, 1971 Apollo 12 trigger using the published frozen A1 stack."""

import argparse
from datetime import datetime, timedelta, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import sys
from urllib.request import urlopen

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "waveform"))
from pds_waveform import RATE, preprocess, read_raw_day


REPOSITORY = "elder-plinius/V3R1T4S"
REVISION = "0ef4e612d2057139e209cceeef9f2d44072bd8d3"
UPSTREAM_DIR = "known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef"
TEMPLATE_URL = (f"https://raw.githubusercontent.com/{REPOSITORY}/{REVISION}/"
                f"{UPSTREAM_DIR}/how-we-built-it/A1_s12_dev1972_templates.npz")
STACK_SHA256 = "4b0794805c2d8b720bd68363df0a120c29ecd0337c9247b54a5ade0ce5e6b635"
CHANNELS = ("mh1", "mh2", "mhz")
DAY = datetime(1971, 3, 23, tzinfo=timezone.utc)
ALERT = datetime(1971, 3, 23, 12, 44, 20, 226000, tzinfo=timezone.utc)


def options():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--template", type=Path, help="Path to the original, checksum-verified .npz")
    source.add_argument("--download-template", action="store_true",
                        help="Fetch the frozen template over HTTPS and verify it in memory")
    parser.add_argument("--raw-dir", type=Path, action="append",
                        help="Directory containing the PDS inputs; may be specified more than once")
    return parser.parse_args()


def raw_channel(channel, template_size, roots, manifest):
    pieces = []
    for delta in (0, 1):
        midnight = DAY + timedelta(days=delta)
        name = f"xa.s12.00.{channel}.1971.{midnight:%j}.0.mseed"
        path = next((root / name for root in roots if (root / name).is_file()), None)
        if path is None:
            raise FileNotFoundError(f"Missing {name}; use --raw-dir to specify its directory")
        manifest[name] = hashlib.sha256(path.read_bytes()).hexdigest()
        pieces.append(read_raw_day(path, midnight))
    # The published scan whitens a day and 2*(template length + 10) raw boundary samples.
    padded = np.concatenate([pieces[0], pieces[1][:2 * (template_size + 10)]])
    filtered, safe = preprocess(padded)
    return filtered[::2], safe[::2]


def channel_scores(template, data, safe, indices):
    unit = template - np.mean(template)
    unit = unit / np.linalg.norm(unit)
    scores = []
    for start in indices:
        window = data[start:start + len(unit)]
        coverage = np.mean(safe[start:start + len(unit)])
        centered = window - np.mean(window)
        norm_squared = np.dot(centered, centered)
        if coverage < 0.9 or norm_squared <= 1e-12:
            scores.append(float("nan"))
        else:
            scores.append(float(np.dot(unit, centered) / np.sqrt(norm_squared)))
    return scores


def main():
    args = options()
    if args.download_template:
        with urlopen(TEMPLATE_URL, timeout=30) as response:
            contents = response.read()
    else:
        contents = args.template.read_bytes()
    if hashlib.sha256(contents).hexdigest() != STACK_SHA256:
        raise ValueError("A1 template checksum does not match the published detector")
    if args.raw_dir:
        roots = args.raw_dir
    elif "APOLLO_WAVEFORM_DIR" in os.environ:
        roots = [Path(os.environ["APOLLO_WAVEFORM_DIR"])]
    else:
        base = HERE.parents[1]
        roots = [base / "scan-a" / "raw", base / "network-test" / "raw"]
    with np.load(io.BytesIO(contents), allow_pickle=False) as stack:
        templates = stack["tm"]
        screening = float(np.asarray(stack["theta"]).item())
        if tuple(stack["chans"]) != tuple("s12." + name for name in CHANNELS):
            raise ValueError("Unexpected station or channel order in template")
    fs = RATE / 2
    center = round((ALERT - DAY).total_seconds() * fs)
    # Use only samples actually within the stated 20 s interval.
    far = int(20 * fs)
    offsets = np.arange(-far, far + 1)
    manifest = {}
    values = []
    for channel, template in zip(CHANNELS, templates):
        data, safe = raw_channel(channel, len(template), roots, manifest)
        values.append(channel_scores(template, data, safe, center + offsets))
    values = np.array(values)
    mean = np.nanmean(values, axis=0)
    mean[np.isfinite(values).sum(axis=0) < 2] = np.nan
    summary = {}
    for radius in (2, 20):
        subset = np.flatnonzero(np.abs(offsets / fs) <= radius)
        winner = subset[np.nanargmax(mean[subset])]
        per_channel = subset[np.nanargmax(values[:,subset], axis=1)]
        summary[str(radius)] = {
            "number_of_window_starts": len(subset),
            "best_common_lag_seconds": offsets[winner] / fs,
            "common_lag_mean": float(mean[winner]),
            "components_at_best_common_lag": dict(zip(CHANNELS, values[:,winner].tolist())),
            "separate_component_maxima": {
                name: {"ncc": float(values[i,j]), "lag_seconds": offsets[j] / fs}
                for i,(name,j) in enumerate(zip(CHANNELS,per_channel))
            },
        }
    strong = 0.5
    result = {"station": "S12", "search_center_utc": ALERT.isoformat().replace("+00:00","Z"),
              "time_convention": "published template-window start; nominal S-onset is 30 s later",
              "frozen_stack_sha256": STACK_SHA256, "frozen_stack_url": TEMPLATE_URL,
              "sample_rate_hz": fs, "template_samples_per_component": templates.shape[1],
              "published_benchmark_screening_threshold": screening,
              "strong_candidate_component_threshold": strong,
              "strong_threshold_met_within_20_seconds": bool(np.nanmax(values) >= strong),
              "raw_source_sha256": manifest, "lag_half_width_seconds": summary}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
