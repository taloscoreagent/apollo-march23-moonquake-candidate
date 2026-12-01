"""Apollo PDS MiniSEED loading and whitening as used for the March 23 review.

Record-grid placement and filtering follow the method published with the
V3R1T4S Apollo calibrated-detector deposit. The decoder here is ObsPy.
"""

import io
from datetime import timezone

import numpy as np
import obspy
from obspy.io.mseed.util import get_record_information
from scipy import fft, ndimage, signal


RATE = 6.625


def read_raw_day(path, midnight):
    raw = path.read_bytes()
    length = get_record_information(io.BytesIO(raw))["record_length"]
    if len(raw) % length:
        raise ValueError(f"Truncated or mixed-length MiniSEED file: {path}")
    grid = np.full(round(86400 * RATE), -1.0)
    for offset in range(0, len(raw), length):
        trace, = obspy.read(io.BytesIO(raw[offset:offset + length]), format="MSEED")
        if trace.stats.sampling_rate != RATE:
            raise ValueError("Unexpected sampling rate")
        first = round((trace.stats.starttime.datetime.replace(tzinfo=timezone.utc) - midnight).total_seconds() * RATE)
        left = max(0, first)
        right = min(len(grid), first + len(trace))
        if left < right:
            grid[left:right] = trace.data[left - first:right - first]
    return grid


def preprocess(raw):
    valid = raw != -1
    raw[~valid] = np.median(raw[valid])
    local_median = ndimage.median_filter(raw, size=7, mode="nearest")
    residual = np.abs(raw - local_median)
    local_mad = ndimage.median_filter(residual, size=7, mode="nearest")
    bad = residual > np.maximum(3, 5 * 1.4826 * local_mad)
    raw[bad & valid] = local_median[bad & valid]
    raw -= np.median(raw[valid])
    raw[~valid] = 0
    spectrum = fft.rfft(raw)
    bandwidth = int(0.1 / (RATE / len(raw)))
    level = ndimage.uniform_filter1d(np.abs(spectrum), size=bandwidth, mode="nearest")
    whitened = fft.irfft(spectrum / np.where(level > 0, level, 1), n=len(raw))
    whitened[~valid] = 0
    sos = signal.butter(4, (0.25, 1), btype="bandpass", fs=RATE, output="sos")
    filtered = signal.sosfiltfilt(sos, whitened)
    safe = ~ndimage.maximum_filter1d(~valid, size=2 * int(20 * RATE) + 1, mode="constant", cval=False)
    filtered[~safe] = 0
    return filtered, safe
