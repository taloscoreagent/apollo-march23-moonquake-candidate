#!/usr/bin/env python3
"""Score A1 monthly timing using independent years and fixed circular kernels."""
import argparse
import bisect
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import random

HERE = Path(__file__).resolve().parent
UTC = dt.timezone.utc
J2000 = dt.datetime(2000, 1, 1, 12, tzinfo=UTC)
CANDIDATE = dt.datetime.fromisoformat('1971-03-23T12:44:20.226+00:00')
PERIODS = (27.5545, 27.2122)
SOURCE_SHA = 'f95743b280692b81299b23fecf25979fb96a67f7717f85399fa859c0a0b9b93c'
ALERT_SHA = '9b9679ade32066c13ff7ea3a7d0173c826b215f4f23cd761f491b47f1405f4c5'
SEED = 19710323
BINS = 720


def extract(source, output):
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError('The PDS source differs from the documented edition')
    with source.open(newline='') as stream, output.open('w', newline='') as dest:
        writer = csv.writer(dest, lineterminator='\n')
        writer.writerow(['catalogue_start_utc'])
        for row in csv.DictReader(stream):
            if row['T2'].strip() == 'A' and row['N2'].strip() == '1':
                start = dt.datetime.strptime(row['Y'] + row['JD'].zfill(3) + row['S'].zfill(4), '%y%j%H%M')
                writer.writerow([start.strftime('%Y-%m-%dT%H:%MZ')])


def read_times(path, column):
    with path.open(newline='') as stream:
        return [dt.datetime.fromisoformat(row[column].replace('Z', '+00:00'))
                for row in csv.DictReader(stream)]


def extract_alerts(source):
    if hashlib.sha256(source.read_bytes()).hexdigest() != ALERT_SHA:
        raise ValueError('The public trigger file differs from the documented edition')
    known = read_times(HERE / 'a1_catalogue_starts.csv', 'catalogue_start_utc')
    with source.open(newline='') as stream, (HERE / 's12_unmatched_starts.csv').open('w', newline='') as dest:
        writer = csv.writer(dest, lineterminator='\n')
        writer.writerow(['window_start_utc'])
        for row in csv.DictReader(stream):
            start = dt.datetime.fromisoformat(row['window_start_utc'].replace('Z', '+00:00'))
            # The original detector's matching convention uses a projected onset.
            onset = start + dt.timedelta(seconds=30)
            if min(abs((time - onset).total_seconds()) for time in known) > 300:
                writer.writerow([row['window_start_utc']])


def angles(time):
    # Meeus, chapter 47. UTC in place of TT changes either angle by less than
    # 0.01 degree in 1971, well within the resolution of the phase density.
    t = (time - J2000).total_seconds() / 86400 / 36525
    anomaly = 134.9633964 + 477198.8675055*t + .0087414*t*t + t**3/69699 - t**4/14712000
    latitude = 93.2720950 + 483202.0175233*t - .0036539*t*t - t**3/3526000 + t**4/863310000
    return anomaly % 360, latitude % 360


class PhaseDensity:
    def __init__(self, training, period, width_days):
        # A common normalization factor for this kernel cancels from every rank.
        kappa = (period / (2 * math.pi * width_days))**2
        self.grid = []
        for i in range(BINS):
            grid_angle = i * 360 / BINS
            cosines = (math.cos(math.radians(grid_angle - angle)) for angle in training)
            total = sum(math.exp(kappa * (cosine - 1)) for cosine in cosines)
            self.grid.append(total / len(training))

    def score(self, angle):
        location = angle * BINS / 360
        index = math.floor(location)
        fraction = location - index
        return (1 - fraction)*self.grid[index] + fraction*self.grid[(index + 1) % BINS]


def rank_fraction(value, sorted_values):
    low = bisect.bisect_left(sorted_values, value)
    high = bisect.bisect_right(sorted_values, value)
    return (low + high) / (2 * len(sorted_values))


def compare(score, groups):
    scores = {key: sorted(score(pair) for pair in pairs) for key, pairs in groups.items()}
    candidate = score(angles(CANDIDATE))
    result = {f'percentile_vs_{key}': round(100 * rank_fraction(candidate, values), 2)
              for key, values in scores.items()}
    known = scores['heldout_A1']
    ranks = [rank_fraction(value, scores['random_year']) for value in known]
    result['AUC_heldout_vs_random_year'] = round(sum(ranks) / len(known), 4)
    return result


def calculate():
    observations = sorted(read_times(HERE / 'a1_catalogue_starts.csv', 'catalogue_start_utc'))
    unmatched = read_times(HERE / 's12_unmatched_starts.csv', 'window_start_utc')
    positives = [time for time in observations if time.year == 1971]
    rng = random.Random(SEED)

    def random_times(month, days):
        start = dt.datetime(1971, month, 1, tzinfo=UTC)
        return [start + dt.timedelta(days=days * rng.random()) for _ in range(12000)]

    groups = {
        'heldout_A1': positives,
        'random_year': random_times(1, 365),
        'random_March': random_times(3, 31),
        'other_unmatched_S12_alerts': [time for time in unmatched if time != CANDIDATE],
    }
    phase_groups = {key: list(map(angles, group)) for key, group in groups.items()}
    nearest = sorted(positives, key=lambda time: abs(time - CANDIDATE))[:3]
    anomaly_degrees, latitude_degrees = angles(CANDIDATE)
    result = {
        'candidate_utc': CANDIDATE.isoformat(),
        'mean_anomaly_deg': round(anomaly_degrees, 4),
        'argument_of_latitude_deg': round(latitude_degrees, 4),
        'random_seed': SEED,
        'group_counts': {key: len(group) for key, group in groups.items()},
        'closest_1971_A1_starts': [
            {'utc': time.isoformat(), 'hours_after_marker': round((time - CANDIDATE).total_seconds()/3600, 4)}
            for time in nearest
        ],
        'models': {},
    }
    training_sets = {
        'adjacent_years': [time for time in observations if time.year in (1970, 1972)],
        'past_only': [time for time in observations if time.year < 1971],
        'all_other_years': [time for time in observations if time.year != 1971],
    }
    for key, training in training_sets.items():
        if set(training).intersection(positives):
            raise AssertionError('Overlapping training and test times')
        model = {
            'n_training': len(training), 'train_years': sorted({time.year for time in training}), 'kernels': {},
        }
        result['models'][key] = model
        train_anomaly, train_node = zip(*map(angles, training))
        widths = [1, 2, 4] if key == 'adjacent_years' else [2]
        for width in widths:
            anomaly = PhaseDensity(train_anomaly, PERIODS[0], width)
            node = PhaseDensity(train_node, PERIODS[1], width)
            model['kernels'][f'{width}_days'] = {
                'anomalistic': compare(lambda p: anomaly.score(p[0]), phase_groups),
                'nodical': compare(lambda p: node.score(p[1]), phase_groups),
                'combined': compare(lambda p: math.sqrt(anomaly.score(p[0]) * node.score(p[1])), phase_groups),
            }
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--extract-weber', type=Path, help='recreate the A1 input from the original NASA file')
    parser.add_argument('--extract-alerts', type=Path, help='recreate the unassociated-alert input from the original S12 file')
    options = parser.parse_args()
    if options.extract_weber:
        extract(options.extract_weber, HERE / 'a1_catalogue_starts.csv')
    if options.extract_alerts:
        extract_alerts(options.extract_alerts)
    if not (options.extract_weber or options.extract_alerts):
        print(json.dumps(calculate(), indent=2))
