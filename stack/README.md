# Five-event A1 stack test for March 23, 1971

**The March 23 window matches the known A1 interstation timing but misses the normalized cross-correlation cutoff of 0.50 at both stations.** Apollo 12’s strongest component scored 0.4245 and Apollo 14’s scored 0.3962. Averaging all three measured components gave 0.3654 and 0.3344. Neither threshold interpretation qualifies the event. The weaker-station mean, 0.3344, nevertheless ranked first among catalogue-vetoed coincidences in the 18 search days.

| Station | MH1 NCC | MH2 NCC | MHZ NCC | Mean | ATT-corrected window start, UTC |
| --- | ---: | ---: | ---: | ---: | --- |
| Apollo 12 | 0.27738 | 0.42448 | 0.39427 | 0.36538 | 1971-03-23 12:44:18.255 |
| Apollo 14 | 0.31687 | 0.39622 | 0.29023 | 0.33444 | 1971-03-23 12:44:19.133 |

Each station independently optimized its three-component mean over ±10 seconds. The quoted component coefficients use that station’s common selected lag. Correcting the interstation offset for the template reference and comparing it with the held-out median gives **+0.151 seconds** (one waveform sample). The absolute 0.878-second difference between the two listed window starts includes the reference’s 0.727-second offset; these windows are matched-filter markers, not physical origin-time estimates.

## Independent controls

The five equally weighted training events are catalogued A1 repeats on February 22, March 21, April 20 at 07:23, May 17 and June 12. The four additional training events had six-component mean correlations of 0.714 to 0.864 with the February anchor; all were accepted by the frozen coverage rule. We applied a single corrected-time shift across all six components of each event so that the stack preserves relative station timing.

Eight other known A1 events were excluded from the training stack. Their weaker-station means ranged from 0.067 to 0.827. **Two of eight passed 0.50** by either the station-mean or best-component interpretation. Five known events scored above the March 23 candidate and three below. The May 14 20:56 catalogue control scored 0.332, close to the candidate’s 0.334. Six known controls exceeded the 0.30 level chosen for estimating differential timing; their median residual was zero. The 0.50 criterion’s limited sensitivity to these known events leaves the nature of the candidate open.

| Held-out PDS event, UTC | Weaker-station mean NCC |
| --- | ---: |
| 1971-03-22 17:33 | 0.4772 |
| 1971-03-23 21:14 | 0.7877 |
| 1971-04-18 07:09 | 0.0668 |
| 1971-04-20 06:39 | 0.4071 |
| 1971-05-14 20:56 | 0.3316 |
| 1971-05-15 08:18 | 0.2521 |
| 1971-06-09 10:17 | 0.8267 |
| 1971-06-11 02:50 | 0.4223 |

The forward and reversed-template scans each covered 296.592 hours after masking historical PDS catalogue intervals and waveform/timing gaps. The largest eligible two-station coincidence with the reversed stack was 0.11033. The 512 frozen equal-exposure station shifts produced a global maximum of 0.13744, a median of 0.11473 and a 99th percentile of 0.13297. None reached the March 23 value. These tests assess coincident noise under specific timing and reversal controls; synchronous artifacts and selection from earlier searches remain relevant.

A supplemental check addresses the upstream challenge’s minimum one-hour time shift. We repeated 512 equal-exposure controls with a random circular shift of at least 61 minutes’ worth of eligible samples in both directions on each day. Dropping ineligible samples can only increase their separation on the UTC grid. The smallest shift between common-grid anchors was bounded below by 3,660.83 seconds. Allowing for the lag-maximizing S14 window (up to 13 samples, 1.963 seconds) and the 0.727-second reference offset leaves a conservative physical window-start separation of at least 3,658.14 seconds, still greater than one hour in either direction. The shift is circular on each joint eligible timeline; elapsed UTC displacement varies over gaps. The observed maximum was reproduced to better than 0.00002 on the same 296.592 hours. The largest full-search control score was **0.14984**, again below March 23. All draws and exposures are in `results/hour_slides.json`. This control supplements the frozen 15-minute-minimum slides.

A second supplemental control applies literal **constant elapsed-UTC shifts** to the S14 scores on full 86,400-second grids. Each realization uses one fixed shift on all 18 dates, with circular wrap at the day boundary. The original five-minute waveforms never wrap; station gaps, catalogue vetoes and the end-of-day padding remain attached to the individual station. Among 512 distinct shifts, the most conservative physical start-to-start separation was at least 3726.52 seconds. The control search maxima reached **0.14711** versus 0.33444 at the actual alignment. None of the 512 reached the candidate. Shifting each station's real gaps and vetoes reduced paired exposure to **222.84–234.07 hours** (median 228.71), versus 296.59 hours at the observed alignment. These maxima are a descriptive check with unequal opportunities; the exact-equal-exposure results above provide the complementary comparison. The constant shifts, per-day counts and every maximum are in `results/constant_utc_slides.json`.

The dated target and earlier single-event results were known when this follow-up was designed. The local methods file was frozen before stacking or scoring this candidate. Its SHA-256 is `a70fc67bae1e5b6e4a84cf4a26f4f56b8125ddbdaeea62365843d772641f8c77`. The threshold sensitivity, exact template membership, timing calibration and fixed window are reported so that this selection can be evaluated. The data do not establish that A1 is the only possible source.

## Files and reproduction

- `METHODS-FROZEN.md` gives all training, hold-out, alignment, scoring and control settings. No amplitude or timing gate changed after scoring.
- `results/march23.json`, `training.json` and `heldout.json` inside the results directory hold the unrounded target, individual training records and all positive controls. The network and reversal peak tables give station coefficients and corrected UTC times. `results/controls.json` gives every random shift, exposure and maximum.
- `results/stack_march23_replay.npz` holds five normalized training windows per component, the resulting stack and the independently selected March 23 windows. `replay.py` recomputes the stack and the six fixed-lag NCCs from those arrays using NumPy. This compact replay tests the waveform calculations. Full clock correction, window selection, data masks and background scans require the 160 original MiniSEED streams.
- `results/manifest.json` lists public source URLs, sizes and SHA-256 values for every stream and for the catalogue. The separate directory can run without other repository files after downloading the inputs. In the original workspace the scripts can reuse the existing raw mirror. The full run used NumPy, SciPy and ObsPy. The source data total about 90.4 MB, and temporary corrected waveforms require around 280 MB of additional scratch space.

For the compact replay, run `python replay.py` in this directory. For a full independent reconstruction, install NumPy, SciPy and ObsPy in a Python environment and run the following commands from this directory.

```sh
python fetch.py
python build.py
python hour_slides.py
python constant_utc_slides.py
python replay.py
```

[NASA PDS waveform archive](https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/data/xa/continuous_waveform/) · [NASA event catalogue](https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_seismic_event_catalog/data/levent.1008weber.csv) · [Description of the Apollo archive and its timing](https://doi.org/10.3847/PSJ/ac87af) · [Public prior S12 trigger table](https://github.com/elder-plinius/V3R1T4S/blob/main/known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef/object/forward_detections_1971_ge_theta.csv)
