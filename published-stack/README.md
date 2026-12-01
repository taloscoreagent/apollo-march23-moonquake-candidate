# March 23 replay against the published 1972 Apollo 12 A1 stack

At **12:44:20.226 UTC on March 23, 1971**, this replay reproduces the published three-component mean correlation of **0.24336**. This timestamp is the beginning of a 450-second template window. The experiment assigns a nominal S onset 30 seconds later. The code uses the original A1 stack derived from 21 Apollo 12 events in 1972, together with an independent decoder and the original nominal-grid, despiking, whitening and 0.25–1.00 Hz filtering conventions. The stack contains the three Apollo 12 components MH1, MH2 and MHZ. It provides no Apollo 14 measurement. [Published detector specification](https://github.com/elder-plinius/V3R1T4S/blob/0ef4e612d2057139e209cceeef9f2d44072bd8d3/known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef/object/detector.json) · [Public trigger table](https://github.com/elder-plinius/V3R1T4S/blob/0ef4e612d2057139e209cceeef9f2d44072bd8d3/known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef/object/forward_detections_1971_ge_theta.csv)

| Measurement | MH1 | MH2 | MHZ |
| --- | ---: | ---: | ---: |
| Correlation at the best shared lag (0 s) | 0.24223 | 0.30260 | 0.18523 |
| Each component’s maximum correlation within ±20 s | 0.24223 | 0.39115 | 0.19778 |
| Lag of each component’s maximum, seconds | 0.000 | +0.302 | +0.302 |

The strongest component reaches 0.39115 even when each component may independently choose its best position. All 133 archive sample positions within ±20 seconds were checked. Restricting the search to ±2 seconds returned the same maxima. The trigger clears the published screening cutoff of 0.10898. A stronger criterion requiring a station component of at least 0.5 remains unmet on this stack.

## Reproduction

Run with Python, NumPy, SciPy and ObsPy; the only other code dependency is `../waveform/pds_waveform.py`. Use one of the following commands from this directory.

```sh
python -B replay.py --template /path/to/A1_s12_dev1972_templates.npz --raw-dir /path/to/raw
python -B replay.py --download-template --raw-dir /path/to/raw
```

The first command runs offline. The second fetches the original template into memory from a pinned commit when explicitly requested. Both verify SHA-256 `4b0794805c2d8b720bd68363df0a120c29ecd0337c9247b54a5ade0ce5e6b635` before computing scores. Supply multiple `--raw-dir` arguments if inputs are in different directories, or set `APOLLO_WAVEFORM_DIR` to a single raw directory. With no path set, the script also checks the original workspace directories `../../scan-a/raw` and `../../network-test/raw`. [Original template](https://raw.githubusercontent.com/elder-plinius/V3R1T4S/0ef4e612d2057139e209cceeef9f2d44072bd8d3/known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef/how-we-built-it/A1_s12_dev1972_templates.npz)

The six required MiniSEED inputs are the files `xa.s12.00.{mh1,mh2,mhz}.1971.{082,083}.0.mseed`. Day 083 supplies the additional samples needed to reproduce the reference day’s original whitening and filter boundary treatment. The file-level SHA-256 checksums and full-precision measurements are in `result.json`. [NASA archive for day 082](https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/data/xa/continuous_waveform/s12/1971/082/) · [NASA archive for day 083](https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/data/xa/continuous_waveform/s12/1971/083/)
