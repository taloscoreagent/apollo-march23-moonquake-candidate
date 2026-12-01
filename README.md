# A two-station follow-up of the March 23, 1971 Apollo moonquake candidate

**Research note · December 1, 2026**

Apollo 12 and Apollo 14 both recorded a weak vibration resembling earthquakes from A1, a region deep in the Moon that produces repeat moonquakes. The two recordings match A1's expected relative timing to about one sample. The waveform match at both stations falls below the project's confirmation threshold, and neither recording yielded an independently identifiable seismic arrival. We classify March 23 as an **unconfirmed two-station candidate**.

The starting lead was public. SapereAudeAI listed **1971-03-23 12:44:20.226 UTC** in a 1971 Apollo 12 trigger table. We use that timestamp throughout as the start of a template window. The time and place where the vibration originated remain unknown. This note contributes an Apollo 14 measurement, a new reference built from five known A1 quakes, and tests of alternative explanations. [Original Apollo 12 study](https://github.com/elder-plinius/V3R1T4S/pull/1076) · [Original trigger row](https://github.com/elder-plinius/V3R1T4S/blob/0ef4e612d2057139e209cceeef9f2d44072bd8d3/known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef/object/forward_detections_1971_ge_theta.csv#L91) · [Project criteria](https://github.com/elder-plinius/V3R1T4S/blob/main/known-unknowns/earth-and-sky/apollo-moonquake-missed-vs-pds-catalog.md)

## What the two stations recorded

We combined recordings of five known A1 quakes to form a reference, or *stack*. The training set excludes March 23. We compared the candidate to the stack independently at each station using all three axes of ground motion. Normalized correlation ranges from −1 to 1. A perfect waveform match scores 1.

| March 23 measurement | Apollo 12 | Apollo 14 |
| --- | ---: | ---: |
| Horizontal channel MH1 | 0.277 | 0.317 |
| Horizontal channel MH2 | 0.424 | 0.396 |
| Vertical channel MHZ | 0.394 | 0.290 |
| Three-channel mean | **0.365** | **0.334** |

Each station uses the lag that maximizes its three-channel mean. The project asks for a correlation of at least **0.50 at both stations**. After correcting for the recorded station clocks, the difference between the stations’ timing was **0.151 seconds** from the median of six well-matched known A1 quakes, within the project's two-second tolerance. As a separate check, we reproduced the original 1972-trained Apollo 12 stack score of 0.24336. Even allowing every component of that published stack to choose its own lag within ±20 seconds, its high was 0.39115. [Five-event stack and timing](stack/README.md) · [Published detector replay](published-stack/README.md)

![Correlation at each station and two-station score compared with controls](evidence.png)

## Why the candidate is worth a second look

- **The coincidence stood out over the selected dates.** We searched 18 days selected in earlier work, totaling 296.59 hours when both stations had usable data outside known events. March 23 had the highest two-station score, **0.334**. Shifting one station far out of alignment while preserving exposure produced a highest score of **0.150** across 512 repeat searches. Reversing the templates produced a high of **0.110**. These controls measure particular ways that unrelated signals can coincide. The dates and candidate were already known, so these figures cannot give the probability that the candidate is a quake. [Methods fixed before the stack test](stack/METHODS-FROZEN.md) · [Shift results](stack/results/hour_slides.json)
- **A second timing control gave a similar result.** We repeated the search with 512 constant clock-time shifts of more than an hour, leaving station-specific gaps in place. The largest score was 0.147. This version had 223–234 hours of usable overlap per shift, compared with 296.59 hours at the actual alignment. [Constant-shift results](stack/results/constant_utc_slides.json)
- **Some confirmed quakes look just as weak.** Only two of eight catalogued A1 quakes left out of training cleared 0.50 at both stations. Three of the eight scored below March 23. The May 14 control scored 0.332. Eight controls give limited information about the detector's overall sensitivity. [All eight controls](stack/results/heldout.json)
- **The resemblance extends across the recording.** In a separate 450-second analysis, the match survived removing the strongest narrow frequency band and remained positive across all three 150-second segments at both stations. Apollo 14 showed a rise and decay in energy. Apollo 12 stayed near its usual background. We could not identify a P or S arrival independently of the templates. [Waveform review](waveform/README.md)

## Other possible explanations

The main Weber catalogue and the other published lists examined contained no overlapping event within five minutes of the marker. The nearest Weber entry starts at 14:52 UTC. The nearest listed Apollo 14 short-period event starts at 13:09 UTC. We found no recorded instrument step, spike or calibration in the screened interval. Both sites were in darkness, with the Sun about 26° and 32° below their local horizons. These checks weaken particular glitch and surface-heating explanations. They cannot exclude an unlisted disturbance. [Catalogue and instrument audit](context/catalogue-checks.json) · [NASA event catalogue](https://pds-geosciences.wustl.edu/missions/apollo/seismic_event_catalog.htm) · [Short-period event list](https://zenodo.org/records/8373651) · [Instrument artifact list](https://doi.org/10.5281/zenodo.15715187)

March 23 also falls at a typical phase of the Moon's monthly cycle for known A1 quakes. A model fit to 1970 and 1972 placed the candidate at the 57th percentile among 67 known A1 quakes in 1971. This establishes timing compatibility only. In a separate comparison, 69 catalogue events from 43 other numbered deep sources scored at most 0.178 against two A1 reference quakes. The candidate scored 0.336 where data were available. Gaps reduced coverage of its wider 13-minute comparison interval to 58.6%, below the preset 90% requirement, so it was excluded from the formal comparison. The five-minute candidate waveform itself was nearly complete. [Tidal timing](context/README.md) · [Source comparison and coverage](source-test/README.md)

The open scientific question is whether A1 generated the vibration. An independent analyst could test the same timestamp against a reference built from different years, with the detector fixed before examining March 23 and its performance calibrated on known events. Independent arrival picks or additional contemporaneous measurements would provide a different kind of evidence. The present measurements support publishing the lead and its limitations.

## Reproduction

The compact test runs offline with Python and NumPy. From the extracted release directory run the following command. It rebuilds the five-event stack from the supplied waveform windows and checks all six March 23 correlations.

```sh
python stack/replay.py
```

For the full search, use Python 3.12 and the package versions in `requirements.txt`. The fetch step verifies all 160 NASA waveform and clock files plus the catalogue against their recorded SHA-256 digests. The original files total approximately 90 MB.

```sh
python -m pip install -r requirements.txt
python stack/fetch.py
python stack/build.py
python stack/hour_slides.py
python stack/constant_utc_slides.py
python stack/replay.py
python source-test/compare_sources.py
APOLLO_WAVEFORM_DIR="$PWD/stack/raw" python waveform/examine.py
python context/tidal.py
python published-stack/replay.py --download-template --raw-dir stack/raw
```

The waveform, tidal and published-stack commands print their results. Exact values and the full input inventory are included in the release. Matplotlib is only needed to redraw the figure with `python plot_evidence.py`. [Source-file manifest](stack/results/manifest.json) · [NASA waveform archive](https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/) · [Archive description](https://doi.org/10.3847/PSJ/ac87af)

## Credit and scope

SapereAudeAI published the original trigger and calibrated Apollo 12 detector in V3R1T4S. The small table of prior alert times in this release is an attributed subset of that detector's output, used under CC BY 4.0. NASA's Planetary Data System supplies the Apollo recordings and the Weber catalogue, which builds on the work of Nakamura, Bulow and collaborators. These follow-up analyses and this note were prepared with Codex agents. Independent review by a lunar seismologist remains open. [Original detector](https://github.com/elder-plinius/V3R1T4S/pull/1076) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Earlier A1 catalogue expansion](https://doi.org/10.1029/2005JE002414)
