# March 23 waveform review

The 450-second March 23 waveform resembles two catalogued A1 reference events across both stations. The shape of the signal contains more information than its amplitude in these data. We could not identify a P or S arrival independently of the templates.

| Test | Apollo 12 | Apollo 14 |
| --- | ---: | ---: |
| Three-channel correlations with Feb 22 and June 12 | 0.294, 0.283 | 0.395, 0.332 |
| After removing the strongest early 0.05-Hz band | 0.292, 0.279 | 0.370, 0.299 |
| Best correlation among the two reversed and two swapped-station templates | 0.067 | 0.070 |
| Early 120-second energy relative to channel-specific background medians, averaged over components | 0.79 | 1.43 |
| Background intervals with equal or greater early energy | 101/139 | 7/137 |
| Change in the principal motion axis from the first 120 seconds to the next | 6° | 14° |

At Apollo 12, the match persists in all three disjoint frequency ranges. At Apollo 14, the 0.45–0.70 and 0.70–1.00 Hz correlations survive while the 0.25–0.45 Hz correlations fall below 0.015. All four station/reference pairings show positive correlations in each 150-second third. These patterns weigh against a single stationary frequency or isolated spike explaining the signal.

The strongest 0.05-Hz bands contain about 25% of early band-limited energy at Apollo 12 and 15% at Apollo 14, at different frequencies (0.40–0.45 and 0.80–0.85 Hz, respectively). A follow-up after the prespecified tests excluded pairs of samples within 20 seconds of a dropout. This changed Apollo 14 correlations from 0.395 to 0.397 and from 0.332 to 0.336. All Apollo 12 components had complete coverage. One sample was missing on Apollo 14 MH1, 8.9% of its waveform window after masking its surroundings. The raw-count check found no clipping or isolated excursions above the specified opposite-step threshold. The longest constant runs, 24 seconds on Apollo 12 MH1 and 36 seconds on Apollo 14 MHZ, indicate limited information on those components during parts of the window.

Apollo 14 horizontal component MH2 shows the clearest energy increase, from 2.9 to 2.2 to 1.1 times its background median over successive two-minute intervals. The Apollo 12 instrument’s two-minute averages across all three channels remain between 0.79 and 1.07. Neither station crosses the background energy criterion for three consecutive ten-second windows at the 90th, 95th or 99th percentile. The nominal time, 12:44:50 UTC, comes from the template convention. The durations, lags and particle-motion angles describe weak, scattered motion in instrument counts. They do not establish depth, source coordinates or a phase identification. The principal axis over the first 120 seconds differs by 12–13° from the two Apollo 14 references and 25–28° from the Apollo 12 references. The search-wide chance of resembling at least one pattern among many trials remains outside this local test.

## Reproduction

`design.md` records the test choices made before examining these metrics. The candidate and both comparison events were already known to resemble A1. `results.json` lists channel scores, dropped samples, energy ratios, lags and filters. Run `python -B examine.py` from this directory with NumPy, SciPy and ObsPy. The documented run used NumPy 2.5.5, SciPy 1.18.1 and ObsPy 1.5.2.

The code in this folder is self-contained. Set `APOLLO_WAVEFORM_DIR` to the directory containing the 18 input files, or use the default at `../../scan-a/raw/`. The filenames follow `xa.{s12,s14}.00.{mh1,mh2,mhz}.1971.{053,082,163}.0.mseed`. Each day’s measurements are filtered and whitened independently using the included ObsPy decoder and nominal-grid procedure. The candidate and the two references use the same phases of the sampling grid; the spectral and temporal subdivisions keep the lag selected by the broad-band comparison. No external network request is made during the test. These three-channel results use individual reference events and an independent preprocessing variant. The frozen 1972 S12 stack has its separate scores in the prior-art review. [Original calibration and preprocessing description](https://github.com/elder-plinius/V3R1T4S/blob/main/known-knowns/apollo-moonquake-missed-vs-pds-catalog/2026-11-12-sapereaudeai-97c8f3ef/HOW_WE_FOUND_IT.md) · [PDS waveform archive](https://pds-geosciences.wustl.edu/lunar/urn-nasa-pds-apollo_pse/)
