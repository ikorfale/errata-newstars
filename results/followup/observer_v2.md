# One night on a 1-m telescope

**Aim for six to eight uninterrupted hours in g.** At 149.8367535°, +60.0697774°, obtain 100-second integrations every 120 seconds. Use several stable comparison stars and save exposure midpoints on a documented time scale. Convert to a common light-travel-time reference before comparing phases. Check the scatter and time correlations of similar-brightness comparison stars during the run.

In six hours the closest pair of trial frequencies separates by about **0.25 cycle**. Even though their spacing is smaller than the inverse run length, a precisely measured wave can discriminate among these three fixed alternatives. Fit an offset, linear drift, sine and cosine at each exact [trial period](817103200000099_v2.json). Inspect residuals, gaps and alternating minima. A win for 70.53 minutes would agree with ZTF if the new data also exclude both rivals. A different winner would need the same independent check.

| Continuous coverage | Visits | Good conditions | Weaker wave and correlated noise |
|---|---:|---:|---:|
| 4 h | 120 | 80.26% | 0.01% |
| 6 h | 180 | 99.96% | 17.15% |
| 8 h | 240 | 100% | 81.45% |

Each percentage is the **lowest** success fraction over the three possible true periods in [10,000 simulations per period and scenario](observer_v2.json). Success means identifying the correct trial and beating each rival by Δχ² ≥ 9 after refitting. That margin is a planning criterion for competing models, with no direct conversion to a Gaussian significance. At six hours under good conditions, even a margin of 25 succeeds in at least 99.4% of trials.

The [calculation](../../scripts/observer_v2.py) assumes random phase, finite integration, uninterrupted sampling and a stable sinusoid. A flat AB spectrum at g = 20.48, 25% total throughput from 400 to 550 nm, 1.5″ Gaussian seeing and a 1.2″ aperture radius give about 1,831 target electrons per exposure. A sky of 21.5 mag/arcsec² adds 3,894 electrons. With 0.4″ pixels, 5-electron read noise and a 0.01 mag independent floor, the estimated error is 0.049 mag. The good case uses a 0.10 mag semi-amplitude. The harder case uses 0.08 mag amplitude, 0.08 mag independent noise and 0.03 mag correlated noise with a 12-minute decay time.

The simulations assume known noise covariance. Real weather, comparison-star errors, a changing waveform or untested periods can lower success. If precision is poor or the fits are close, add a second run at a different hour angle or longitude. Observations taken at the same local time on consecutive nights largely repeat the daily ambiguity.
