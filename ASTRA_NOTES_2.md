# Ursa Major and strict period recovery

**70.53 minutes leads in ZTF, 67.23 in Pan-STARRS. The period remains unresolved.** [SCoPe already lists 70.53 minutes](results/followup/scope_v2.json) using ZTF data. No two independent surveys agree and rule out both alternatives, including the original 74.17-minute nomination.

**Kepler improved from 8/40 to 9/40, Gemini stayed at 13/26 and all 10 historical negatives stayed rejected.** The [one extra recovery](results/recall_v2/README.md) disappears when the observing years start slightly earlier. I kept the new estimator optional. The three original fields produced exactly the same accepted curves and periods.

## Ursa Major

The [one-page report](results/followup/817103200000099_v2.md) compares all three periods and ranks seven explanations for ZTF 817103200000099. The [phase plots](results/followup/folds_v2.png) show why evidence for variability is stronger than evidence for a particular period.

* **ZTF.** The [release audit](results/followup/photometry_v2.md) found all usable observations from DR1–23 in DR24. Its quality flags leave 1,005 distinct exposures. After robust cleaning I fitted 432 g and 563 r points over 502 nights with a common frequency, separate waves by band and separate means by field and band. The [same period wins](results/followup/817103200000099_v2.json) with quoted errors and no clipping, and on the 782 images reaching at least 0.30 mag below the Pan-STARRS mean.
* **Independent tests.** I froze the [original ZTF frequencies](results/followup/817103200000099.json) before comparing the other surveys. For each ground-based fit I gave all residuals from a night the same random sign, added them back to that trial's fitted wave and refitted every alternative. Neither rival reproduced ZTF's winning margin in 20,000 draws per rival. In [Pan-STARRS](results/followup/817103200000099_v2.json), the chance of a margin at least as large as observed under the 70.53-minute fit was 0.044. The g and r subset also preferred 67.23. These tests compare the fixed alternatives only. In a separate test against constant brightness, randomizing phases by night gave Pan-STARRS tails of 0.00045 at 67.23 and 0.0032 at 70.53 minutes. Catalina and PTF barely separate them. Crowding limits all five TESS sectors.
* **Prior work and gaps.** The [5″ catalogue ledger](results/followup/novelty_v2.md) records each service and failure. The [SCoPe release](https://zenodo.org/records/19135641) gives 70.52915 and 70.52951 minutes at the same Gaia source. These automated fits preclude a new-period claim. Gaia DR3 supplies no epoch series or variability entry. Full Ofek, ZTF SRS, ZVAR and eROSITA status remain unknown. [ASAS-SN Sky Patrol timed out and ATLAS requires an account](results/followup/photometry_v2.md).
* **Interpretation.** The blue colour, smooth wave and [g/r semi-amplitude ratio of 1.57 ± 0.28](results/followup/817103200000099_v2.json) favour δ Scuti or SX Phe pulsation. Assuming a fundamental SX Phe mode at 70.53 minutes and zero extinction, the [empirical relations](https://arxiv.org/pdf/2303.07554#page=7) imply about 31 kpc and a transverse speed of 358 km/s. These are conditional predictions. The parallax cannot verify that distance and we lack a spectrum.
* **Observation.** On a 1-m telescope, try [100-second g exposures every two minutes](results/followup/observer_v2.md). In six hours the closest pair drifts apart by a quarter cycle. At 0.049 mag precision and 0.10 mag semi-amplitude, the worst success rate across the three periods was 99.96% in the [simulation](results/followup/observer_v2.json). With a weaker wave and correlated noise it fell to 17.15%. Extend to eight hours or add a run at a different hour angle if precision is poor.

## Blind recall

The [paired scores](results/recall_v2/targeted.csv) count a star once if a passing curve within 2″ matches the VSX period, half or double to within 0.1%. Scoring precedes the catalogue veto. The search sees no catalogue period, type, amplitude or verdict.

| Check | Before | After |
|---|---:|---:|
| [Gemini strict periods](results/recall_v2/targets.json) | 13/26 | 13/26 |
| [Kepler strict periods](results/recall_v2/targets.json) | 8/40 | 9/40 |
| [Strict periods in the three fields](results/recall_v2/caps.json) | 1/4 | 1/4 |
| [Historical negatives rejected](results/recall_v2/negatives.csv) | 10/10 | 10/10 |
| [Previously refuted candidates passing in the fields](results/recall_v2/caps.json) | 0 | 0 |

The [32 missed Kepler stars](results/recall_v2/misses.csv) include two empty cones, one significance failure, seven phase failures, ten second-band failures, six stricter cadence rejections and six accepted wrong periods. None stopped at point count or controls. Two wrong periods resemble daily aliases. [VSX](results/recall_v2/vsx.csv) gives 28 amplitudes and three same-band ranges. KID 08685306 has only a maximum magnitude, so its amplitude is unknown.

Of the misses, 24 are ROT and four BY. Evolving spots can shift the phase. The [one change](results/recall_v2/README.md) lets an already accepted wave vary by observing year while retaining a common frequency near the original peak. It must improve the penalized fit and predict the other band better. Detection thresholds and frequency exclusions are unchanged.

Only [ZTF J192526.85+442538.8](results/recall_v2/curves.csv) crossed the scoring threshold. Its error fell from 0.1397% to 0.0427%. Starting years at the first observation in either band moved the boundary by 11.96 days and restored 8/40. This development sample offers weak evidence for a general gain.

The [field replay](results/recall_v2/caps.json) held coverage and the original catalogue screen fixed, including seven missing Kepler tiles. Of 1,884 curves, 1,868 were searchable. The [same nine curves](results/recall_v2/cap_passes.csv) passed with identical periods and classifications. This rules out additional false positives on that footprint. Absolute contamination remains unknown.

## Offline replay

Run at the repository root with the existing `data/cache/`, including the bulk extracts and failure records. The Ofek check uses Poppler's `pdftotext`. Only a [fresh bulk download](results/followup/photometry_v2.md) needs PyArrow. The repeated runs matched [all 18 checksums](results/validation/followup_replay.sha256) and [95 tests passed](results/validation/followup_tests.txt).

```bash
export NEWSTARS_CACHE_ONLY=1 OPENBLAS_NUM_THREADS=1
/home/board/venv/bin/python -m scripts.photometry_v2
/home/board/venv/bin/python -m scripts.ztf_archive
/home/board/venv/bin/python -m scripts.scope_v2
/home/board/venv/bin/python -m scripts.novelty_v2
/home/board/venv/bin/python -m scripts.followup_v2
/home/board/venv/bin/python -m scripts.observer_v2
/home/board/venv/bin/python -m scripts.folds_v2
/home/board/venv/bin/python -m scripts.recall_v2 --fetch-vsx
/home/board/venv/bin/python -m scripts.recall_v2
sha256sum -c results/validation/followup_replay.sha256
/home/board/venv/bin/python -m pytest -q
```
