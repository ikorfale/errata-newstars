# ZTF field audit and differential search

The new screen rejected **all 10 historical false candidates** in every available band. It retained all 19 strict period recoveries in the larger targeted samples and added two. **Strict recovery inside the three original caps stayed at 1/4.** Two other objects merit follow-up. Neither has a secure period and established catalogue novelty.

## Before and after

A star counts once if a photometrically accepted curve within 2″ has `min(abs(Pfit/(h × Pvsx) − 1)) ≤ 0.001` for h in {½, 1, 2}. The search sees no VSX period, name or verdict. Scoring precedes the catalogue veto so that a known star can serve as a positive control. In the legacy cap reports I used the saved period and required the star to reach the g/r stage. In these caps the two legacy misses that failed earlier stopped at the alias cut.

| Original cap | Input curves | Searched after correction | VSX periods before → after | VSX stars passing photometry after | Previously refuted candidates before → after | Other candidates after |
|---|---:|---:|---:|---:|---:|---:|
| [100°, +20°, 3′](results/differential_100_+20_3am/stages.json) | 625 | 622 | 0/1 → 0/1 | 1/1 | 4 → 0 | 1 |
| [150°, +60°, 10′](results/differential_150_+60_10am/stages.json) | 904 | 899 | No periodic VSX entry | — | 0 → 0 | 1 |
| [291°, +45°, 2.14286′](results/differential_291_+45_2.14286am/stages.json) | 355 | 347 | 1/3 → 1/3 | 1/3 | 2 → 0 | 0 |
| Total | 1,884 | 1,868 | 1/4 → 1/4 | 2/4 | 6 → 0 | 2 |

The [paired results](results/validation/summary.json) use the same cached coverage as the archived fields. IRSA supplied 52/52, 81/81 and 20/27 tiles respectively. The old Ursa Major cache uses 2′ tiles. The seven holes in Kepler remain. The latest archived screens had six final candidates. [The ten historical negatives](results/validation/negatives.csv) also include objects from earlier versions. None of the ten had **any** photometric pass within 1.5″. The first failures were six below significance, two unstable across time, one ordinary among controls and one without second-band replication. These are regression tests on known failures. The two new provisional cases leave the actual false-positive count among new candidates unknown.

## Why the old screen lost stars and passed artifacts

The original files for [Gemini](results/field_100.00000_+20.00000_3am/stages.json), [Ursa Major](results/field_150.00000_+60.00000_10am/stages.json) and [Kepler](results/field_291.00000_+45.00000_2.14286am/stages.json) show the following numbers of curve rows remaining.

| Field | FAP | Alias cut | Shared periods | g/r agreement | Matched | Uncatalogued | Isolated | No strong daily twin |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 49 | 49 | 44 | 44 | 40 | 35 | 13 | 4 |
| 150 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 0 |
| 291 | 28 | 24 | 22 | 22 | 22 | 19 | 14 | 2 |

* The g/r stage rejected zero rows. The second band first had to win its own blind search, so missing replication could look like a single-band detection. For Gemini OIDs ending 21446 and 30690, the old r semi-amplitudes were 8.96 and 30.38 mmag. At that phase g gave −3.84 ± 2.75 and +4.42 ± 7.75 mmag. The known J099.9957+19.9982 control had a g/r ratio of 1.32.
* Low formal false-alarm probability (FAP) does not account for correlated field errors. At the two Kepler candidate periods, 5/17 and 5/14 comparable stars reached the claimed amplitudes. Refit at the original frequencies, the two amplitudes fell from 5.18 and 4.82 to 2.26 and 2.64 mmag after preprocessing. The two earlier 0.199675 d artifacts still have nominal FAP below 10⁻¹⁰ there. Their new leading peaks fail phase stability.
* A few extreme measurements can dominate the fit. Ursa Major OID 817103200017258 lost five of 188 measurements. At 0.1149838 d the semi-amplitude fell from 772 to 75 mmag and FAP reached 1. These comparisons include calibration, clipping and weight changes together.

### Larger targeted samples

The archived [26-star](results/recall_100_+20_20am_n26_s1/recall.csv) and [40-star](results/recall_291_+45_40am_n40_s1/recall.csv) samples used 1% tolerance. I [replayed their exact targets](results/recall_audit/stages.json) and scored any qualifying curve at 0.1%. These are 2″ cones without a reference ensemble. The [paired rerun](results/validation/targeted.csv) uses robust cleaning, blind fitting and sparse-control replication, with no exposure correction. It measures a different selection from the full caps.

| Sample | Archived 1% | With curves | Legacy significant | Legacy non-alias | Legacy 0.1% | New photometric passes | New 0.1% |
|---|---:|---:|---:|---:|---:|---:|---:|
| 100°, +20° | 14/26 | 24 | 17 | 17 | 12/26 | 15 | 13/26 |
| 291°, +45° | 12/40 | 38 | 26 | 25 | 7/40 | 14 | 8/40 |

At 0.1%, the original search lost two stars per sample to missing curves and 7 and 12 to significance. One further Kepler star failed alias rejection. Among the remaining 5 and 18 wrong periods, 1 and 13 had strong daily twins. A blanket twin veto would also lose 3 of 19 correct periods. Keeping well-supported flagged peaks gained Gaia DR3 3372036930705618560 (0.9521891 d against 0.95219 d) and ZTF J192307.55+452248.4 (0.2452478 d, half of 0.4905171 d). No previous strict hit was lost.

## What changed

[Exposure calibration](newstars/ensemble.py) estimates the zero point separately for each field, CCD, quadrant, filter and exposure. Reference curves have median quoted error and unscaled median absolute deviation at most 0.05 mag. Each reference gets one vote, the median residual about its own typical magnitude. The target is excluded. Exposures with fewer than five other references are omitted. Discard brightenings beyond three times the larger of the scaled MAD and median error, retain faint eclipses, and floor uncertainties at the curve's median error. Require 80 usable measurements spanning at least a day.

The [new field screen](newstars/screen.py) applies the following rules without adding any forbidden frequency windows.

1. Scan 0.01–20 cycles/day by weighted Lomb–Scargle, using three grid samples per resolution element and reranking the leading five peaks with exact local fits. Retain the existing eclipse doubling heuristic. Require Baluev FAP below 10⁻¹⁰ and amplitude S/N ≥ 6. Test semi-amplitudes at the original sinusoidal frequency even when the reported period doubles.
2. Compare to other sources more than 2″ away on the same detector and filter, within 0.5 mag and with 0.8–1.25 times the point count. At eight or more controls, require at most 10% with equal or larger amplitude and at least twice the control median. This tests the actual frequency and brightness regime, avoiding a field-wide veto of an astrophysical signal near a common line.
3. Split chronologically and transfer phase in both directions. Require both signed S/N values ≥ 3. Fit a signed amplitude in the other band within 1.5″, even if its blind periodogram was insignificant. Require S/N ≥ 4 (5 with sparse controls) and at least one quarter of the primary amplitude. Without a usable second band require power ≥ 0.25, FAP below 10⁻²⁰ and both half-series S/N values ≥ 5.
4. A legacy cadence flag or strong daily twin requires half-series S/N ≥ 5, second-band S/N ≥ 6 and within-block S/N ≥ 6. For the last test remove weighted means from both template and magnitudes in blocks of max(10 days, 5 periods). This reduces the effect of slow drifts sampled at similar times each night. If a significant flagged peak fails, test the leading legacy non-alias alternative once under the same rules.
5. Check every pass against known catalogues and Gaia blends. A failed catalogue request cannot establish novelty. Each output directory has all primary decisions in `screen.csv`, all passes with classifications in `candidates.csv`, and star-level VSX results in `recall.csv`. Of 77 significant curves across the old fields, nine passed. Seven rows correspond to three known variables. In Kepler, controls alone rejected 32 of 51 significant curves.

### What calibration contributed

I [compared identical epochs](results/validation/scatter.json) before and after the zero-point correction alone. In Gemini, Ursa Major and Kepler the median corrected-to-original scaled MAD ratios were 0.982, 0.991 and 0.990. The effect was larger among curves with median quoted error ≤ 0.02 mag. Their ratios were 0.881, 0.777 and 0.880, with lower scatter in 274 of 296 curves.

[Frozen-frequency measurements](results/validation/preprocessing.csv) separate common offsets from outlier leverage. All entries below are semi-amplitudes in mmag. The robust step combines bright-point clipping and the uncertainty floor.

| Curve | Raw | Offset only | Robust only | Both |
|---|---:|---:|---:|---:|
| Kepler artifact 766203200022795 | 5.18 | 2.29 | 5.05 | 2.26 |
| Kepler artifact 766203200022402 | 4.82 | 2.91 | 4.55 | 2.64 |
| Ursa Major outlier 817103200017258 | 771.88 | 763.80 | 74.74 | 74.54 |
| Known Kepler binary 766203200023244 | 144.12 | 143.28 | 144.27 | 143.44 |

The correction suppresses the shared Kepler signal while preserving the large binary modulation. The robust step accounts for most of the change in the outlier case. Neither step alone resolves weak cross-band evidence.

## Recovery limits in the old caps

The Kepler eclipsing binary ZTF J192408.04+445929.6 passed in all three curves near 0.359477 d (VSX 0.359478 d). The Gemini J099.9957+19.9982 control passed with r amplitude 17.19 mmag and locked g amplitude 23.41 mmag (S/N 16.23). V0441 Gem passed in its only usable band. The legacy and new estimates of 18.07583 and 18.07654 d both miss 17.9 d by almost 1%.

KIC 8816790 and KIC J192410.81+445934.9 formerly peaked near 0.33254 and 0.33250 d and stopped at alias rejection. Their main curves now fail time stability or the stronger cadence checks. As a [diagnostic after scoring](results/validation/reference_windows.csv), I searched the allowed VSX windows directly. Even the best full-search FAP within those windows was 0.000125 and 0.00380 respectively, and 0.195 for V0441 Gem. None meets the blind cutoff.

[Injected signals](results/validation/injections.csv) used the actual missed-star cadences and residuals, four starting phases per amplitude, with g amplitude 1.2 times r. Injection was after leave-one-out calibration and before robust cleaning. The period search remained blind.

| Source | No injection | 2 mmag | 10 mmag | 40 mmag | 100 mmag |
|---|---:|---:|---:|---:|---:|
| KIC 8816790 | 0/1 | 0/4 | 4/4 | 4/4 | 4/4 |
| KIC J192410.81+445934.9 | 0/1 | 0/4 | 0/4 | 0/4 | 4/4 |

The trials measure sensitivity to coherent sinusoids at two periods. They cannot show that an undetected real light curve has that shape or amplitude.

## Independent checks on the two candidates

The [verdict log](results/verdicts.json) retains all ten historical decisions. Both new positions have a Gaia target, no bright Gaia neighbour under the 5″ rule, and no 3″ match in the queried VSX, Gaia variability, Chen or ATLAS tables. That list is incomplete. The checks do not establish that the stars are uncatalogued elsewhere.

For each candidate I compared the screen frequency and its ±1 and ±2 solar and sidereal daily alternatives, including frequencies above the screen ceiling. A local joint ZTF score adds the number of observations times the fitted LS power per curve, with separate amplitudes and phases. The original nomination and the three highest ZTF fits were then frozen for independent tests. Some trials are nearly duplicates.

* Both [Gaia DR3](https://gea.esac.esa.int/archive/documentation/GDR3/Data_analysis/chap_cu7var/sec_cu7var_intro/ssec_cu7var_dataproducts.html) sources have `phot_variable_flag=NOT_AVAILABLE` and `has_epoch_photometry=false`. This leaves the variability question open.
* I used the [Pan-STARRS DR2 API](https://ps1images.stsci.edu/ps1_dr2_api.html) to get individual PSF detections from the nearest mean source. The [fit](scripts/followup.py) uses flag and position cuts, PSF quality ≥ 0.85, flux S/N ≥ 5, a 0.01 mag error floor in quadrature and heliocentric times. Fit a common sine and cosine with separate filter offsets. Compare the improvement in weighted χ² against 20,000 draws that shift each night's phases independently while preserving within-night timing, filters and errors. The reported tails are per trial, conditional on the ZTF frequencies. No independent period search was performed in Pan-STARRS.
* I extracted [MAST TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html) 7×7 pixel images from two successive 200 s sectors per candidate. The [aperture check](scripts/tess_check.py) uses quality-zero data and pixels within 1.1 pixels of the WCS position. Subtract the outer-pixel median variation and project three outer-pixel principal components and 3-day block means out of both flux and template. Compare fitted amplitude with 36 nearby frequencies spaced by the inverse time span. These counts describe local background, without assuming independent bins. The detrending excludes the 13.35 d Gemini alternative. Flux dilution and crowding limit interpretation.

[Compare the independent Pan-STARRS phase plots](results/followup/ps1_folds.png) for the two strongest Ursa Major alternatives and the nominal and lowest-tail Gemini trials.

### Ursa Major · 817103200000099

[Two-band fold](results/followup/817103200000099.png) · [ZTF, Gaia and Pan-STARRS](results/followup/817103200000099.json) · [TESS](results/followup/817103200000099_tess.json)

At (149.8367535°, +60.0697774°), G = 20.36, the original 74.17 min nomination has a stronger daily alternative just above 20 cycles/day. ZTF favors **70.53 min**. Its g and r semi-amplitudes are 116.5 ± 12.7 and 74.2 ± 11.3 mmag, above all 35 and 99 controls respectively. The signed r S/N is 6.45. Pan-STARRS has 59 usable detections of 61 over 23 nights at 0.11″ separation.

| Period | ZTF joint score | Pan-STARRS semi-amplitude (mmag) | Night randomization tail | TESS nearby bins ≥ fitted amplitude |
|---|---:|---:|---:|---:|
| 74.17 min | 91.61 | 69.1 ± 20.6 | 0.0523 | 7/36 |
| 70.53 min | 156.87 | 86.6 ± 19.2 | 0.00325 | 19/36 |
| 67.23 min | 84.06 | 94.5 ± 18.0 | 0.00045 | 16/36 |

The 74.17 min row uses the original nomination for the independent fit and the locally refined peak for the ZTF score. Its nearly identical refined trial gives a tail of 0.0511. Dropping each Pan-STARRS night in turn leaves 70.8–96.3 mmag at 70.53 min. Even multiplying the two smallest tails by four gives 0.0130 and 0.0018. Pan-STARRS supports short-period variability but favors **67.23 min**. TESS sectors 74–75 do not resolve the aliases. **Candidate with an uncertain period.**

### Gemini · 564212100019929

[Two-band fold](results/followup/564212100019929.png) · [ZTF, Gaia and Pan-STARRS](results/followup/564212100019929.json) · [TESS](results/followup/564212100019929_tess.json)

At (99.9549271°, +20.0201993°), G = 17.49, the 0.99847 d peak failed phase stability. The 0.92794658 d alternative has r semi-amplitude 18.71 mmag and locked g amplitude +25.07 mmag (S/N 4.72). A second ZTF field gives locked S/N 4.52. Annual fits reveal a sign reversal in both bands, with −35.1 ± 5.5 mmag in r and −35.7 ± 13.8 mmag in g in season 4. A two-half test can miss such changes.

Pan-STARRS at 0.04″ separation gives 7.1 ± 7.4 mmag over 55 of 65 detections on 24 nights, with a night tail of 0.881. The smallest tail among the four trials was 0.276. In TESS sectors 71–72, 7/36 nearby frequencies reached the fitted amplitude. **Periodicity unconfirmed.** An evolving signal could evade a fixed-period comparison across surveys.

## Fresh sky and independent coverage checks

I chose **Taurus at (75°, +30°)** near the Galactic plane (b = −7.60°), with ecliptic latitude +7.24°. This samples a moderately populated field away from Kepler and the TESS continuous viewing zones. The pilot demonstrated both a substantial population of faint stars and repeat ZTF coverage, up to 428 g and 684 r measurements per curve. [The request inventory](results/validation/pilot_coverage.csv) separates failed requests from empty results. All new IRSA cones were 0.75′ in radius. Public survey requests were sequential GETs with local caching.

* The [Taurus](results/differential_75_+30_0.75am/stages.json) center yielded 12,739 measurements, 12,737 clean, 64 OIDs and 36 curves with at least 80 points. The central tile alone had just three quiet g references. All 26 r curves could be screened, with zero significant detections. As a [sensitivity check without offsets](results/validation/pilot_without_ensemble.csv), the same sparse-control rules used for targeted stars tested all 36 curves. The two significant peaks were on the same source near 1 and 0.5 d. Both failed time stability. The northern and eastern extensions timed out. A Gaia-guided attempt to add brighter references to the northeast also timed out. The field report records the center and final northeast request. Only the central cone has ZTF coverage, so this small r-band search gives a weak constraint on variable-star abundance.
* The separate [310°, +28° pilot](results/differential_310_+28_0.75am/stages.json) was also near the plane (b = −8.30°). Its 3,377 points covered 84 OIDs, but the maximum per curve was 62 in g and 68 in r. No curve reached 80. This field provides no constraint on the number of variables.
* I also [screened the unused rim](results/gemini_edge/stages.json) of the Gemini tiles at distances greater than 3′ and at most 3.24′. The original interior supplied comparison stars. The 123 additional curves share no OIDs with the original search and the nearest is 6.13″ from a previous curve. Of 122 searchable curves, nine reached significance. The [only pass](results/gemini_edge/candidates.csv) at 0.1213563 d matched the known Gaia DR3 3371983192074820864 within 0.10″. VSX supplies no reference period for it. This is a check on previously unseen stars in the same observing field, separate from the three-cap table.

## Limits and reproduction

The field thresholds were checked against known failure cases. The number of genuinely independent fields is small. Per-curve FAP assumes a simpler noise model than real survey photometry. Reference subtraction can increase scatter, particularly for faint stars. Sparse ensembles cost coverage, strong clipping may suppress sharply peaked genuine brightenings, and sinusoidal phase transfer favors stable shapes with similar colors. A strong daily alternative can lie beyond the blind grid. Catalogue and blend checks have finite depth and angular resolution. The two provisional classifications therefore remain open.

All 49 tests passed offline, including the synthetic signals, injected common offsets and report regressions. A complete cached refit reproduced the three archived-field outputs and the two independent follow-up reports reproduced from cache. From the repository root, the following commands replay the saved inputs. The raw responses in `data/cache/` are local and required. Cache-only mode prevents an outage or a new release from silently changing the sample. A fresh online run can use the same field command with cache-only mode unset. An extra tile belongs to the primary field's report, so using a different mosaic overwrites that field's output.

```bash
export NEWSTARS_CACHE_ONLY=1 OPENBLAS_NUM_THREADS=1
/home/board/venv/bin/python -m pytest -q
/home/board/venv/bin/python -m scripts.recall_audit
/home/board/venv/bin/python -m scripts.validate_screen
/home/board/venv/bin/python -m scripts.calibration_audit
/home/board/venv/bin/python -m scripts.injection_check
/home/board/venv/bin/python -m newstars.screen 75 30 .75 --extra-tile 75.023 30.012
/home/board/venv/bin/python -m newstars.screen 310 28 .75
/home/board/venv/bin/python -m scripts.pilot_coverage
/home/board/venv/bin/python -m scripts.edge_check
/home/board/venv/bin/python -m scripts.followup
/home/board/venv/bin/python -m scripts.tess_check
/home/board/venv/bin/python -m scripts.ps1_plot
/home/board/venv/bin/python -m scripts.phase_plot 150 60 10 2 817103200000099 0.04897862109 results/followup/817103200000099.png
/home/board/venv/bin/python -m scripts.phase_plot 100 20 3 .75 564212100019929 0.9279465824997332 results/followup/564212100019929.png
```

The original `newstars.cli` entry points still use the legacy search by default. The new workflow writes under `results/differential_*` and leaves archived field and recall tables intact.
