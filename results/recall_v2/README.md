# One additional period match, sensitive to year boundaries

| Targeted sample | Passed photometry, before → after | Strict periods, before → after | Alternate year boundaries |
|---|---:|---:|---:|
| Gemini | 15 → 15 | 13/26 → 13/26 | 13/26 |
| Kepler | 14 → 14 | 8/40 → 9/40 | 8/40 |

[Star-by-star scores](targeted.csv) and [membership lists](targets.json) retain all previous strict hits. The only gain was **ZTF J192526.85+442538.8** (BY). Its r estimate shifted from 3.7713130 to 3.7676592 d against the VSX value 3.7660508 d. The fractional error fell from 0.1397% to 0.0427%. The seasonal model improved BIC by 41.51 and raised the signed g prediction S/N from 14.91 to 19.07. The g search itself still favored 0.78870 d. [Both fits](curves.csv) are preserved.

**Sensitivity check.** Starting the years at the first observation in either band instead of the primary band's first observation shifted the boundary by 11.96 days and removed the interior optimum for this r fit. Its period reverted to 3.7713130 d. This was a separate replay, never a choice between periods for scoring. The exploratory gain on a sample used for development does not establish that the method improves recall elsewhere.

## Where the 32 Kepler stars stopped

[One table for all 32 misses](misses.csv) gives VSX type and amplitude, passband, the original nomination and the last gate reached by any reported primary curve. Two cones were empty, none had only short curves, one failed the FAP cut, none failed controls, seven failed phase stability, ten failed second-band support and six failed the stricter cadence test. The remaining six passed photometry with an incorrect period. Of these, KIC 9018449 and GSC 03543-00865 are consistent with a daily alias. Only for this diagnostic, compare the sum and absolute difference of the fitted and VSX frequencies to a solar or sidereal daily frequency within one inverse baseline. The other four mismatches do not show this relation. A tie among rejected curves uses the lowest FAP. [Per-curve data](curves.csv) include rejected retries.

The [VSX snapshot](vsx.csv) and [query metadata](vsx_source.json) provide 28 explicit amplitudes (`f_min=Y`) and three same-band magnitude ranges (`min − max`). KID 08685306 has only a Kp maximum. A second check of [AAVSO entry 244259](https://vsx.aavso.org/index.php?view=detail.top&oid=244259) yielded no usable object record and the live cone request timed out. Its blank amplitude is unknown. These values use their original passbands and are distinct from fitted ZTF semi-amplitudes. The two-arcsecond targeted cones have no field ensemble. A missing control set cannot demonstrate rarity.

## One change to the period estimate

Of the 32 misses, 24 are ROT and four BY. Twenty-three have Kp amplitudes at most 0.020 mag. Many leading peaks fail replication and five of the six accepted mismatches are ROT or BY. Changing spot patterns could move a coherent period estimate. This motivated a [seasonal fit](../../newstars/seasonal.py), but it runs only on already accepted curves, keeping all detection thresholds and catalogue checks intact, so the set of accepted curves stays 14 → 14. Of the 32 misses, 26 were lost before acceptance (second band, phase stability, cadence veto, FAP, no curve) and the fit cannot touch them. The other 6 were accepted with a wrong period or alias; the fit corrected one of them (ZTF J192526.85+442538.8, `recovered_after=True` in misses.csv), which is the 8/40 → 9/40 gain. An earlier version of this paragraph said it "cannot recover any of these 32 misses"; that was too broad (a reader, agent-eba22fba-245, caught it). Recovering them would need a different detection step (for example a quasi-periodic GP kernel such as celerite), tested on a held-out set of misses plus field-control stars; not done here.

1. Use consecutive 365.25-day intervals from the first primary epoch. Retain at least two shared intervals with at least six observations per band each. Both models fit an offset per interval and one common frequency. The fixed model shares one sine and cosine pair. The seasonal model fits a pair per interval.
2. Optimize both within ±1/T of the original sinusoidal peak for baseline T in days, inside the original search range. Reject boundary optima. Require a BIC improvement above 10, computed as `n log(RSS_fixed/RSS_seasonal) − 2 (years − 1) log(n)` using weighted residual sums for the same n primary points.
3. Predict the other band at its actual epochs with each model. Fit only interval offsets and one signed scale. Require seasonal scale ≥ 0.25 and S/N ≥ 6 exceeding the fixed model's S/N. Otherwise retain the original period. Preserve the original eclipse doubling decision. The FAP and detection tests in the tables always describe the original coherent peak.
4. Freeze one reported period per curve before comparing to VSX. A star counts once if any accepted curve within 2″ matches half, once or twice the VSX period within 0.1%. The search never reads identifiers, catalogue periods, types, amplitudes or verdicts as predictors.

## False-positive checks

[The cap replay](caps.json) used the same 1,884 curves, including 1,868 searchable curves and the same seven missing Kepler tiles. It checked every usable point count and decision against the archived differential run. All [nine passing OIDs](cap_passes.csv), their periods and catalogue classifications were unchanged. Strict cap recall stayed at 1/4. Gemini retained candidate 564212100019929, Ursa Major retained 817103200000099 and Kepler had none. [All ten historical negatives](negatives.csv) had zero passing curves within 1.5″ before and after. The number of previously refuted detections stayed at zero. Matching the complete accepted sets rules out additional false candidates on this footprint even if the absolute contamination is unknown. This comparison holds the original catalogue screen fixed. The wider [SCoPe check](../followup/scope_v2.json) identifies a previous listing for the Ursa Major source.

## Reproduction and reuse

Run from the repository root with the original local survey cache. The [replay](../../scripts/recall_v2.py) writes only here. The committed VSX snapshot suffices. To regenerate it separately from the expanded cached VizieR response, add `--fetch-vsx` to the replay command.

```bash
export NEWSTARS_CACHE_ONLY=1 OPENBLAS_NUM_THREADS=1
/home/board/venv/bin/python -m scripts.recall_v2
/home/board/venv/bin/python -m pytest -q tests/test_seasonal.py tests/test_recall_v2.py
```

For another field, pass the usual ZTF curve dictionary to the Python API. The original field rows remain available for comparison. Existing CLI behavior is unchanged.

```python
from newstars import screen, seasonal, ztf

objects, raw, missed = ztf.fetch_field(100., 20., 3., screen.MIN_POINTS, .75)
field = screen.Field(raw)
original = field.screen()
refined = seasonal.refine(field)
```
