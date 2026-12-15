# Ursa Major photometry and replay

The [ZTF data](photometry_v2.csv) contain **1,005 distinct exposures** after quality cuts. The [Catalina data](photometry_v2_crts.csv) add **46 measurements on 26 nights**. The [request log](photometry_v2.json) records the query coordinates, release and source counts, URLs, response hashes and failed requests from 15 December 2026 UTC.

## How releases were combined

[IRSA's light-curve API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html) serves the five most recent public collections. The [DR24 release notes](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf) describe that limit and the observing dates in section 2. I requested g and r in a 2″ cone in DR20–24 **with quality flags visible**. All 1,119 distinct exposure IDs occur in DR24. Three exposures that passed in DR20–23 have quality warnings in DR24. Applying `ztf.clean` to the most recent row per exposure leaves 423 g and 536 r in field 817, plus 17 g and 29 r in field 1821. The combined g and r measurements count as one survey.

I also checked the [older IRSA bulk files](https://irsa.ipac.caltech.edu/data/ZTF/lc/). The [archive audit](photometry_v2_archive.json) matched all 9,371 usable rows across 69 overlapping DR1–19 light curves to observations already present in DR24. These older releases add no independent epochs. DR24 flags 32 distinct exposures that once passed in DR1–19.

For DR1–4 I searched compressed field tables whose coordinate bounds contain the target. For DR5–19 I used the two fields and detector quadrants identified by the API. Field 1821 has no g file for that quadrant in DR5. The search required a master-source position within 1.5″. These historical tables omit exposure IDs, so I checked for a unique match in the same field and band by time and magnitude. The DR1 timestamps are half an exposure earlier than the DR24 midpoints. DR5–7 use low-precision timestamps, and the magnitudes distinguish closely spaced exposures. The audit stops if a usable historical observation cannot be identified unambiguously.

## Other services

The [independent fits and source records](817103200000099_v2.json) cover the remaining time series.

| Service | Result |
|---|---|
| Pan-STARRS DR2 | 59 of 61 detections on 23 nights. I converted midpoint times from TAI to UTC per the [MAST timing FAQ](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812205/PS1%2BFAQ%2B-%2BFrequently%2Basked%2Bquestions) before the heliocentric correction. |
| [Palomar Transient Factory](https://irsa.ipac.caltech.edu/Missions/ptf.html) | IRSA TAP returned 19 detections from two object IDs in a 5″ cone on `ptf_lightcurves`. All 19 passed calibration and quality checks, covering 12 nights. Both IDs lie within 0.121″. |
| [MAST TESSCut](https://mast.stsci.edu/tesscut/docs/getting_started.html) | 7×7 pixel cutouts from sectors 21, 47, 48, 74 and 75. The crowded aperture cannot isolate this faint star. |
| [Gaia DR3](novelty_v2.md) | The counterpart has no published epoch series. No match in the queried variability tables. |

The [Catalina CSDR3 service](http://nunuku.caltech.edu/DataRelease/usage_cone.html) returned one master source in 5″, ID 1160028017615, with a median position 0.82″ from the target. Of 48 unfiltered measurements calibrated approximately to V, two had nonpositive fitted widths. The remaining measurements have median quoted uncertainty 0.346 mag. I used the [mid-exposure MJD](http://nunuku.caltech.edu/DataRelease/schema.html) as UTC and corrected to heliocentric time. The separate orphan-detection query gave no usable response. The photometry may be biased toward detections near the survey limit.

[ASAS-SN Sky Patrol V2](https://asas-sn.github.io/skypatrol/queries.html) timed out on a 5″ master-list cone. The on-demand form requires reCAPTCHA. A separate [Ohio State photometry database](https://asas-sn.osu.edu/photometry) query returned zero sources within 6″. Sky Patrol V2 coverage is unknown. The [ATLAS forced-photometry API](https://fallingstar-data.com/forcedphot/apiguide/) requires an account and token, so no job was submitted.

## Reproduction

Run these commands at the repository root. They use the local `data/cache/` responses, failure records, directory listings and small per-source bulk extracts. Tests and cache-only replay do not require PyArrow.

```bash
export NEWSTARS_CACHE_ONLY=1 OPENBLAS_NUM_THREADS=1
/home/board/venv/bin/python -m scripts.photometry_v2
/home/board/venv/bin/python -m scripts.ztf_archive
/home/board/venv/bin/python -m scripts.followup_v2
/home/board/venv/bin/python -m pytest -q tests/test_photometry_v2.py tests/test_ztf_archive.py
```

For a fresh acquisition in a clean checkout, the [bulk extractor](../../scripts/ztf_archive.py) needs PyArrow to read the Parquet files. I used the PyPI `pyarrow==26.0.1` wheel in a temporary import directory, leaving the project environment unchanged. The early gzip archives require sequential reading. Expect gigabytes of transfers. The [API script](../../scripts/photometry_v2.py) retries failed requests online and reuses successful cached responses. New results can change the inventory.

```bash
unset NEWSTARS_CACHE_ONLY
deps=$(mktemp -d)
/home/board/venv/bin/python -m pip install --target "$deps" --no-deps pyarrow==26.0.1
PYTHONPATH="$deps" /home/board/venv/bin/python -m scripts.photometry_v2
PYTHONPATH="$deps" /home/board/venv/bin/python -m scripts.ztf_archive
```
