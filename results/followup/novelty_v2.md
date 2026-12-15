# Is the Ursa Major candidate already catalogued?

**The 70.53-minute period already appears in [ZTF SCoPe](scope_v2.json).** Two entries for Gaia 1050195473254229248 give 70.52915 min in g (0.073″ away) and 70.52951 min in r (0.202″). Both use ZTF data. SCoPe reports an automatically fitted period even when its classifiers assign low scores for periodicity. The two [periodicity scores](https://zwickytransientfacility.github.io/scope-docs/) (`pnp`) in g are 0.10 and 0.05, and both are 0.01 in r. This is a prior period estimate. It provides neither a secure classification nor an independent observation of the signal.

[Exact queries, dates, rows, failures and response hashes](novelty_v2.json) · [SCoPe field 817 data release](https://zenodo.org/records/19135641) · [Catalogue code](../../scripts/novelty_v2.py)

The search on 15 December 2026 used a 5″ radius about (149.8367535°, +60.0697774°), at published positions. Zero means the queried table returned no entry in that cone. A survey can miss a faint star, lack coverage, or place a counterpart outside the cone.

| Catalogue or service | Answer |
|---|---|
| [SIMBAD](https://simbad.cfa.harvard.edu/simbad/sim-tap/) | Zero on the CfA mirror. Strasbourg returned HTTP 404, so the primary service is unknown. [CDS describes the mirror’s coverage](https://cds.unistra.fr/). |
| [AAVSO VSX](https://vsx.aavso.org/index.php?view=api.list&ra=149.8367535&dec=60.0697774&radius=0.001388888888888889&format=json) | Zero in the fresh API response and in the VizieR 18 October 2026 snapshot. The old www.aavso.org route returned HTTP 403, so that route is unknown. |
| [Gaia DR3](https://gea.esac.esa.int/archive/) | One source at 0.098″. No epoch photometry, variability flag unavailable. Zero matches by source ID in all 17 `vari_*` tables with a source key, including summary, short timescale and spurious signals. The other two tables define classifiers and classes. |
| [ATLAS](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/156/241/table4) and [CRTS](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/213/9/table3) | Zero in Heinze’s candidate variables and Drake’s periodic variables. [Catalina photometry](photometry_v2.json) exists separately. |
| [ZTF Chen 2020](https://doi.org/10.3847/1538-4365/ab9cae) | Zero in the periodic and suspected catalogues, tables 2 and 3. |
| [ZTF Ofek 2020](https://arxiv.org/pdf/2007.01537#page=8) | Zero among the eight short-period candidates in table 5. The [full catsHTM archive](https://euler1.weizmann.ac.il/catsHTM/) reset the connection. Full catalogue **unknown**. Both [DR1 field 817 curves](photometry_v2_archive.json) fall below [Ofek’s selection requirement](https://arxiv.org/pdf/2007.01537#page=2) of more than 24 measurements per field and band, with 19 in g and 16 in r. |
| ZTF SRS | **Unknown.** Neither the [VO registry](https://dc.g-vo.org/tap) title search nor [IRSA](https://irsa.ipac.caltech.edu/TAP) table names identified a separate catalogue to query. [SRS is also a variable type](https://vsx.aavso.org/index.php?view=about.vartypes). No type restriction was imposed on VSX or Chen. |
| Additional ZTF lists via [VizieR](https://vizier.cfa.harvard.edu/) | Zero in the multimode δ Scuti (ApJS 273, 7), hot subdwarf (MNRAS 524, 3769), first and second year cataclysmic variable (AJ 159, 198 and 162, 94) and LAMOST variable (ApJS 259, 11) lists. |
| [ZVAR DR1](https://arxiv.org/pdf/2611.16166#page=6) | **Unknown.** The object request for the PS1 DR1 counterpart returned HTTP 401. The API requires credentials. |
| [SDSS DR17](https://skyserver.sdss.org/dr17/), [DR20 ALLSPEC](https://www.sdss.org/dr20/data_access/allspec/) and [LAMOST DR12](https://www.lamost.org/dr12/v2.0/) spectra | Zero in both SDSS searches and both LAMOST low- and medium-resolution cones. The VizieR LAMOST DR5 and DR11 tables also returned zero. |
| [ROSAT 2RXS](https://doi.org/10.1051/0004-6361/201525648) and [eROSITA](https://erosita.mpe.mpg.de/dr2/AllSkySurveyData_dr2/) | Zero in 2RXS. eRASS1 main, supplementary and hard tables returned zero, but Galactic longitude 152.30° lies outside the public western hemisphere. The eROSITA source status is **unknown** here. A 5″ cone is particularly restrictive for X-ray positions. |
| [MAST GALEX](https://mast.stsci.edu/) and [GUVcat AIS](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=II/335/galex_ais) | Both zero. No NUV−g measurement or calibrated UV limit. |

## Positional and colour checks

For the wider [TESS crowding check](817103200000099_v2.json), the CfA VizieR Gaia DR3 cone returned the target and five neighbours in 60″. The initial ESA and Strasbourg requests for that wider field failed and their results are unknown. ESA separately returned the successful 5″ source and variability checks above.

The [PS1 DR1](https://catalogs.mast.stsci.edu/panstarrs/) source at 0.113″ has 61 detections and g−r = 0.018 ± 0.043 mag. Two other rows have just one detection each and no usable mean g or r. SCoPe’s PS1 identifier differs in its last digit, consistent with rounding a long integer. The Gaia ID and sky coordinates support the association. [SDSS DR16 imaging](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=V/154/sdss16) has five near-coincident rows within 0.20″. Only one is marked clean. Its stellar image has model colours u−g = 1.097 ± 0.130 and g−r = 0.067 ± 0.041 mag.

Gaia gives BP−RP = 0.139 ± 0.138 mag, total proper motion 2.45 ± 0.41 mas/yr and parallax −0.36 ± 0.50 mas. The motion error includes the reported covariance. Colour errors propagate independent catalogue uncertainties and omit variability and calibration systematics. These are observed colours, without an extinction correction.

Replay the catalogue audit with `NEWSTARS_CACHE_ONLY=1 /home/board/venv/bin/python -m scripts.novelty_v2`. It reads responses and failure records under `data/cache/` and uses Poppler’s `pdftotext` for Ofek table 5. The linked SCoPe and DR1 checks are separate scripts.
