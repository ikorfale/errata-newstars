from astropy.table import Table
from newstars.xmatch import CATALOGS, GAIA, crossmatch


def test_matches_and_blends():
    def lookup(cat, ra, dec, radius):
        if ra == 20:
            return Table()
        if cat == GAIA:
            return Table(dict(_RAJ2000=[ra+d/3600 for d in (4, .1, 2, 5.2)],
                              _DEJ2000=[0]*4, Source=[40, 10, 20, 52], Gmag=[13., 14., 17., 11.]))
        return Table({"_RAJ2000": [ra+2/3600, ra+3.1/3600], "_DEJ2000": [0, 0],
                      CATALOGS[cat]: ["inside", "outside"]})
    hit, miss = crossmatch([(10, 0), (20, 0)], lookup=lookup)
    assert hit["known"] and {r["catalog"] for r in hit["matches"]} == set(CATALOGS)
    assert [r["id"] for r in hit["matches"]] == ["inside"]*len(CATALOGS)
    assert hit["gaia_target"] == "10"
    assert [r["id"] for r in hit["blends"]] == ["40"]
    assert not miss["known"] and miss["gaia_target"] is None
