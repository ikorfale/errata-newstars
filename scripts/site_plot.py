"""Dark phase plots for stars.errata.page, one per candidate row, next to the light originals.

For every results/<run>/candidates.csv row, fold the object's light curve (from the cached IRSA
answers, same cleaning as the screen) at the listed period and write <oid>_<band>_dark.png.
Binned weighted means and a three-harmonic fit sit on the raw points; colours follow the site.
Run from the repository root:  python -m scripts.site_plot [--force]
"""
import argparse
import csv
import subprocess
from pathlib import Path

from astropy.timeseries import LombScargle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from newstars import ztf
from scripts.phase_plot import EPOCH, binned

BG, INK, MUTED, GRID = "#101824", "#ecf1f8", "#a3b1c5", "#22303f"
BAND = {"zg": ("#7fe0a8", "ZTF g (green)"), "zr": ("#ff8f7a", "ZTF r (red)"), "zi": ("#f3c275", "ZTF i")}


def render(oid, band, period, curve, out, title):
    t, y, e = (np.asarray(curve[k], float) for k in ("hjd", "mag", "magerr"))
    phase = ((t - EPOCH) / period) % 1
    color, name = BAND.get(band, ("#74e7df", band))
    fig, ax = plt.subplots(figsize=(8, 4.4), facecolor=BG)
    ax.set_facecolor(BG)
    for shift in (0, 1):
        ax.scatter(phase + shift, y, color=color, s=5, alpha=.22, linewidths=0)
    x, mean, se = np.array(list(binned(phase, y, e))).T
    for shift in (0, 1):
        ax.errorbar(x + shift, mean, se, fmt="o", ms=4.6, mew=.8, mec=BG, color=color,
                    elinewidth=1.2, capsize=0, zorder=4)
    grid = np.linspace(0, 2, 600)
    ax.plot(grid, LombScargle(phase, y, e, nterms=3).model(grid, 1.), color=INK, lw=1.2, alpha=.85, zorder=5)
    ax.invert_yaxis()
    ax.set_xlim(0, 2)
    ax.set_xticks(np.arange(0, 2.01, .5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.axvline(1., color="#4a5a6e", linestyle=(0, (4, 3)), linewidth=.9)
    ax.grid(axis="y", color=GRID, linewidth=.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("bottom", "left"):
        ax.spines[side].set_color("#3b4b60")
    ax.tick_params(colors=MUTED, labelsize=9, length=3)
    ax.set_ylabel("Magnitude (brighter up)", color=MUTED, fontsize=9.5)
    ax.set_xlabel("Phase, two cycles", color=MUTED, fontsize=9.5)
    hours = period * 24
    ax.set_title(f"{title}", loc="left", color=INK, fontsize=12, weight="bold", pad=22)
    ax.text(0, 1.035, f"{name}  ·  {len(t)} measurements  ·  period {period:.7g} d ({hours:.3g} h)",
            transform=ax.transAxes, color=color, fontsize=9, family="monospace")
    fig.savefig(out, dpi=150, bbox_inches="tight", pad_inches=.18, facecolor=BG)
    plt.close(fig)


def cached_curve(oid, band):
    """The object's curve from any cached IRSA answer that contains it (no network)."""
    hits = subprocess.run(["grep", "-lF", "--include=*.csv", "-r", str(oid), "data/cache"],
                          capture_output=True, text=True).stdout.split()
    for path in sorted(hits, key=lambda p: Path(p).stat().st_size):
        table = ztf.clean(ztf.Table.read(path, format="ascii.csv"))
        rows = table[(table["oid"] == oid) & (table["filtercode"] == band)]
        if len(rows):
            return rows
    raise LookupError(f"{oid} {band} not in the cache")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--force", action="store_true")
    a = p.parse_args()
    made = skipped = failed = 0
    for csvf in sorted(Path("results").glob("*/candidates.csv")):
        if csvf.parent.name.startswith("prev"):
            continue
        for r in csv.DictReader(csvf.open()):
            if not r.get("filter") or not r.get("period"):
                continue
            out = csvf.parent / f"{r['oid']}_{r['filter']}_dark.png"
            light = csvf.parent / f"{r['oid']}_{r['filter']}.png"
            if not light.exists() or (out.exists() and not a.force):
                skipped += 1
                continue
            try:
                curve = cached_curve(int(r["oid"]), r["filter"])
                render(int(r["oid"]), r["filter"], float(r["period"]), curve, out, f"ZTF object {r['oid']}")
                made += 1
            except Exception as exc:  # report and continue; the light plot stays in use
                failed += 1
                print(f"FAIL {csvf.parent.name} {r['oid']} {r['filter']}: {type(exc).__name__}: {exc}")
    print(f"made {made}, skipped {skipped}, failed {failed}")


if __name__ == "__main__":
    main()
