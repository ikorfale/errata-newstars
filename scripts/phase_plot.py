"""Plot two cycles from the cached field, using the differential screen's cuts.

Run from the repository root with field and tile radii in arcminutes and period in days.
    /home/board/venv/bin/python -m scripts.phase_plot 150 60 10 2 817103200000099 0.04897862109 results/followup/817103200000099.png
    /home/board/venv/bin/python -m scripts.phase_plot 100 20 3 .75 564212100019929 0.9279465824997332 results/followup/564212100019929.png
"""
import argparse
import os
from pathlib import Path

from astropy.timeseries import LombScargle
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from newstars import screen, ztf


EPOCH = 2458000.
BINS = 16


def binned(phase, mag, err):
    """Weighted means and standard errors inflated for excess bin scatter."""
    bins = (phase * BINS).astype(int)
    for index in range(BINS):
        mask = bins == index
        if not mask.any():
            continue
        y, w = mag[mask], err[mask]**-2
        mean = np.average(y, weights=w)
        scale = max(1., np.sum(w*(y-mean)**2) / max(1, len(y)-1))
        yield (index+.5)/BINS, mean, np.sqrt(scale/w.sum())


def plot(field, oid, period, output):
    primary, = (k for k in field.eligible if k[0] == oid)
    other = field.measure(primary, period).get("other_oid")
    if other is None:
        raise ValueError("No usable counterpart in the other filter")
    keys = sorted((k for k in field.eligible if k[0] in (oid, other)), key=lambda k: k[1])

    ink, muted = "#172c42", "#4c6072"
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(8.8, 6.6))
    fig.subplots_adjust(left=.115, right=.965, top=.795, bottom=.145, hspace=.36)
    fig.text(.06, .925, f"ZTF candidate {oid}", size=17, weight="bold", color=ink)
    fig.text(.965, .929, f"P = {period:.10g} d", size=13, ha="right", color=ink)
    fig.text(.06, .873, f"Individual measurements, weighted means ± 1 SE in {BINS} bins per cycle, and a sinusoidal fit in each band.",
             size=9.1, color=muted)

    for ax, key, color in zip(axes, keys, ("#087762", "#b63d29")):
        c = field.curves[key]
        t, y, e = (np.asarray(c[k], float) for k in ("hjd", "mag", "magerr"))
        phase = ((t-EPOCH)/period) % 1
        x, mean, se = np.array(list(binned(phase, y, e))).T
        for shift in (0, 1):
            ax.scatter(phase+shift, y, color=color, s=6, alpha=.21, linewidths=0)
            ax.errorbar(x+shift, mean, se, fmt="o", ms=5.2, mew=.7, mec="white",
                        color=color, elinewidth=1.25, capsize=0, zorder=4)
        grid = np.linspace(0, 2, 500)
        model = LombScargle(phase, y, e).model(grid, 1.)
        ax.plot(grid, model, color=ink, lw=1.4)
        ax.set_title(f"ZTF {key[1][-1]}", loc="left", color=color, weight="bold", fontsize=11)
        ax.set_title(f"OID {key[0]}   ·   {len(c)} measurements", loc="right", color=muted, fontsize=9)
        ax.set_ylabel("Magnitude", color=ink)
        ax.invert_yaxis()
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dae3e9", linewidth=.55)
        ax.axvline(1., color="#82919d", linestyle=(0, (4, 3)), linewidth=.9)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#9fadb7")
        ax.tick_params(colors=muted, labelsize=9, length=3)
        ax.yaxis.set_major_locator(MaxNLocator(5))
    axes[-1].set(xlim=(0, 2), xticks=np.arange(0, 2.01, .25))
    axes[-1].set_xlabel(f"Phase (cycles)    ·    Phase zero at HJD {EPOCH:.0f}", labelpad=9, color=ink)
    fig.savefig(output, dpi=210, bbox_inches="tight", pad_inches=.2)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("ra", "dec", "radius", "tile"):
        parser.add_argument(name, type=float)
    parser.add_argument("oid", type=int)
    parser.add_argument("period", type=float)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    _, raw, missed = ztf.fetch_field(args.ra, args.dec, args.radius, screen.MIN_POINTS, args.tile)
    if missed:
        parser.error(f"{len(missed)} missing tiles in the field cache")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    plot(screen.Field(raw), args.oid, args.period, args.output)
