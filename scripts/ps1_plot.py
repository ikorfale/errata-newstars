"""Show independent Pan-STARRS folds of the two ZTF candidates from cache."""
import json
import os

from astropy.coordinates import SkyCoord
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from .followup import OUT, independent, photometry


def draw(ax, data, fit, label, color):
    t, y, error, bands, _ = data
    phase = (t-2450000.)/fit["period"] % 1
    model = lambda x: fit["amplitude_mag"]*np.cos(2*np.pi*x-fit["phase_rad"])
    centered = y.copy()
    for band in np.unique(bands):
        take = bands == band
        centered[take] -= np.average(y[take]-model(phase[take]), weights=error[take]**-2)
    x = np.linspace(0, 1, 201)
    ax.axhline(0, lw=.8, ls="--", c="#a3afbc")
    ax.errorbar(phase, centered*1000, yerr=error*1000, fmt="none",
                color=color, alpha=.40, lw=.9)
    ax.scatter(phase, centered*1000, s=18, color=color, edgecolor="white", lw=.5, zorder=3)
    ax.plot(x, model(x)*1000, c="#142c40", lw=1.8)
    ax.set_title(label, loc="left", color=color, weight="bold", fontsize=11, pad=9)
    ax.set_title(f'p = {fit["night_tail"]:.3g}', loc="right", color="#496070", fontsize=9, pad=9)
    ax.set(xlim=(0, 1), xticks=[0, .25, .5, .75, 1.])
    ax.tick_params(labelsize=9, colors="#496070")
    ax.grid(axis="y", alpha=.22)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["bottom", "left"]].set_color("#a3afbc")


def main():
    os.environ["NEWSTARS_CACHE_ONLY"] = "1"
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.7), sharey="row", sharex=True)
    fig.subplots_adjust(left=.107, right=.965, top=.79, bottom=.135, wspace=.1, hspace=.45)
    fig.text(.055, .931, "Pan-STARRS measurements at ZTF trial periods", color="#142c40",
             size=18, weight="bold")
    fig.text(.055, .879, "Each row shows the same observations folded two ways. The line fits a shared sinusoid with a separate offset per filter.",
             color="#496070", size=10)
    for n, (oid, title, choices, color) in enumerate([
            (817103200000099, "Ursa Major", [(1, "70.53 min"), (3, "67.23 min")], "#087762"),
            (564212100019929, "Gemini", [(0, "0.92795 d"), (2, "0.48131 d")], "#ad4b32")]):
        record = json.loads((OUT/f"{oid}.json").read_text())
        ra, dec = record["ra"], record["dec"]
        _, _, _, detections = independent(dict(ra=ra, dec=dec, gaia_target=record["gaia_dr3"]["source_id"]))
        data = photometry(detections, SkyCoord(ra, dec, unit="deg"))
        for ax, (i, period) in zip(axes[n], choices):
            draw(ax, data, record["ps1_fits"][i], f"{title}  ·  {period}", color)
        axes[n, 0].invert_yaxis()
        axes[n, 0].set_ylabel("Relative magnitude (mmag)", color="#142c40", fontsize=10)
    fig.text(.54, .067, "Phase from HJD 2450000", ha="center", color="#142c40", size=10)
    fig.text(.54, .022, "Bars show 1σ errors. Each p estimates how often randomizing the phase by night gave a fit at least this good.",
             ha="center", color="#496070", size=9)
    fig.savefig(OUT/"ps1_folds.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    main()
