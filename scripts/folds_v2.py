"""Compare shape and sampling at the same three periods in ZTF and PS1."""
import json

from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from newstars import ensemble
from .followup import OUT, independent
from .followup_v2 import OID, frozen, ps1_data


def binned(t, mag, err, group, p, fit, bins=12):
    """Remove the fitted intercept per group, retaining the entire sinusoid."""
    phase = ((t-2450000.)/p) % 1
    model = fit["semi_mag"] * np.cos(2*np.pi*phase-fit["phase_rad"])
    residual = np.asarray(mag, float).copy()
    weight = err**-2
    for key in np.unique(group):
        idx = group == key
        residual[idx] -= np.average((mag-model)[idx], weights=weight[idx])
    out = []
    for i in range(bins):
        select = np.floor(bins*phase) == i
        if select.any():
            w = weight[select]
            out.append((np.average(phase[select], weights=w),
                        np.average(residual[select], weights=w), 1/np.sqrt(w.sum())))
    return np.array(out).T


def main():
    first, periods = frozen()
    stats = json.loads((OUT/f"{OID}_v2.json").read_text())
    pos = SkyCoord(first["ra"], first["dec"], unit="deg")
    det = independent(dict(ra=first["ra"], dec=first["dec"],
                           gaia_target=first["gaia_dr3"]["source_id"]))[-1]
    ps1 = ps1_data(det, pos)[:4]
    raw = Table.read(OUT/"photometry_v2.csv", format="ascii.csv")
    clean = vstack([ensemble.robust_curve(c) for c in raw.group_by("oid").groups])
    curves = []
    for band in ("zg", "zr"):
        c = clean[clean["filtercode"] == band]
        curves.append(tuple(np.asarray(c[k]) for k in ("hjd", "mag", "magerr", "oid")))
    curves.append(ps1)

    ink, muted = "#152f42", "#425b6c"
    fig, axes = plt.subplots(3, 3, figsize=(10.6, 8.2), sharex=True, sharey=True)
    fig.subplots_adjust(left=.143, right=.97, top=.79, bottom=.152, wspace=.12, hspace=.22)
    fig.text(.045, .933, "One star, three possible periods", color=ink, size=19, weight="bold")
    fig.text(.045, .887, "ZTF favors 70.53 minutes in the joint fit. Pan-STARRS favors 67.23 minutes.",
             color=muted, size=11)
    for i, (data, key, name, color) in enumerate(zip(
            curves, ["zg", "zr", "common"], ["ZTF g", "ZTF r", "PS1"],
            ["#047364", "#ae4425", "#504198"])):
        row = stats["ps1" if i == 2 else "ztf"]
        y = axes[i, 0].get_position().y0 + axes[i, 0].get_position().height/2
        fig.text(.015, y+.01, name, color=color, fontsize=11, weight="bold")
        fig.text(.015, y-.015, f"{len(data[0])} points", color=muted, fontsize=8)
        for j, (p, ax) in enumerate(zip(periods, axes[i])):
            fit = row["trials"][j]["amplitudes"][key]
            b, mean, error = binned(*data, p, fit)
            x = np.linspace(0, 1, 201)
            ax.set(xlim=(0, 1), ylim=(.255, -.255), yticks=[-.2, -.1, 0, .1, .2],
                   xticks=[0, .25, .5, .75, 1])
            ax.axhline(0, lw=.7, c="#abb9c3")
            ax.grid(axis="y", color="#dfe7ec", lw=.6)
            ax.set_axisbelow(True)
            ax.plot(x, fit["semi_mag"]*np.cos(2*np.pi*x-fit["phase_rad"]), c=color, lw=1.6)
            ax.errorbar(b, mean, yerr=error, fmt="o", ms=4.8, lw=1, capsize=2,
                        mec="white", mew=.65, c=color)
            ax.tick_params(labelsize=8, colors=muted, length=0)
            ax.spines[:].set_visible(False)
            if i == 0:
                ax.set_title(f"{p*1440:.2f} min", color=ink, weight="bold", pad=10)
    fig.text(.555, .094, "Phase from HJD 2450000", color=muted, size=10, ha="center")
    fig.text(.045, .049, "Relative magnitude, brighter upward. Points are weighted means in 12 phase bins with formal 1σ errors.",
             color=muted, size=9)
    fig.text(.045, .026, "Lines fit individual measurements. Each field and filter has its own baseline. PS1 shares one waveform across filters.",
             color=muted, size=9)
    fig.savefig(OUT/"folds_v2.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    main()
