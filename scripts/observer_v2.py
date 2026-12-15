"""Forecast discrimination among the three frozen periods in one night."""
import json

import numpy as np
from scipy.constants import h

from .alias_test import orthogonal, waves
from .followup import OUT
from .followup_v2 import frozen


def noise_budget(g, diameter_m=1., throughput=.25, exposure_s=100., sky_g_arcsec2=21.5,
                 seeing_arcsec=1.5, aperture_arcsec=1.2, pixel_arcsec=.4,
                 read_e=5., blue_nm=400., red_nm=550., floor_mag=.01):
    """Illustrative top-hat AB throughput, Gaussian seeing and aperture noise."""
    params = locals().copy()
    area = np.pi*(diameter_m/2)**2
    electrons_ab0 = 3631.e-26/h * np.log(red_nm/blue_nm) * area * throughput * exposure_s
    fraction = 1 - np.exp(-4*np.log(2)*(aperture_arcsec/seeing_arcsec)**2)
    source = electrons_ab0 * 10**(-.4*g) * fraction
    sky = electrons_ab0 * 10**(-.4*sky_g_arcsec2) * np.pi*aperture_arcsec**2
    read_var = np.pi*(aperture_arcsec/pixel_arcsec)**2 * read_e**2
    snr = source/np.sqrt(source+sky+read_var)
    return dict(assumptions=params, source_e=source, sky_e=sky, read_variance=read_var,
                snr=snr, sigma_mag=np.hypot(2.5/np.log(10)/snr, floor_mag))


def simulate(periods, hours, amplitude, sigma, *, cadence_s=120., exposure_s=100.,
             red_mag=0., red_minutes=12., draws=10000, seed=1512):
    """Refit a linear baseline, amplitude and phase at every trial.

    Gaussian noise has a white component and an optional exponentially
    correlated component. Whiten both the templates and the response. The
    threshold is an operational margin between fixed, non-nested hypotheses.
    """
    n = int(hours*3600/cadence_s)
    time = (np.arange(n) - (n-1)/2)*cadence_s/86400
    covariance = sigma**2*np.eye(n) + red_mag**2*np.exp(
        -np.abs(time[:, None]-time)*1440/red_minutes)
    whiten = np.linalg.inv(np.linalg.cholesky(covariance))
    baseline = np.linalg.qr(whiten @ np.column_stack((np.ones(n), time)), mode="reduced")[0]
    models = [whiten @ waves(time, p)*np.sinc(exposure_s/86400/p) for p in periods]
    q = np.column_stack([orthogonal(model, baseline) for model in models])
    rng = np.random.default_rng(seed)
    rows = []
    for i, (p, model) in enumerate(zip(periods, models)):
        phase = rng.uniform(0, 2*np.pi, draws)
        wave = amplitude * np.column_stack((np.sin(phase), np.cos(phase)))
        projected = wave @ (model.T @ q) + rng.normal(size=(draws, n)) @ q
        gain = np.sum(projected.reshape(draws, len(periods), 2)**2, axis=2)
        gap = gain[:, i] - np.max(np.delete(gain, i, axis=1), axis=1)
        nearest = min(abs(1/p-1/alt) for alt in periods if alt != p)
        rows.append(dict(true_minutes=1440*p, nearest_drift_cycles=nearest*hours/24,
                         correct=int(sum(gap > 0)), correct_margin_9=int(sum(gap >= 9)),
                         correct_margin_25=int(sum(gap >= 25)), median_delta=np.median(gap)))
    return dict(hours=hours, visits=n, cadence_s=cadence_s, exposure_s=exposure_s,
                amplitude_mag=amplitude, white_sigma_mag=sigma, red_sigma_mag=red_mag,
                red_timescale_minutes=red_minutes, draws_per_period=draws, seed=seed,
                worst_fraction_margin_9=min(r["correct_margin_9"] for r in rows)/draws,
                worst_fraction_margin_25=min(r["correct_margin_25"] for r in rows)/draws,
                results=rows)


def main():
    first, periods = frozen()
    budget = noise_budget(float(first["ps1_dr2"]["gMeanPSFMag"]))
    cases = []
    for hours in (4, 6, 8):
        # The two deliberately conservative amplitudes are planning assumptions.
        cases.append(simulate(periods, hours, .10, budget["sigma_mag"]))
        cases.append(simulate(periods, hours, .08, .08, red_mag=.03))
    out = dict(budget=budget, cases=cases)
    (OUT/"observer_v2.json").write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
    for case in cases:
        print(case["hours"], case["white_sigma_mag"], case["worst_fraction_margin_9"],
              case["worst_fraction_margin_25"])


if __name__ == "__main__":
    main()
