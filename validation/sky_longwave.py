"""The sky's longwave: the component's three formulas against two records of September 2001.

    python sky_longwave.py

- Desert Rock, Nevada, 1,007 m: NOAA's measurements, every 3 minutes, taken to hours.
- Page, Arizona, 1,314 m: air and dew point at the airport (NOAA), and the longwave of NASA's satellite product CERES. The
  satellite's cell lies at 1,511 m, so its longwave is raised by 29 W/m2 per 1,000 m.

Only the clear days count: those with 0.70 or more of the sunlight above the air; all 24 hours of them. The formulas are
written out below, as in docs/pages/method.md; the component's own tests hold it to the same ones
(TheSkysFormulaCanBeChosenAndFitted). The number that fits takes the mean error to 0. Error: formula minus measured.
"""
import csv
import gzip

import numpy as np

from shared import DATA, publish, read_noaa

DESERT_ROCK = ("Desert Rock, Nevada", 2001, range(244, 275))
FORMULAS = {            # first number c as published; emissivity from c, the vapor pressure e in hPa and the air temperature t in K
    "brutsaert": (1.24, lambda c, e, t: c * (e / t) ** (1 / 7)),
    "brunt": (0.6, lambda c, e, t: c + 0.027 * np.sqrt(e)),
    "swinbank": (0.937e-5, lambda c, e, t: c * t ** 2),
}
HOURS = np.arange(243 * 24, 273 * 24)                                       # of the year 2001, standard time: September


def saturation(celsius):
    """Vapor pressure of saturated air, hPa."""
    return 6.112 * np.exp(17.62 * celsius / (243.12 + celsius))


def above_the_air(latitude, longitude, clock):
    """Shortwave on a level surface above the air in the middle of each of HOURS, W/m2; clock: hours ahead of universal time."""
    day = HOURS // 24 + 1
    turn = 2 * np.pi * (day - 81) / 364
    solar = HOURS % 24 + 0.5 + (4 * (longitude - 15 * clock) + 9.87 * np.sin(2 * turn) - 7.53 * np.cos(turn) - 1.5 * np.sin(turn)) / 60
    declination = np.radians(23.45) * np.sin(2 * np.pi * (284 + day) / 365)
    sine = np.sin(np.radians(latitude)) * np.sin(declination) + np.cos(np.radians(latitude)) * np.cos(declination) * np.cos(np.radians(15 * (solar - 12)))
    return 1361 * (1 + 0.033 * np.cos(2 * np.pi * day / 365)) * np.maximum(sine, 0)


def desert_rock():
    """Shortwave, longwave, air temperature in degC and vapor pressure in hPa, hour by hour."""
    minute, rows = read_noaa(*DESERT_ROCK)
    hour = np.floor(minute / 60).astype(int) - 8
    good = (rows[:, [9, 17, 39, 41]] == 0).all(axis=1)
    sun, longwave, air, humidity = (np.array([rows[good & (hour == h), column].mean() for h in HOURS]) for column in (8, 16, 38, 40))
    return sun, longwave, air, humidity / 100 * saturation(air), above_the_air(36.624, -116.019, -8)


def by_hour(hour, values, longest=6):
    """Values at HOURS; gaps of up to `longest` hours are bridged, those in longer ones are NaN."""
    hour, values = hour[np.isfinite(values)], values[np.isfinite(values)]
    after = np.searchsorted(hour, HOURS).clip(1, len(hour) - 1)
    inside = hour[after] - hour[after - 1] - 1 <= longest
    return np.where(inside | np.isin(HOURS, hour), np.interp(HOURS, hour, values), np.nan)


def page():
    with gzip.open(DATA / "page/airport_2001.gz", "rt") as handle:
        rows = np.array([line.split()[:6] for line in handle], float)
    hour = ((np.array([np.datetime64(f"2001-{int(m):02d}-{int(d):02d}") for m, d in rows[:, 1:3]]) - np.datetime64("2001-01-01")).astype(int) * 24 + rows[:, 3] - 7)
    air, dew = (by_hour(hour, np.where(rows[:, column] == -9999, np.nan, rows[:, column] / 10)) for column in (4, 5))
    with open(DATA / "page/ceres_september_2001.csv") as handle:
        lines = list(csv.reader(handle))
    rows = np.array(lines[lines.index(["-END HEADER-"]) + 2:], float)
    hour = (np.where(rows[:, 1] == 9, 243, 273) + rows[:, 2] - 1) * 24 + rows[:, 3] - 7
    sun, longwave = (by_hour(hour, np.where(rows[:, column] == -999, np.nan, rows[:, column])) for column in (4, 5))
    return sun, longwave + 0.029 * (1511 - 1314), air, saturation(dew), above_the_air(36.93, -111.45, -7)


def main():
    lines = ["# The sky's longwave", "", "Written by `validation/sky_longwave.py`. Formula minus measured longwave on clear days of September 2001, W/m2."]
    for name, (sun, longwave, air, vapor, top) in (("Desert Rock, Nevada", desert_rock()), ("Page, Arizona", page())):
        days = HOURS // 24
        clear = np.isin(days, [d for d in np.unique(days) if np.nansum(sun[days == d]) >= 0.70 * top[days == d].sum()]) & np.isfinite(longwave + air + vapor)
        kelvin = air[clear] + 273.15
        black, vapor, longwave = 5.670374419e-8 * kelvin ** 4, vapor[clear], longwave[clear]
        lines += ["", f"## {name}", "", f"{len(np.unique(days[clear]))} clear days, {clear.sum()} hours. Measured: {longwave.mean():.1f} W/m2.", "",
                  "| `sky_longwave_model` | First number | Error, mean | RMS | First number that fits | RMS then |", "|---|---:|---:|---:|---:|---:|"]
        for model, (number, emissivity) in FORMULAS.items():
            def error(c):
                return emissivity(c, vapor, kelvin) * black - longwave
            slope = (error(2 * number) - error(number)).mean() / number     # each formula is a straight line in its first number
            fit = number - error(number).mean() / slope
            digits = ".3e" if number < 1e-3 else ".3f"
            lines.append(f"| `{model}` | {number:{digits}} | {error(number).mean():+.1f} | {np.sqrt((error(number) ** 2).mean()):.1f} | {fit:{digits}} | {np.sqrt((error(fit) ** 2).mean()):.1f} |")
    publish("sky_longwave", lines)


if __name__ == "__main__":
    main()
