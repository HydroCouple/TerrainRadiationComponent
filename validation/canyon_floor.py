"""Light on a canyon floor: the component against two sensors in the canyon of the Little Colorado River.

    python canyon_floor.py path/to/libterrainradiation-component.so

Clear days, 19 to 21 June 2019, steps of 15 minutes. The sunlight on open ground comes from two records, neither of them
above the sensors:

- The median of the Grand Canyon's weather stations: near, but hourly, and late. The middle of its days falls half an hour
  after the sun is highest, so it is moved 30 minutes earlier.
- Desert Rock, 380 km west: every minute, of the highest class. It is moved by the 17 minutes the sun needs from one
  longitude to the other.

A quarter hour counts as sunny when a sensor shows more than 0.6 of the light at Desert Rock. The means for shade and sun
leave out the quarter hours next to a change between the two. Albedo of the rock: 0.2.
"""
import csv
from datetime import datetime

import numpy as np

from shared import DATA, HERE, STATIONS, julian_day, plug_in, publish, read_noaa, run, sunlight, version

START, STEPS, MINUTES = datetime(2019, 6, 19), 288, 15
SENSORS = (("EAST", 432876.9, 4006045.1), ("WEST", 432777.1, 4006042.5))    # UTM zone 12N, m
SENSOR_LONGITUDE, UTC_OFFSET = -111.747, -7
ROWS = (                                                                    # label, open ground from, split, sky, reflection
    ("Default, open ground from the canyon's stations", "stations", "disc", "ring", "lit_rock"),
    ("Default, open ground from Desert Rock", "desert_rock", "disc", "ring", "lit_rock"),
    ("`erbs`, `even`, `lit_rock` (0.4.0), canyon's stations", "stations", "erbs", "even", "lit_rock"),
    ("`erbs`, `even`, `uniform` (0.3.0), canyon's stations", "stations", "erbs", "even", "uniform"),
)
at = np.arange(STEPS + 1) * MINUTES


def record(name):
    """A table in canyon_floor/: minutes since START, and the values; NaN where there is none."""
    with open(HERE / "canyon_floor" / name) as handle:
        rows = list(csv.reader(handle))[1:]
    minutes = [(datetime.fromisoformat(row[0]) - START).total_seconds() / 60 for row in rows]
    return np.array(minutes), np.array([[float(value or "nan") for value in row[1:]] for row in rows])


def desert_rock():
    """Shortwave at Desert Rock, means of 15 minutes, moved to the sensors' longitude."""
    station = "Desert Rock, Nevada"
    minute, rows = read_noaa(station, 2019, range(169, 174))
    begin = (START - datetime(START.year, 1, 1)).total_seconds() / 60
    minute = minute + 60 * UTC_OFFSET - begin - 4 * (SENSOR_LONGITUDE - STATIONS[station][3])
    whole, _ = sunlight(station, rows)
    return np.maximum([np.nanmean(whole[abs(minute - m) <= MINUTES / 2]) for m in at], 0)


def main():
    file = plug_in()
    minutes, light = record("stations_june_2019.csv")
    ground = {"desert_rock": desert_rock(), "stations": np.interp(at, minutes - 30, light[:, 0])}
    minutes, measured = record("sensors_june_2019.csv")
    assert np.array_equal(minutes, at)

    (HERE / "output").mkdir(exist_ok=True)
    (HERE / "output/sensors.csv").write_text("id,x,y\n" + "".join(f"{name},{x},{y}\n" for name, x, y in SENSORS))
    answers = [run(file, f"canyon_floor/{source}_{split}_{sky}_{reflection}", {
        "terrain": str(DATA / "terrain/little_colorado_utm12.tif"), "targets": str(HERE / "output/sensors.csv"),
        "start_time": "2019-06-19 00:00", "end_time": "2019-06-22 00:00", "time_step": 60.0 * MINUTES, "time_substep": 60.0, "utc_offset": float(UTC_OFFSET),
        "diffuse_model": split, "diffuse_sky": sky, "terrain_reflection": reflection, "terrain_albedo": 0.2,
        "shortwave_above_series": {"times": list(julian_day("2019-06-19") + at / 1440), "values": list(ground[source])}})
        for _, source, split, sky, reflection in ROWS]

    lit = 1 - answers[0]["shade_factor"]
    known = np.isfinite(measured)
    day = known & (answers[0]["solar_elevation"] > 5)
    sunny = measured > 0.6 * ground["desert_rock"][:, None]

    def steady(value):
        return (np.roll(lit, 1, 0) == value) & (lit == value) & (np.roll(lit, -1, 0) == value)
    shade, sun = day & ~sunny & steady(0), day & sunny & steady(1)

    lines = ["# Light on a canyon floor", "", f"Written by `validation/canyon_floor.py` with version {version(file)} of the component. W/m2, both sensors together.", "",
             f"Sun or shade is right in {((sunny == (lit > 0.5)) & day).sum()} of {day.sum()} quarter hours by day.", "",
             f"| Rules | Shade, {shade.sum()} quarter hours | RMS | Sun, {sun.sum()} quarter hours | RMS | Three days |", "|---|---:|---:|---:|---:|---:|",
             f"| **Measured** | **{measured[shade].mean():.1f}** | | **{measured[sun].mean():.1f}** | | **{measured[known].mean():.1f}** |"]
    for (label, *_), answer in zip(ROWS, answers):
        found = answer["shortwave_incident"]
        rms = [np.sqrt(((found - measured)[where] ** 2).mean()) for where in (shade, sun)]
        lines.append(f"| {label} | {found[shade].mean():.1f} | {rms[0]:.1f} | {found[sun].mean():.1f} | {rms[1]:.1f} | {found[known].mean():.1f} |")
    publish("canyon_floor", lines)


if __name__ == "__main__":
    main()
