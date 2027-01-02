"""Direct and diffuse light: the component's split of the measured shortwave against four stations of NOAA.

    python diffuse_light.py path/to/libterrainradiation-component.so

Every fifth day of a year. The component gets a station's shortwave, means of 15 minutes, on level ground that nothing
shades, and answers the diffuse part. Compared are the means with at least 80 percent of their records good, the sun more
than 5 degrees high and more than 5 W/m2. Error: component minus measured.
"""
import numpy as np

from shared import OUTPUT, STATIONS, julian_day, plug_in, publish, read_noaa, run, sunlight, version

RECORDS = (
    ("Desert Rock, Nevada", 2001, range(1, 362, 5)),
    ("Albuquerque, New Mexico", 2019, range(3, 364, 5)),
    ("Salt Lake City, Utah", 2019, range(3, 364, 5)),
    ("Goodwin Creek, Mississippi", 2019, range(3, 364, 5)),
)
MODELS = ("disc", "erbs")
MINUTES = 15


def quarter_hours(station, year, days):
    """Means by quarter hour of the year: shortwave, diffuse part, and whether to compare it."""
    minute, rows = read_noaa(station, year, days)
    whole, diffuse = sunlight(station, rows)
    quarter, count = (minute // MINUTES).astype(int), 365 * 1440 // MINUTES
    good = np.isfinite(whole)
    there, used = np.bincount(quarter, minlength=count), np.bincount(quarter[good], minlength=count)
    whole, diffuse, height = (np.bincount(quarter[good], values[good], minlength=count) / np.maximum(used, 1)
                              for values in (whole, diffuse, np.cos(np.radians(rows[:, 7]))))
    return whole, diffuse, (there > 0) & (used >= 0.8 * there) & (height > np.sin(np.radians(5))) & (whole > 5)


def main():
    file = plug_in()
    OUTPUT.mkdir(exist_ok=True)
    (OUTPUT / "level_ground.asc").write_text("ncols 5\nnrows 5\nxllcorner 0\nyllcorner 0\ncellsize 10\n" + "0 0 0 0 0\n" * 5)
    (OUTPUT / "station.csv").write_text("id,x,y\nstation,25,25\n")
    lines = ["# Direct and diffuse light", "", f"Written by `validation/diffuse_light.py` with version {version(file)} of the component. Component minus measured diffuse light, W/m2: mean, and typical error (RMS).", "",
             "| Station | Quarter hours | Measured, mean | " + " | ".join(f"`{model}` mean | RMS" for model in MODELS) + " |", "|---|---:|---:|" + "---:|---:|" * len(MODELS)]
    for station, year, days in RECORDS:
        whole, diffuse, compared = quarter_hours(station, year, days)
        middle = (np.arange(len(whole)) + 0.5) * MINUTES / 1440
        _, letters, latitude, longitude, *_ = STATIONS[station]
        line = f"| {station}, {year} | {compared.sum()} | {diffuse[compared].mean():.1f} |"
        for model in MODELS:
            answer = run(file, f"diffuse_light/{letters}_{model}", {
                "terrain": str(OUTPUT / "level_ground.asc"), "targets": str(OUTPUT / "station.csv"), "latitude": latitude, "longitude": longitude, "search_distance": 20.0,
                "start_time": f"{year}-01-01 00:07:30", "end_time": f"{year}-12-31 23:52:30", "time_step": 60.0 * MINUTES, "time_substep": 60.0, "utc_offset": 0.0,
                "diffuse_model": model, "output_fields": "shortwave_diffuse",
                "shortwave_above_series": {"times": list(julian_day(f"{year}-01-01") + middle), "values": list(np.maximum(whole, 0))}})
            error = (answer["shortwave_diffuse"][:, 0] - diffuse)[compared]
            line += f" {error.mean():+.1f} | {np.sqrt((error ** 2).mean()):.1f} |"
        lines.append(line)
    publish("diffuse_light", lines)


if __name__ == "__main__":
    main()
