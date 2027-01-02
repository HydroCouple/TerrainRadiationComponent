"""What the checks share: the public data they use, NOAA's daily files, and a run of the component."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"          # filled by fetch_data.py, not in git
OUTPUT = HERE / "output"      # settings and tables of the runs, not in git
RESULTS = HERE / "results"    # the tables of docs/pages/checks.md, with more digits

# NOAA's stations: folder on the server, first letters of the file names, latitude, longitude,
# and the columns of the direct beam and the diffuse light, counted from 0. Each value is
# followed by a quality flag, 0 when good.
STATIONS = {
    "Desert Rock, Nevada": ("surfrad/Desert_Rock_NV", "dra", 36.624, -116.019, 12, 14),
    "Albuquerque, New Mexico": ("solrad/abq", "abq", 35.038, -106.622, 10, 12),
    "Salt Lake City, Utah": ("solrad/slc", "slc", 40.772, -111.955, 10, 12),
    "Goodwin Creek, Mississippi": ("surfrad/Goodwin_Creek_MS", "gwn", 34.250, -89.870, 12, 14),
}


def noaa_files(station, year, days):
    """The daily files of a station: their path on NOAA's server, and in DATA."""
    folder, letters, *_ = STATIONS[station]
    return [f"{folder}/{year}/{letters}{year % 100:02d}{day:03d}.dat" for day in days]


def read_noaa(station, year, days):
    """Every record of the days: minutes since the year began, in universal time, and the columns."""
    rows = np.vstack([np.loadtxt(DATA / file, skiprows=2) for file in noaa_files(station, year, days)])
    return (rows[:, 1] - 1) * 1440 + rows[:, 4] * 60 + rows[:, 5], rows


def sunlight(station, rows):
    """Shortwave on level ground and its diffuse part, W/m2; NaN where a flag is raised.

    The whole is the direct beam times the cosine of the sun's zenith, plus the diffuse light. NOAA
    advises this over the sensor for the whole, which reads low under a dry sky.
    """
    *_, beam, diffuse = STATIONS[station]
    whole = np.maximum(rows[:, beam], 0) * np.maximum(np.cos(np.radians(rows[:, 7])), 0) + rows[:, diffuse]
    good = (rows[:, beam + 1] == 0) & (rows[:, diffuse + 1] == 0)
    return np.where(good, whole, np.nan), np.where(good, rows[:, diffuse], np.nan)


def julian_day(date):
    """The Julian day of midnight on a date such as 2019-06-19."""
    return (np.datetime64(date) - np.datetime64("2000-01-01")) / np.timedelta64(1, "D") + 2451544.5


def plug_in():
    """The component file named on the command line."""
    if len(sys.argv) != 2:
        sys.exit(f"python {Path(sys.argv[0]).name} path/to/libterrainradiation-component.so")
    return sys.argv[1]


def version(file):
    """The component's version."""
    from hydrocouple.loader import load

    _, info, library = load(file)
    return info.version


def run(file, name, arguments):
    """Runs the component and returns its tables by output: a row per time, a column per element."""
    from hydrocouple.core import ArgumentInputType, ComponentStatus
    from hydrocouple.loader import load

    folder = OUTPUT / name
    folder.mkdir(parents=True, exist_ok=True)
    for old in folder.glob("*.csv"):
        old.unlink()
    arguments = {**arguments, "output_folder": str(folder)}
    settings = {key: value if isinstance(value, dict) else {"values": [value]} for key, value in arguments.items()}
    (folder / "arguments.json").write_text(json.dumps(settings, indent=1))

    component, _, library = load(file)
    known = {argument.id: argument for argument in component.arguments}
    for key, value in settings.items():
        ok, message = known[key].initialize(json.dumps(value), ArgumentInputType.JSON)
        if not ok:
            sys.exit(f"{key}: {message}")

    def check():
        if component.status in (ComponentStatus.Invalid, ComponentStatus.Failed):
            sys.exit("\n".join(error.message for error in component.errors()))

    for step in (component.initialize, component.validate, component.prepare):
        step()
        check()
    while component.status != ComponentStatus.Done:
        component.update()
        check()
    component.finish()

    tables = {}
    for path in folder.glob("*.csv"):
        with open(path) as handle:
            header, *rows = csv.reader(handle)
        if header[0] == "Datetime":
            tables[path.stem] = np.array([[float(value) for value in row[1:]] for row in rows])
    return tables


def publish(name, lines):
    """Writes a table to RESULTS and shows it."""
    RESULTS.mkdir(exist_ok=True)
    text = "\n".join(lines) + "\n"
    (RESULTS / f"{name}.md").write_text(text)
    print(text, end="")
