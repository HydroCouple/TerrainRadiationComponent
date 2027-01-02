# The checks against measurements, to repeat

The tables of the guide's page
[Checks against measurements](https://www.hydrocouple.org/TerrainRadiationComponent/checks.html)
come from the three programs here. They download the measurements from their public
sources, run the component and write the tables into `results/`.

```sh
cd validation
python -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/python fetch_data.py
.venv/bin/python canyon_floor.py path/to/libterrainradiation-component.so
.venv/bin/python diffuse_light.py path/to/libterrainradiation-component.so
.venv/bin/python sky_longwave.py
git diff results
```

The component file is in the
[releases](https://github.com/HydroCouple/TerrainRadiationComponent/releases). The
download is about 65 MB and takes less than a minute, each program a few seconds. An
empty `git diff` means your numbers are the published ones. Another processor or
compiler may change a last digit.

| Table | Program | Result |
|---|---|---|
| Light on a canyon floor | `canyon_floor.py` | [results/canyon_floor.md](results/canyon_floor.md) |
| Direct and diffuse light | `diffuse_light.py` | [results/diffuse_light.md](results/diffuse_light.md) |
| The sky's longwave | `sky_longwave.py` | [results/sky_longwave.md](results/sky_longwave.md) |

The first two run the component. The third compares its three formulas, written out in
the program, because the component takes its weather from other components; the test
`TheSkysFormulaCanBeChosenAndFitted` holds the component to the same formulas.

## The data

`fetch_data.py` puts the public data into `data/`, which is not in git, and compares
each file with its SHA-256 in `data.sha256`. It says so if a source has changed a file
since the tables were made, on 1 January 2027.

| Data | Source | Used by |
|---|---|---|
| Sunlight, longwave, air temperature and humidity at Desert Rock, Nevada, and sunlight at Goodwin Creek, Mississippi | National Oceanic and Atmospheric Administration (NOAA), Global Monitoring Laboratory, [SURFRAD](https://gml.noaa.gov/grad/surfrad/): one file a day under `https://gml.noaa.gov/aftp/data/radiation/surfrad/` | all three |
| Sunlight at Albuquerque, New Mexico, and Salt Lake City, Utah | NOAA, Global Monitoring Laboratory, [SOLRAD](https://gml.noaa.gov/grad/solrad/): one file a day under `https://gml.noaa.gov/aftp/data/radiation/solrad/` | `diffuse_light.py` |
| Air and dew point temperature at Page airport, Arizona, 2001 | NOAA, National Centers for Environmental Information, Integrated Surface Database, ISD-Lite, station 723710 | `sky_longwave.py` |
| Sunlight and the sky's longwave over Page, September 2001 | NASA Langley Research Center, [POWER](https://power.larc.nasa.gov/), hourly, from the satellite product CERES SYN1deg, at 36.93 N, 111.45 W | `sky_longwave.py` |
| Terrain round the two sensors | U.S. Geological Survey, 3D Elevation Program, 1/3 arc-second, tile n37w112 of 27 October 2026. Only the 20 km square round the sensors is read, and put on a 10 m grid in UTM zone 12N | `canyon_floor.py` |

NOAA gives its data into the public domain (CC0 1.0), and so does the U.S. Geological
Survey; NASA's POWER data are free to use with a citation.

Two records are not on a public server. The three days that the check uses are in
`canyon_floor/`, times in Mountain Standard Time:

| File | What |
|---|---|
| `sensors_june_2019.csv` | Shortwave at two sensors on the floor of the Little Colorado River's canyon, every 15 minutes, W/m2. EAST: 36.19689 N, 111.74661 W. WEST: 36.19686 N, 111.74772 W |
| `stations_june_2019.csv` | Shortwave on open ground: the median of the Grand Canyon's weather stations, W/m2, every 15 minutes from hourly values |

Both are from the records behind Mihalevich, B. A., Neilson, B. T., Buahin, C. A.,
Yackulic, C. B., and Schmidt, J. C. (2020), Water temperature controls for regulated
canyon-bound rivers, *Water Resources Research* 56, e2020WR027566. The sensors' make,
calibration and height above the ground are not in those records.

## What to know when you read the numbers

- No open-ground record comes from above the sensors. Desert Rock lies 380 km west;
  its record stands for the canyon's on the assumption that both had the same clear air.
- The stations' median runs late: over June 2019 the middle of its days falls at 13:01,
  while the sun is highest at 12:30. The program moves it 30 minutes earlier, as fits
  hourly means whose time stamp is the end of the hour.
- Page's longwave is from a satellite, not from a sensor on the ground.
- In the guide of version 0.5.0-beta.1 the table *Direct and diffuse light* was made with
  the formulas of the library pvlib, which takes 1366 to 1370 W/m2 for the sun's strength
  above the air. Here the component itself makes it, with 1361 W/m2: the means are 0.4 to
  2.8 W/m2 lower. The terrain is now moved to the map grid without GDAL's approximation,
  which changes the canyon's numbers by up to 1 W/m2.
