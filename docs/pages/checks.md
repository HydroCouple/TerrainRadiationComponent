# Checks against measurements {#checks}

[TOC]

You can repeat every table on this page. The programs, the sources of the data and the
results with more digits are in the folder
[validation](https://github.com/HydroCouple/TerrainRadiationComponent/tree/main/validation)
of the repository.

## Light on a canyon floor

Two sensors in the canyon of the Little Colorado
River, 19 to 21 June 2019. Sun or shade is right in 318 of 324 quarter hours. The
sunshine on open ground comes from the Grand Canyon's own weather stations,
moved half an hour because their time stamps are late, or from the SURFRAD
station Desert Rock, 380 km away. W/m2, albedo 0.2:

| Rules | Shade | Sun | Three days |
|---|---:|---:|---:|
| **Measured** | **37** | **943** | **231** |
| Default, open ground from the canyon's stations | 41 | 950 | 236 |
| Default, open ground from Desert Rock | 30 | 993 | 242 |
| `erbs`, `even`, `lit_rock` (0.4.0), canyon's stations | 79 | 913 | 240 |
| `erbs`, `even`, `uniform` (0.3.0), canyon's stations | 95 | 948 | 253 |

Shade and sun are the means over 171 quarter hours in the shade by day and 122 in the
sun. Those next to a change between the two are left out. Program: `canyon_floor.py`.

## Direct and diffuse light

Every fifth day of a year at four stations of NOAA, means of 15
minutes: the component's `shortwave_diffuse` on open ground minus the measured diffuse
light, mean and typical error (RMS), W/m2.

| Station | `disc` | `erbs` |
|---|---:|---:|
| Desert Rock, Nevada, 2001 | +3, 44 | +19, 52 |
| Albuquerque, New Mexico, 2019 | +1, 53 | +9, 56 |
| Salt Lake City, Utah, 2019 | -16, 54 | -6, 56 |
| Goodwin Creek, Mississippi, 2019 | -5, 55 | -7, 54 |

`disc` is the better choice for clean, dry air. In hazier or more humid air the
two are about as good as each other. Program: `diffuse_light.py`.

## The sky's longwave

Clear days of September 2001 at Desert Rock (SURFRAD)
and at Page, Arizona (from satellite, CERES), formula minus measured, W/m2:

| `sky_longwave_model` | Desert Rock | Page | First number that fits |
|---|---:|---:|---|
| `brutsaert`, 1.24 | -12 | +7 | 1.22 to 1.29 |
| `brunt`, 0.6 | -26 | -19 | 0.64 to 0.66 |
| `swinbank`, 0.937e-5 | +60 | +52 | 0.79e-5 to 0.81e-5 |

Program: `sky_longwave.py`.
