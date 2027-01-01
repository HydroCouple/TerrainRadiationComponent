# Checks against measurements {#checks}

[TOC]

## Light on a canyon floor

Two sensors in the canyon of the Little Colorado
River, 19 to 21 June 2019. Sun or shade is right in 318 of 324 quarter hours. The
sunshine on open ground comes from the Grand Canyon's own weather stations,
moved half an hour because their time stamps are late, or from the SURFRAD
station Desert Rock, 380 km away. W/m2, albedo 0.2:

| Rules | Shade | Sun | Three days |
|---|---:|---:|---:|
| **Measured** | **37** | **943** | **231** |
| Default, open ground from the canyon's stations | 41 | 949 | 236 |
| Default, open ground from Desert Rock | 30 | 992 | 242 |
| `erbs`, `even`, `lit_rock` (0.4.0), canyon's stations | 79 | 912 | 240 |
| `erbs`, `even`, `uniform` (0.3.0), canyon's stations | 95 | 948 | 254 |

## Direct and diffuse light

Every fifth day of a year at four stations of NOAA, means of 15
minutes: formula minus measured diffuse light, mean and typical error (RMS),
W/m2.

| Station | `disc` | `erbs` |
|---|---:|---:|
| Desert Rock, Nevada, 2001 | +4, 44 | +20, 51 |
| Albuquerque, New Mexico, 2019 | +1, 53 | +10, 55 |
| Salt Lake City, Utah, 2019 | -15, 54 | -5, 56 |
| Goodwin Creek, Mississippi, 2019 | -2, 55 | -6, 53 |

`disc` is the better choice for clean, dry air. In hazier or more humid air the
two are about as good as each other.

## The sky's longwave

Clear days of September 2001 at Desert Rock (SURFRAD)
and at Page, Arizona (from satellite, CERES), formula minus measured, W/m2:

| `sky_longwave_model` | Desert Rock | Page | First number that fits |
|---|---:|---:|---|
| `brutsaert`, 1.24 | -12 | +7 | 1.22 to 1.29 |
| `brunt`, 0.6 | -26 | -19 | 0.64 to 0.66 |
| `swinbank`, 0.937e-5 | +60 | +52 | 0.79e-5 to 0.81e-5 |
