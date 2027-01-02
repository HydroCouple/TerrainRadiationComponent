# The sky's longwave

Written by `validation/sky_longwave.py`. Formula minus measured longwave on clear days of September 2001, W/m2.

## Desert Rock, Nevada

26 clear days, 624 hours. Measured: 330.9 W/m2.

| `sky_longwave_model` | First number | Error, mean | RMS | First number that fits | RMS then |
|---|---:|---:|---:|---:|---:|
| `brutsaert` | 1.240 | -11.5 | 15.7 | 1.285 | 11.4 |
| `brunt` | 0.600 | -25.5 | 27.7 | 0.655 | 11.4 |
| `swinbank` | 9.370e-06 | +59.9 | 64.8 | 7.934e-06 | 20.5 |

## Page, Arizona

27 clear days, 648 hours. Measured: 318.6 W/m2.

| `sky_longwave_model` | First number | Error, mean | RMS | First number that fits | RMS then |
|---|---:|---:|---:|---:|---:|
| `brutsaert` | 1.240 | +6.5 | 18.0 | 1.215 | 16.7 |
| `brunt` | 0.600 | -18.5 | 24.5 | 0.642 | 15.9 |
| `swinbank` | 9.370e-06 | +52.1 | 56.4 | 8.053e-06 | 18.9 |
