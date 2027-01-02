# Light on a canyon floor

Written by `validation/canyon_floor.py` with version 0.5.0-beta.1 of the component. W/m2, both sensors together.

Sun or shade is right in 318 of 324 quarter hours by day.

| Rules | Shade, 171 quarter hours | RMS | Sun, 122 quarter hours | RMS | Three days |
|---|---:|---:|---:|---:|---:|
| **Measured** | **36.7** | | **943.2** | | **231.0** |
| Default, open ground from the canyon's stations | 41.0 | 13.6 | 949.6 | 27.1 | 235.8 |
| Default, open ground from Desert Rock | 29.7 | 9.7 | 992.7 | 52.6 | 241.8 |
| `erbs`, `even`, `lit_rock` (0.4.0), canyon's stations | 78.8 | 45.1 | 912.7 | 36.9 | 239.7 |
| `erbs`, `even`, `uniform` (0.3.0), canyon's stations | 94.8 | 61.7 | 947.7 | 23.4 | 253.4 |
