# Method {#method}

[TOC]

## Horizons, sky view and sun

Horizon angles are scanned from sample points on the water in a fan of
directions over the terrain, with the earth's curvature taken off. The sky
view factor is the mean of cos² of the horizon angle (Dozier and Frew 1990).
The sun's position comes from the PSA algorithm (Blanco-Muriel et al. 2001); a
point is lit when the sun stands above its horizon in the sun's direction. The
whole follows Mihalevich et al. (2020, Water Resources Research 56,
e2020WR027566).

## Direct and diffuse light

The measured shortwave is split into direct and diffuse light by the clearness
index, the measurement over the sun's strength above the air. `disc` (Maxwell
1987) also takes the length of the sun's path through the air, as published,
without a correction for the height of the place: with the correction its typical
error was larger at all four stations it was tried on. Measured diffuse light is
better than either formula: connect `diffuse_above` where there is any.

A clear sky is brightest near the sun. With `diffuse_sky = ring`, a share of the
diffuse light equal to the direct beam over the sun's strength above the air
(Hay and Davies 1980) comes from the sun's own direction: it is shaded with the
sun, on the water and on each rock face. The rest comes evenly from the whole
sky.

The split and the ring compare the measurement with the sun at the same moment,
so the measured series must be on time. Hourly means whose time stamp is the end
of the hour are half an hour late; move them before use. On clear days the
middle of the day's light should fall on the moment the sun is highest.

## Longwave from the sky

The longwave goes beyond that paper. The sky sends its longwave through the
open share of the view; all the terrain the target sees, however far, sends
the rest. The sky's longwave is the measured one, or a formula's, with the
cloud share of Crawford and Duchon (1999). The formulas give the clear sky's
share of a black body's longwave at air temperature T (K) and vapor pressure e
(hPa):

| `sky_longwave_model` | Emissivity | First number c | |
|---|---|---:|---|
| `brutsaert` | c (e / T)^(1/7) | 1.24 | Brutsaert (1975) |
| `brunt` | c + 0.027 sqrt(e) | 0.6 | Brunt (1932) in the form of QUAL2K. With c equal to `ATM_EMISS_COEFF` it is the OpenSWMM engine's |
| `swinbank` | c T^2 | 0.937e-5 | Swinbank (1963); needs no humidity. FVQUAL's |

To see what the terrain alone changes in a model that has its own formula, give
the component that formula here (the two solvers treat clouds differently), or
the model's own sky longwave in `longwave_above`.
Published numbers differ from place to place: fit c to a measured sky longwave
where there is one.

## The rock's temperature

With `rock_temperature = energy_balance`, the terrain each target sees is
sorted into rock faces by the direction they look to (8) and their steepness
(3 bands). Each face's share of the view comes from the same horizon scan, and
the shares add up to 1 minus the sky view factor. Elements in one square of
`rock_zone_size` share their faces: the first element that sees a kind of face
makes it, and the others see it with their own shares. Three terrain cells stand
for each face; their own horizons say when the terrain hides the sun from the
face and how much sky it sees (the sloped-surface form of Dozier and Frew
1990). Each face has a column of rock, 15 layers to 10 m. Its surface takes up
the direct beam at the angle the beam meets it, diffuse and reflected
shortwave, and longwave from the sky and from the other rock; it radiates,
passes `rock_air_exchange` + `rock_wind_exchange` x wind W/m2/K to the air, and
conducts the rest into the rock. The default 5.7 + 3.8 x wind is McAdams (1954)
for a smooth plate; the urban model TEB (Masson 2000) takes 11.8 + 4.2 x wind
for walls. The rock starts at the air temperature, so a run should begin several
days before its results are used.

## Light the rock reflects

With `terrain_reflection = lit_rock`, the light reflected to the water comes
from the same faces. Each face sends out its albedo's share of what it
receives: the direct beam where the sun reaches it, the diffuse light through
its own sky view, and what the other rock reflects to it, back and forth until
nothing is left. A face's albedo is the mean of `terrain_albedo_map` over the
cells that make it. This needs no weather and no measured shortwave, so
`shortwave_factor` has it in every run. With `uniform` all terrain in view
sends `terrain_albedo` of the shortwave on open ground, in the sun or not.

## Not included

Not included: the air between far rock and the water, which replaces part of the
rock's longwave with its own; vegetation; and light that the water reflects to
the rock. Shadows and sky view of the rock are sampled at three cells per face.

## Earlier versions

To repeat the numbers of version 0.4.0, set `diffuse_model` to `erbs` and
`diffuse_sky` to `even`; for those of version 0.3.0, also set
`terrain_reflection` to `uniform`.

## References

- Blanco-Muriel, M., Alarcón-Padilla, D. C., López-Moratalla, T., and Lara-Coira, M. (2001).
  Computing the solar vector. *Solar Energy* 70, 431-441.
- Brunt, D. (1932). Notes on radiation in the atmosphere. *Quarterly Journal of the Royal
  Meteorological Society* 58, 389-420.
- Brutsaert, W. (1975). On a derivable formula for long-wave radiation from clear skies. *Water
  Resources Research* 11, 742-744.
- Crawford, T. M., and Duchon, C. E. (1999). An improved parameterization for estimating effective
  atmospheric emissivity for use in calculating daytime downwelling longwave radiation. *Journal of
  Applied Meteorology* 38, 474-480.
- Dozier, J., and Frew, J. (1990). Rapid calculation of terrain parameters for radiation modeling
  from digital elevation data. *IEEE Transactions on Geoscience and Remote Sensing* 28, 963-969.
- Erbs, D. G., Klein, S. A., and Duffie, J. A. (1982). Estimation of the diffuse radiation fraction
  for hourly, daily and monthly-average global radiation. *Solar Energy* 28, 293-302.
- Hay, J. E., and Davies, J. A. (1980). Calculation of the solar radiation incident on an inclined
  surface. *Proceedings of the First Canadian Solar Radiation Data Workshop*, 59-72.
- Masson, V. (2000). A physically-based scheme for the urban energy budget in atmospheric models.
  *Boundary-Layer Meteorology* 94, 357-397.
- Maxwell, E. L. (1987). *A quasi-physical model for converting hourly global horizontal to direct
  normal insolation*. SERI/TR-215-3087, Solar Energy Research Institute.
- McAdams, W. H. (1954). *Heat Transmission*, third edition. McGraw-Hill.
- Mihalevich, B. A., Neilson, B. T., Buahin, C. A., Yackulic, C. B., and Schmidt, J. C. (2020). Water
  temperature controls for regulated canyon-bound rivers. *Water Resources Research* 56, e2020WR027566.
- Swinbank, W. C. (1963). Long-wave radiation from clear skies. *Quarterly Journal of the Royal
  Meteorological Society* 89, 339-348.
