# Method {#method}

[TOC]

This page gives the formulas as the component computes them, in the order it uses them.
Each section names the function that holds them. Angles are in degrees in the text and
in radians in the formulas unless a formula says otherwise.

| Symbol | Unit | Meaning |
|---|---|---|
| \f$G\f$ | W/m2 | Shortwave measured on open ground |
| \f$M,\ N\f$ | - | Sample points of the target; directions of the scan, `azimuth_count` |
| \f$h\f$ | rad | Angle of the terrain's horizon above level |
| \f$V,\ v_j\f$ | - | Sky view factor of the target, and of rock face \f$j\f$ |
| \f$W_j\f$ | - | Share of the target's view that rock face \f$j\f$ fills |
| \f$\beta,\ \theta\f$ | rad | Elevation of the sun; its distance from the zenith, \f$\theta = \pi/2 - \beta\f$ |
| \f$K\f$ | - | Clearness index |
| \f$d\f$ | - | Share of \f$G\f$ that is diffuse |
| \f$r\f$ | - | Share of the diffuse light that comes from round the sun |
| \f$a_j\f$ | - | Albedo of rock face \f$j\f$ |
| \f$\varepsilon\f$ | - | Emissivity of the rock, `rock_emissivity` |
| \f$\sigma\f$ | W/m2/K4 | Stefan-Boltzmann constant, 5.670374419e-8 |
| \f$T_a,\ T_j\f$ | K | Temperature of the air; of the surface of rock face \f$j\f$ |

## Horizons and sky view

From each sample point on the water the scan walks over the terrain in \f$N\f$ directions
\f$\alpha_k = 2\pi k/N\f$, clockwise from the map's north, one cell size \f$\Delta\f$ at a
time, up to `search_distance` \f$L\f$. The horizon is the steepest line to the ground,
with the drop of the earth's surface, radius \f$R\f$ = 6,371,008.8 m, taken off:

\f[
\begin{aligned}
\tan h_{ik} &= \max\left(0,\ \max_n \frac{z_n - z_i - s_n^2/(2R)}{s_n}\right), \qquad s_n = n\Delta \le L \\
z_n &= z(x_i + s_n \sin\alpha_k,\ y_i + s_n \cos\alpha_k)
\end{aligned}
\tag{1}
\f]

The height \f$z\f$ is interpolated between the four nearest cell centers. The eye
\f$z_i\f$ is at the highest of the water surface of the target, `water_level` and the
terrain at the point. The sky view factor is the share of an even sky's light that
reaches a level surface (Dozier and Frew 1990):

\f[
V = \frac{1}{MN} \sum_{i=1}^{M} \sum_{k=1}^{N} \cos^2 h_{ik}
\tag{2}
\f]

In the code: `scan()`.

## The sun's position

The PSA algorithm (Blanco-Muriel et al. 2001) gives the sun's ecliptic longitude
\f$\lambda\f$ and the tilt \f$\epsilon\f$ of the earth's axis from the days \f$n\f$ since
noon of 1 January 2000, universal time:

\f[
\begin{aligned}
\Omega &= 2.1429 - 0.0010394594\,n \\
\ell &= 4.8950630 + 0.017202791698\,n \\
g &= 6.2400600 + 0.0172019699\,n \\
\lambda &= \ell + 0.03341607 \sin g + 0.00034894 \sin 2g \\
&\quad - 0.0001134 - 0.0000203 \sin\Omega \\
\epsilon &= 0.4090928 - 6.2140\times10^{-9}\,n + 0.0000396 \cos\Omega
\end{aligned}
\tag{3}
\f]

From them follow the declination \f$\delta\f$, the right ascension \f$\alpha_s\f$ and,
with the hours \f$H\f$ since midnight and the longitude \f$\Lambda\f$ (east positive),
the hour angle \f$\omega\f$:

\f[
\begin{aligned}
\sin\delta &= \sin\epsilon \sin\lambda, \qquad
\tan\alpha_s = \frac{\cos\epsilon \sin\lambda}{\cos\lambda} \\
\omega &= \frac{\pi}{180}\,15\,(6.6974243242 + 0.0657098283\,n + H) + \Lambda - \alpha_s
\end{aligned}
\tag{4}
\f]

At latitude \f$\varphi\f$ the sun's distance from the zenith \f$\theta\f$ and its
direction \f$A\f$, from true north through east, are:

\f[
\begin{aligned}
\cos\theta_0 &= \cos\varphi \cos\omega \cos\delta + \sin\delta \sin\varphi, \qquad
\theta = \theta_0 + \frac{6371.01}{149597890} \sin\theta_0 \\
\tan A &= \frac{-\sin\omega}{\tan\delta \cos\varphi - \sin\varphi \cos\omega}
\end{aligned}
\tag{5}
\f]

The bending of the light by the air is left out. It lifts the sun by about half a degree
at the horizon and by almost nothing above 10 degrees. The sun's strength above the air,
on a surface that faces it, is

\f[
I_0 = 1361\,(1 + 0.0334 \cos g) \quad \mathrm{W/m^2}
\tag{6}
\f]

The scan runs in the map's directions. The angle between true north and the map's north
at the target is taken off \f$A\f$; it comes from the terrain's transverse Mercator
projection (Krüger's series). In the code: `sunPosition()`, `TransverseMercator`.

## Shade

A time step \f$\Delta t\f$, centered on the time of the output, is cut into \f$P\f$ equal
parts no longer than `time_substep`, and the sun is placed at the middle of each part
\f$p\f$. A sample point is lit when the sun stands above the horizon between the two
nearest scan directions, \f$w\f$ being the sun's place between them:

\f[
\tan\beta_p > (1 - w) \tan h_{ik} + w \tan h_{i,k+1}
\tag{7}
\f]

With \f$m_p\f$ lit points in part \f$p\f$, the share of the direct beam that arrives is
weighted with the sun's height, over the parts with the sun above the horizon:

\f[
f_b = \frac{\sum_p \sin\beta_p \, m_p / M}{\sum_p \sin\beta_p}, \qquad
\bar{s} = \frac{1}{P} \sum_p \sin\beta_p
\tag{8}
\f]

`direct_factor` is \f$f_b\f$, `shade_factor` is \f$1 - f_b\f$. In the code: `lightOn()`,
`clears()`.

## Direct and diffuse light

The split follows the clearness index, the measured shortwave over the sun's strength
above the air on a level surface:

\f[
K = \frac{G}{I_0 \, \bar{s}}
\tag{9}
\f]

Without measured shortwave \f$K\f$ = 0.75, a clear sky. With \f$\bar{s}\f$ below 0.01
all light counts as diffuse.

**`disc`** (Maxwell 1987) also takes the length of the beam's path through the air
\f$m\f$ (Kasten 1966), here with \f$\theta\f$ in degrees and
\f$\cos\theta = \bar{s}\f$, and \f$k = \min(K, 1)\f$:

\f[
\begin{aligned}
m &= \min\left(\frac{1}{\cos\theta + 0.15\,(93.885 - \theta)^{-1.253}},\ 12\right) \\
K_c &= 0.866 - 0.122\,m + 0.0121\,m^2 - 0.000653\,m^3 + 0.000014\,m^4 \\
d &= 1 - \frac{K_c - (a + b\,e^{c\,m})}{K}, \qquad 0 \le d \le 1
\end{aligned}
\tag{10}
\f]

| | \f$k \le 0.6\f$ | \f$k > 0.6\f$ |
|---|---|---|
| \f$a\f$ | \f$0.512 - 1.56k + 2.286k^2 - 2.222k^3\f$ | \f$-5.743 + 21.77k - 27.49k^2 + 11.56k^3\f$ |
| \f$b\f$ | \f$0.37 + 0.962k\f$ | \f$41.4 - 118.5k + 66.05k^2 + 31.9k^3\f$ |
| \f$c\f$ | \f$-0.28 + 0.932k - 2.048k^2\f$ | \f$-47.01 + 184.2k - 222k^2 + 73.81k^3\f$ |

The path is as published, without a correction for the height of the place: with the
correction the typical error was larger at all four stations it was tried on.

**`erbs`** (Erbs et al. 1982):

\f[
\begin{aligned}
d &= \begin{cases}
1 - 0.09K & K \le 0.22 \\
q(K) & 0.22 < K \le 0.80 \\
0.165 & K > 0.80
\end{cases} \\
q(K) &= 0.9511 - 0.1604K + 4.388K^2 - 16.638K^3 + 12.336K^4
\end{aligned}
\tag{11}
\f]

Measured diffuse light is better than either formula: where the input `diffuse_above` has
a value \f$D\f$, \f$d = D/G\f$, held between 0 and 1.

A clear sky is brightest near the sun. With `diffuse_sky = ring`, the share \f$r\f$ of the
diffuse light comes from the sun's own direction. It is the direct beam over the sun's
strength above the air (Hay and Davies 1980):

\f[
r = \min(1 - d,\ 1/K)\,K
\tag{12}
\f]

This part is shaded with the sun, on the water and on each rock face. The rest comes
evenly from the whole sky. With `even`, \f$r = 0\f$. The share of the diffuse light that
arrives, `diffuse_factor`, is

\f[
f_d = r f_b + (1 - r) V
\tag{13}
\f]

The split and the ring compare the measurement with the sun at the same moment, so the
measured series must be on time. Hourly means whose time stamp is the end of the hour are
half an hour late; move them before use. On clear days the middle of the day's light
should fall on the moment the sun is highest.

In the code: `discDiffuseShare()`, `erbsDiffuseShare()`, `lightOn()`.

## Shortwave at the water

The three parts add up to `shortwave_factor` \f$F\f$; times \f$G\f$ they are the
outputs in W/m2, before the water's own reflection:

\f[
F = \underbrace{(1 - d) f_b}_{\text{direct}} + \underbrace{d f_d}_{\text{diffuse}} +
\underbrace{\rho}_{\text{reflected}}, \qquad
\texttt{shortwave_incident} = G F
\tag{14}
\f]

With `terrain_reflection = uniform`, all terrain in view sends `terrain_albedo` \f$a\f$ of
the shortwave on open ground, in the sun or not: \f$\rho = a (1 - V)\f$. With `lit_rock`,
\f$\rho\f$ comes from the rock faces, equation (20). In the code: `compute()`.

## The rock the water sees

Each time the horizon of the scan rises, from \f$h\f$ to \f$h'\f$, the cell that raises it
is seen from the water. It fills the share

\f[
\Delta W = \frac{\sin^2 h' - \sin^2 h}{MN}, \qquad \sum \Delta W = 1 - V
\tag{15}
\f]

of the view. The cells are sorted into rock faces: 8 directions they look to, and 3
bands of steepness of 30 degrees each. Both come from the cell's normal

\f[
\mathbf{n} = \frac{(-\partial z/\partial x,\ -\partial z/\partial y,\ 1)}
{\sqrt{(\partial z/\partial x)^2 + (\partial z/\partial y)^2 + 1}}
\tag{16}
\f]

with central differences over one cell to each side. \f$W_j\f$ is the sum of
\f$\Delta W\f$ over the cells of face \f$j\f$. The face's albedo \f$a_j\f$ is the mean of
`terrain_albedo_map` over them, weighted with \f$\Delta W\f$, or `terrain_albedo`.

Three cells stand for each face, those at the middle of equal thirds of its share. Each
has its own horizon \f$h_k\f$ in 72 directions. On a face of slope \f$S\f$ that looks
towards \f$A_f\f$, the sky ends at the terrain or at the face's own plane, whichever
stands higher, and leaves the angle \f$\eta_k\f$ open below the zenith (Dozier and Frew
1990):

\f[
\begin{aligned}
\eta_k &= \frac{\pi}{2} - \max\bigl(h_k,\ \arctan(-\tan S \cos(\alpha_k - A_f))\bigr) \\
v &= \frac{1}{72} \sum_k \bigl[\cos S \sin^2\eta_k +
\sin S \cos(\alpha_k - A_f)\,(\eta_k - \sin\eta_k \cos\eta_k)\bigr]
\end{aligned}
\tag{17}
\f]

\f$v_j\f$ is the mean over the three cells. Targets in one square of `rock_zone_size`
share their faces: the first target that sees a kind of face makes it, and the others see
it with their own \f$W_j\f$. In the code: `sortIntoFaces()`, `scanPatch()`,
`facingSkyView()`.

## Light the rock reflects

On a surface that faces the sun, the beam with the light from round the sun has the
strength \f$b\,G\f$. Face \f$j\f$ receives it at the angle it meets the face, where the
terrain lets the sun through, and the rest of the diffuse light through its own sky view.
Per W/m2 of \f$G\f$ that is

\f[
b = \frac{\min(1 - d,\ 1/K) + d r}{\bar{s}}, \quad
e_j = b\,\overline{\max(0,\ \mathbf{n} \cdot \mathbf{s}_p)\,\chi_p} + d (1 - r)\,v_j
\tag{18}
\f]

where \f$\mathbf{s}_p\f$ points to the sun, \f$\chi_p\f$ is 1 when the sun clears the
cell's horizon and 0 otherwise, and the bar is the mean over the parts of the time step
and the three cells. What the rock in view sends out on average, \f$Q\f$, counts the
light that goes back and forth between the faces until nothing is left. It solves
\f$Q = \sum_j W_j a_j [e_j + (1 - v_j) Q] / \sum_j W_j\f$:

\f[
Q = \frac{\sum_j W_j a_j e_j}{\sum_j W_j - \sum_j W_j a_j (1 - v_j)}
\tag{19}
\f]

The light that reaches the water from the rock is then

\f[
\rho = \sum_j W_j a_j \left[e_j + (1 - v_j)\,Q\right]
\tag{20}
\f]

This needs no weather and no measured shortwave, so `shortwave_factor` has it in every
run. In the code: `lightRock()`, `reflectedTo()`.

## Longwave

The sky's longwave on open ground, \f$L\f$, is the input `longwave_above`, or a
formula's for a clear sky, with the share \f$c\f$ of the sky under cloud sending as a
black body at air temperature (Crawford and Duchon 1999):

\f[
L = \left[c + (1 - c)\,\varepsilon_s\right] \sigma T_a^4, \qquad
e = \frac{RH}{100}\,6.112 \exp\left(\frac{17.62\,t}{243.12 + t}\right)
\tag{21}
\f]

with the vapor pressure \f$e\f$ in hPa from the relative humidity \f$RH\f$ in percent and
the air temperature \f$t\f$ in degC. `sky_longwave_model` chooses \f$\varepsilon_s\f$:

| `sky_longwave_model` | \f$\varepsilon_s\f$ | First number \f$c_1\f$ | |
|---|---|---:|---|
| `brutsaert` | \f$c_1 (e/T_a)^{1/7}\f$ | 1.24 | Brutsaert (1975) |
| `brunt` | \f$c_1 + 0.027\sqrt{e}\f$ | 0.6 | Brunt (1932) in the form of QUAL2K. With \f$c_1\f$ equal to `ATM_EMISS_COEFF` it is the OpenSWMM engine's |
| `swinbank` | \f$c_1 T_a^2\f$ | 0.937e-5 | Swinbank (1963); needs no humidity. FVQUAL's |

Published numbers differ from place to place: fit \f$c_1\f$,
`sky_emissivity_coefficient`, to a measured sky longwave where there is one. To see what
the terrain alone changes in a model that has its own formula, give the component that
formula here (the two solvers treat clouds differently), or the model's own sky longwave
in `longwave_above`.

The sky sends \f$L\f$ through the open share of the view. All the terrain the target
sees, however far, sends the rest. The rock also reflects what it does not take up of the
longwave that reaches it, from the sky and from other rock. \f$B\f$ is the mean of
\f$\sigma T_j^4\f$ over the rock in view:

\f[
\begin{aligned}
\texttt{longwave_sky} &= V L, \qquad B = \frac{\sum_j W_j \sigma T_j^4}{\sum_j W_j} \\
\texttt{longwave_terrain} &= \sum_j W_j \left[\varepsilon \sigma T_j^4 +
(1 - \varepsilon)\bigl(v_j L + (1 - v_j) B\bigr)\right]
\end{aligned}
\tag{22}
\f]

`terrain_temperature` is \f$(B/\sigma)^{1/4}\f$. With `rock_temperature = air` the rock is
at air temperature and reflects nothing: `longwave_terrain` is
\f$(1 - V)\,\varepsilon \sigma T_a^4\f$. In the code: `skyGlow()`, `rockGlow()`,
`compute()`.

## The rock's temperature

With `rock_temperature = energy_balance`, each face has a column of rock. Its surface
takes up shortwave and longwave,

\f[
R_j = (1 - a_j)\,G\left[e_j + (1 - v_j)\,Q\right] +
\varepsilon\left[v_j L + (1 - v_j) B\right]
\tag{23}
\f]

and has no heat of its own. What it takes up, less what it radiates and passes to the
air, goes into the rock. \f$T_s\f$ is the surface, \f$T_1\f$ the first layer,
\f$\Delta z_1\f$ that layer's thickness, \f$\kappa\f$ the `rock_conductivity` and
\f$u\f$ the wind speed:

\f[
R_j = \varepsilon \sigma T_s^4 + (h_0 + h_1 u)(T_s - T_a) +
\frac{2\kappa}{\Delta z_1}(T_s - T_1)
\tag{24}
\f]

\f$h_0\f$ and \f$h_1\f$ are `rock_air_exchange` and `rock_wind_exchange`. Their default,
\f$5.7 + 3.8u\f$ W/m2/K, is McAdams (1954) for a smooth plate; the urban model TEB (Masson
2000) takes \f$11.8 + 4.2u\f$ for walls. \f$T_s^4\f$ is taken as a straight line about the
surface's last temperature. Below the surface heat is conducted,

\f[
\rho_r c_r \frac{\partial T}{\partial t} = \kappa \frac{\partial^2 T}{\partial z^2}, \qquad
\frac{\partial T}{\partial z} = 0 \ \text{ at 10 m}
\tag{25}
\f]

with `rock_density` \f$\rho_r\f$ and `rock_heat_capacity` \f$c_r\f$. The rock has 15
layers. The first is 0.02 m thick and each is 1.431 times as thick as the one above it. For
layer \f$i\f$, from the time \f$n\f$ to \f$n+1\f$:

\f[
\rho_r c_r \Delta z_i \frac{T_i^{n+1} - T_i^n}{\Delta t} = q_{i-1} - q_i, \qquad
q_i = \frac{2\kappa\,(T_i^{n+1} - T_{i+1}^{n+1})}{\Delta z_i + \Delta z_{i+1}}
\tag{26}
\f]

where \f$q_0\f$ is the last term of equation (24) and \f$q_{15} = 0\f$. All layers and the
surface are solved together for the end of the step, so a long step stays stable. \f$B\f$
in equation (23) is that of the last step. The rock starts at the air temperature, so a run
should begin several days before its results are used. A gap in the weather leaves the
rock as it was. In the code: `heatRock()`, `warm()`, `rockLayers()`.

## Where the formulas come from

Horizons, sky view, shade and the split with `erbs` and `even` follow Mihalevich et al.
(2020), who took the rock at air temperature and counted only the terrain near the shore
for the longwave. The component goes beyond that paper with the ring round the
sun, the light from lit rock, the longwave of all the terrain in view, and the rock's own
temperature. How close the results come to measurements is under
[Checks against measurements](checks.md).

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
- Kasten, F. (1966). A new table and approximation formula for the relative optical air mass.
  *Archiv für Meteorologie, Geophysik und Bioklimatologie, Serie B* 14, 206-223.
- Masson, V. (2000). A physically-based scheme for the urban energy budget in atmospheric models.
  *Boundary-Layer Meteorology* 94, 357-397.
- Maxwell, E. L. (1987). *A quasi-physical model for converting hourly global horizontal to direct
  normal insolation*. SERI/TR-215-3087, Solar Energy Research Institute.
- McAdams, W. H. (1954). *Heat Transmission*, third edition. McGraw-Hill.
- Mihalevich, B. A., Neilson, B. T., Buahin, C. A., Yackulic, C. B., and Schmidt, J. C. (2020). Water
  temperature controls for regulated canyon-bound rivers. *Water Resources Research* 56, e2020WR027566.
- Swinbank, W. C. (1963). Long-wave radiation from clear skies. *Quarterly Journal of the Royal
  Meteorological Society* 89, 339-348.
