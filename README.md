# TerrainRadiationComponent

A HydroCouple component that works out, from a terrain model, how much of the
sun and the sky a water surface in a canyon or under cliffs receives. It
supplies shade factors, sky view factors, and shortwave and longwave radiation
at the water surface to any model that takes them through the HydroCouple
interfaces. It knows no model: it reads the model's own mesh or pipe alignment
and the weather, and answers per element of that mesh.

This is a beta version, 0.5.0-beta.1. It covers the geometry, the shortwave, and
the longwave from the sky and from the rock, with the rock's temperature worked
out from its own heat balance, on 1D networks, 2D meshes and layered 3D meshes.

## How a run goes

1. **Prepare.** The component reads the terrain (its own file, or a raster
   another component supplies), places sample points on every element, and
   scans the horizons once. This maps the terrain to the mesh and takes most
   of the time: about 10 ms per element, so 5 minutes for a mesh of 32,000 cells.
2. **Step.** Each time step only moves the sun, the weather and the rock.
   Connected models get their values from the outputs.
3. **Or work it out ahead.** With `output_file` set, a run of the component
   alone writes the whole period to a NetCDF file (CF 1.11, UGRID 1.0) on the
   mesh it was given: the same nodes, faces and edges in the same order.

## The elements

`mesh` takes a UGRID NetCDF file or a HydroCouple mesh package, in the
terrain's map projection.

| Mesh | One value per | Notes |
|---|---|---|
| 1D network (nodes and edges) | edge | An edge follows its course where the file gives one (a CF line geometry named by the topology's `edge_geometry`), else it runs straight between its nodes. Edge names come from the variable named by `edge_id` |
| 2D mesh | face | Sampled at the centroid, or on a grid of `sample_spacing` inside a larger face |
| Layered 3D mesh (a 2D mesh with a sigma coordinate) | face | Radiation arrives at the water surface, so the values are on the faces. The eye stands at the file's surface elevation, and the layers are carried over to `output_file` |

The heights of a 2D mesh's nodes are taken for the bed and do not raise the
eye. The eye is at the highest of the target's own water level, `water_level`
and the terrain. A target's own level is a targets file's `z`, the heights of
an edge's course or nodes, a layered file's surface elevation, or a mesh
package's bed and initial depth.

`targets` gives points or lines in a CSV table instead, for a model without a
mesh file. Its lines can be written to `output_file` as the network they form;
points are not a mesh and are refused there.

## What it computes

For each target (a river link, a mesh cell, a lake column), at each time:

| Output | Unit | Meaning |
|---|---|---|
| `sky_view_factor` | - | Share of the sky dome not hidden by terrain. Fixed in time |
| `shade_factor` | - | Share of the direct beam the terrain blocks, averaged over the target's sample points and the time step |
| `direct_factor` | - | 1 - `shade_factor` |
| `diffuse_factor` | - | Share of the diffuse light that arrives: the part from round the sun with the direct beam, the rest through the open share of the sky |
| `shortwave_factor` | - | Shortwave at the water divided by the shortwave measured on open ground, all parts together |
| `shortwave_direct`, `shortwave_diffuse`, `shortwave_reflected` | W/m2 | The parts at the water surface, before the water's own reflection |
| `shortwave_incident` | W/m2 | Their sum |
| `solar_elevation`, `solar_azimuth` | degree | The sun's position at the target |
| `longwave_sky` | W/m2 | Longwave from the sky, through the open share of the view |
| `longwave_terrain` | W/m2 | Longwave from the rock the target sees, through the rest of the view |
| `longwave_incident` | W/m2 | Their sum, at the water surface, before the water's own reflection |
| `terrain_temperature` | degC | The temperature at which the rock the target sees radiates |

There are two ways to use the results, and both stay available:

- **Scaling.** A model keeps its own shortwave series, measured where nothing
  shades the instrument, and multiplies it by `shortwave_factor` (or by
  `direct_factor` and `diffuse_factor` if it splits the radiation itself).
- **Flux.** The component is given the measured series and hands on
  `shortwave_incident`, already scaled.

The measurement is always the source. The flux outputs are NaN when no
measured shortwave is given, and `shortwave_factor` then assumes a clear sky.

The longwave outputs need the air temperature, and either the humidity or a
measured sky longwave; they are NaN without. The rock's own temperature also
needs the measured shortwave.

## Arguments

| Argument | Default | Meaning |
|---|---|---|
| `terrain` | required | Elevation raster, north up, in a projected system in meters, wide enough to hold the rim: a file, or a raster item of another component |
| `mesh` | none | The model's own mesh: a UGRID file or a mesh package. Give this or `targets` |
| `targets` | none | CSV file with the header `id,x,y[,z][,width]`. Consecutive rows with one id form one target (a point or a line). `z` is the water level; `width` the water width |
| `edge_width` | 0 m | Width of the water along the edges of `mesh` |
| `water_level` | none | Height of the water surface where the mesh or the targets do not give it |
| `start_time`, `end_time` | 2000-01-01 00:00 | Run period on the model's clock |
| `time_step` | 900 s | Output step |
| `time_substep` | 300 s | Step of the sun test inside one output step |
| `utc_offset` | required | Hours from UTC to the model's clock. No default, because a wrong one shifts every shadow |
| `latitude`, `longitude` | from the terrain | Needed only when the terrain carries no transverse Mercator projection |
| `sample_spacing` | 100 m | Spacing of sample points along a line |
| `cross_samples` | 3 | Sample points across the water width |
| `azimuth_count` | 360 | Directions of the horizon scan |
| `search_distance` | 10,000 m | How far the scan looks |
| `diffuse_model` | `disc` | Split of the measured shortwave into direct and diffuse where `diffuse_above` does not give it: `disc` (Maxwell 1987) or `erbs` (Erbs et al. 1982, as Mihalevich et al. 2020) |
| `diffuse_sky` | `ring` | Where the diffuse light comes from: `ring` puts part of it round the sun, `even` spreads it over the whole sky, as Mihalevich et al. (2020) do |
| `terrain_reflection` | `lit_rock` | The light the terrain reflects to the water: `lit_rock` takes it from each rock face by the light that reaches that face; `uniform` counts all terrain as lit like open ground, as Mihalevich et al. (2020) do |
| `terrain_albedo` | 0.2 | Share of the shortwave the terrain reflects |
| `terrain_albedo_map` | none | That share by place, 0 to 1, as a raster in the terrain's map projection: a file, or a raster item of another component. `terrain_albedo` holds where it has no value. With `lit_rock` only |
| `sky_longwave_model` | `brutsaert` | Formula for the clear sky's longwave where it is not measured: `brutsaert`, `brunt` or `swinbank` |
| `sky_emissivity_coefficient` | as published | The first number of that formula, to fit it to measurements |
| `rock_temperature` | `energy_balance` | How warm the rock is: `energy_balance` works it out per rock face; `air` takes the air temperature |
| `rock_emissivity` | 0.92 | Share of a black body's longwave the rock sends out and takes up |
| `rock_conductivity` | 2.5 W/m/K | Heat conduction in the rock |
| `rock_density` | 2500 kg/m3 | |
| `rock_heat_capacity` | 800 J/kg/K | |
| `rock_air_exchange` | 5.7 W/m2/K | Heat passed between the rock and still air |
| `rock_wind_exchange` | 3.8 W/m2/K per m/s | Its growth with the wind. 0 makes the exchange the same in any wind |
| `rock_zone_size` | 0 m | Side of the squares in which elements share rock faces and their temperatures. 0 gives each element its own; a mesh of many cells should share |
| `shortwave_above_series` | none | Measured shortwave on open ground, as a time series (Julian days on the model's clock) |
| `output_folder` | none | When set, the outputs are also written there as tables, one column per target |
| `output_file` | none | When set, the outputs are written to this NetCDF file on the mesh. Its times are on the model's clock, the clock of `start_time` |
| `output_fields` | the usual | Names of the outputs to write, separated by commas. Empty: all that change in time and have values, and in the file also `sky_view_factor` |

## Inputs

All are optional and take one value for all targets or one per target, from
another model component or a time series provider.

| Input | Unit | Meaning |
|---|---|---|
| `shortwave_above` | W/m2 | Measured shortwave on open ground. A connected input wins over `shortwave_above_series` |
| `diffuse_above` | W/m2 | Its diffuse part, measured. `diffuse_model` works it out when this is not connected and where it has no value |
| `air_temperature` | degC | Air temperature at the target |
| `relative_humidity` | % | Relative humidity at the target |
| `wind_speed` | m/s | Wind along the rock. Still air when not connected |
| `cloud_cover` | 0 to 1 | Share of the sky under cloud. A clear sky when not connected |
| `longwave_above` | W/m2 | Measured longwave from the whole sky on open ground. Replaces the one worked out from air temperature, humidity and cloud |

## Method

Horizon angles are scanned from sample points on the water in a fan of
directions over the terrain, with the earth's curvature taken off. The sky
view factor is the mean of cos² of the horizon angle (Dozier and Frew 1990).
The sun's position comes from the PSA algorithm (Blanco-Muriel et al. 2001); a
point is lit when the sun stands above its horizon in the sun's direction. The
whole follows Mihalevich et al. (2020, Water Resources Research 56,
e2020WR027566).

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

With `terrain_reflection = lit_rock`, the light reflected to the water comes
from the same faces. Each face sends out its albedo's share of what it
receives: the direct beam where the sun reaches it, the diffuse light through
its own sky view, and what the other rock reflects to it, back and forth until
nothing is left. A face's albedo is the mean of `terrain_albedo_map` over the
cells that make it. This needs no weather and no measured shortwave, so
`shortwave_factor` has it in every run. With `uniform` all terrain in view
sends `terrain_albedo` of the shortwave on open ground, in the sun or not.

Not included: the air between far rock and the water, which replaces part of the
rock's longwave with its own; vegetation; and light that the water reflects to
the rock. Shadows and sky view of the rock are sampled at three cells per face.

To repeat the numbers of version 0.4.0, set `diffuse_model` to `erbs` and
`diffuse_sky` to `even`; for those of version 0.3.0, also set
`terrain_reflection` to `uniform`.

## Checked against measurements

**Light on a canyon floor.** Two sensors in the canyon of the Little Colorado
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

**The split.** Every fifth day of a year at four stations of NOAA, means of 15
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

**The sky's longwave.** Clear days of September 2001 at Desert Rock (SURFRAD)
and at Page, Arizona (from satellite, CERES), formula minus measured, W/m2:

| `sky_longwave_model` | Desert Rock | Page | First number that fits |
|---|---:|---:|---|
| `brutsaert`, 1.24 | -12 | +7 | 1.22 to 1.29 |
| `brunt`, 0.6 | -26 | -19 | 0.64 to 0.66 |
| `swinbank`, 0.937e-5 | +60 | +52 | 0.79e-5 to 0.81e-5 |

## Install

Download the file for your system from the
[releases](https://github.com/HydroCouple/TerrainRadiationComponent/releases)
and unpack it into a folder of its own. It holds the plug-in, the HydroCoupleSDK
library it was built against and the licenses. `SHA256SUMS` in the release has the
checksum.

| System | File name ends in |
|---|---|
| Linux, glibc 2.28 or newer | `linux-x86_64.zip`, `linux-arm64.zip` |
| macOS 11 or newer | `macos-arm64.zip`, `macos-x86_64.zip` |
| Windows | none yet |

A host loads the plug-in from that folder. In Python, with `pip install hydrocouple==2.0.0b1`:

```python
from hydrocouple.loader import load
component, info, library = load("libterrainradiation-component.so")
```

**One SDK release per process.** A program and all the components it loads share
one HydroCoupleSDK library. They must come from the same SDK release; this version
uses 2.0.0-beta.2. HydroCoupleComposer 2, the graphical host, has no release yet.

## Build

Needs CMake 3.24, a C++20 compiler, Python 3.10 and network access for the first
configure. `requirements.txt` names the exact releases: HydroCoupleSDK with its
headers, CMake, Ninja, and the Python host for the packing test.

```sh
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$(python -m hydrocouplesdk --prefix)"
cmake --build build
ctest --test-dir build
```

An SDK you built yourself works too, if it has GDAL and is the same release:
give its folder as `CMAKE_PREFIX_PATH`. The build stops when the release differs.

The plug-in is written to `build/components/libterrainradiation-component.so`
and installs to `lib/hydrocouple/components`. Its component id is
`terrainradiation.component`.

The tests load the plug-in as a host does. They check the sun against NREL's
solar position algorithm, the horizons against terrain with a closed-form
answer, the map coordinates against PROJ, the reflected light against the sum
of its bounces, the rock's heat balance against its closed form, and the heat
conduction against the daily wave in a deep rock.
Every file a test writes goes to `tests/output/`.

## Take part

Read [CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md).
Contributors sign the [Contributor License Agreement](CLA.md). Report security
problems as [SECURITY.md](SECURITY.md) says. The component sends nothing to anyone,
see [PRIVACY.md](PRIVACY.md). To cite it, use [CITATION.cff](CITATION.cff).

## License

MIT. See [LICENSE](LICENSE), and [NOTICE](NOTICE) for the libraries in a release file.
