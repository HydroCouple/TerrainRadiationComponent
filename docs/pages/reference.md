# Outputs, inputs and arguments {#reference}

[TOC]

## Outputs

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

## Two ways to use the results

Both stay available:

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

## Inputs

All are optional and take one value for all targets or one per target, from
another model component or a time series provider. Another number of values stops
the run with a message.

| Input | Unit | Meaning |
|---|---|---|
| `shortwave_above` | W/m2 | Measured shortwave on open ground. A connected input wins over `shortwave_above_series` |
| `diffuse_above` | W/m2 | Its diffuse part, measured. `diffuse_model` works it out when this is not connected and where it has no value |
| `air_temperature` | degC | Air temperature at the target |
| `relative_humidity` | % | Relative humidity at the target |
| `wind_speed` | m/s | Wind along the rock. Still air when not connected |
| `cloud_cover` | 0 to 1 | Share of the sky under cloud. A clear sky when not connected |
| `longwave_above` | W/m2 | Measured longwave from the whole sky on open ground. Replaces the one worked out from air temperature, humidity and cloud |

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
