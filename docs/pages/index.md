# Terrain Radiation Component

A HydroCouple component that works out, from a terrain model, how much of the sun
and the sky a water surface in a canyon or under cliffs receives. It supplies shade
factors, sky view factors, and shortwave and longwave radiation at the water surface
to any model that takes them through the HydroCouple interfaces. It knows no model:
it reads the model's own mesh or pipe alignment and the weather, and answers per
element of that mesh.

![The light and heat that reach water in a canyon. The component gives each part for each element of a mesh.](canyon_light.svg)

This is a beta version, 0.5.0-beta.1. It covers the geometry, the shortwave, and the
longwave from the sky and from the rock, with the rock's temperature worked out from
its own heat balance, on 1D networks, 2D meshes and layered 3D meshes.

## Where to start

| Page | What it holds |
|---|---|
| [Getting started](getting_started.md) | Install the component and run a first canyon from Python |
| [Runs and elements](elements.md) | What happens in a run, and how meshes, networks and tables are read |
| [Outputs, inputs and arguments](reference.md) | Every name, unit and default, and the two ways to use the results |
| [Method](method.md) | The formulas, their sources, and what is not included |
| [Checks against measurements](checks.md) | How close the results are, and which choice of formula suits which place |
| [Building from source](building.md) | Requirements, build and tests |

The C++ classes are under *Namespaces* and *Classes*, with their sources.

## Elsewhere

- [Source, releases and issues](https://github.com/HydroCouple/TerrainRadiationComponent)
- [What changed in each version](https://github.com/HydroCouple/TerrainRadiationComponent/blob/main/CHANGELOG.md)
- [Time Series Provider Component](https://www.hydrocouple.org/TimeSeriesProviderComponent/),
  which can hand this component its weather
- [HydroCoupleSDK](https://www.hydrocouple.org/HydroCoupleSDK/), which it is built with

MIT license.
