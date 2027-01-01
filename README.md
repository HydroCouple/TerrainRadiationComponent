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

## Documentation

The guide is at **[www.hydrocouple.org/TerrainRadiationComponent](https://www.hydrocouple.org/TerrainRadiationComponent/)**:

- [Getting started](https://www.hydrocouple.org/TerrainRadiationComponent/getting_started.html):
  install it and run a first canyon from Python
- [Runs and elements](https://www.hydrocouple.org/TerrainRadiationComponent/elements.html)
- [Outputs, inputs and arguments](https://www.hydrocouple.org/TerrainRadiationComponent/reference.html)
- [Method](https://www.hydrocouple.org/TerrainRadiationComponent/method.html) and
  [checks against measurements](https://www.hydrocouple.org/TerrainRadiationComponent/checks.html)
- [Building from source](https://www.hydrocouple.org/TerrainRadiationComponent/building.html)

Its pages are in `docs/pages` in this repository.

## Install

Download the file for your system, Linux or macOS, from the
[releases](https://github.com/HydroCouple/TerrainRadiationComponent/releases) and unpack it
into a folder of its own. There is none for Windows yet. A HydroCouple host loads the
plug-in from that folder.

## Take part

Read [CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md).
Contributors sign the [Contributor License Agreement](CLA.md). Report security
problems as [SECURITY.md](SECURITY.md) says. The component sends nothing to anyone,
see [PRIVACY.md](PRIVACY.md). To cite it, use [CITATION.cff](CITATION.cff).

## License

MIT. See [LICENSE](LICENSE), and [NOTICE](NOTICE) for the libraries in a release file.
