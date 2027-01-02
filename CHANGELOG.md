# Changelog

What changed for users. The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
the versions [Semantic Versioning](https://semver.org).

## [Unreleased]

### Documentation

- The page *Method* of the guide gives every formula the component uses as a numbered
  equation, with its symbols, its source and the function that computes it.
- The folder `validation` holds the programs that make the tables of the page *Checks
  against measurements*, with the sources and checksums of their data. The table on direct
  and diffuse light now comes from the component itself, not from the library pvlib's
  version of its formulas; its means are 0.4 to 2.8 W/m2 lower.

## [0.5.0-beta.1] - 2027-01-01

The first public version. Files for Linux and macOS, on Intel and ARM processors.
Built with HydroCoupleSDK 2.0.0-beta.2. The guide is at
<https://www.hydrocouple.org/TerrainRadiationComponent/>.

### What it does

- Scans the horizon around every element of a 1D network, a 2D mesh or a layered 3D
  mesh, and gives its shade and its view of the sky.
- Splits the measured sunlight into direct and diffuse light, and gives the share or
  the amount that reaches the water, with the light that lit rock reflects.
- Gives the longwave from the sky and from the rock. The rock's temperature comes
  from its own heat balance and the heat it conducts.
- Takes the weather from other components, or from a file for the sunlight.
- Hands the results to connected models, or writes them to a NetCDF file on the
  same mesh.

### Known limits

- No file for Windows.
- Vegetation, and the air between far rock and the water, are not included.
