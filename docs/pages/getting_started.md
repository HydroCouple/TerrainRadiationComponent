# Getting started {#getting_started}

[TOC]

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

The plug-in is `libterrainradiation-component.so`, on macOS too. Keep it beside the
SDK library it came with.

**One SDK release per process.** A program and all the components it loads share
one HydroCoupleSDK library. They must come from the same SDK release; this version
uses 2.0.0-beta.2. HydroCoupleComposer 2, the graphical host, has no release yet.

## A first run

The example is a straight canyon, 300 m deep and 200 m wide at its floor, that runs
from south to north. One reach of river lies in it and one on the plateau beside it.
Its files are in
[docs/examples/canyon](https://github.com/HydroCouple/TerrainRadiationComponent/tree/main/docs/examples/canyon):
the terrain `canyon.asc` with its map projection `canyon.prj`, the two reaches, and the
program below.

The reaches are a table of points. Rows with one name form one line:

\include{lineno} canyon/reaches.csv

Run it with Python 3.10 or newer:

```sh
pip install hydrocouple==2.0.0b1
python run.py path/to/libterrainradiation-component.so
```

It prints, for each hour of a day in September, the height of the sun, the share of the
direct sun the canyon walls block, and the share of the plateau's shortwave that reaches
each reach:

\include canyon/expected.txt

Each row covers the hour around its time. The sun reaches the river at about 10:15 and
leaves it just after 14:30. At noon the canyon
gets slightly more than the plateau, because lit rock reflects light to it. In the shade
it still gets 7 to 20 percent, from the open part of the sky.

This run was given no weather, so it assumes a clear sky. With measured shortwave
(`shortwave_above`) the outputs in W/m2 are filled too, and with air temperature and
humidity the longwave: see [Outputs, inputs and arguments](reference.md).

\include{lineno} canyon/run.py

The same settings work in any HydroCouple host. Each argument takes its value as JSON, as
the program shows.

## Use it on a model's mesh

Replace `targets` by `mesh` and give it the model's own file, as
[Runs and elements](elements.md) describes. The results then follow the mesh: one value per
edge of a network or per face of a 2D mesh, in the file's order. Set `output_file` to get
them as a NetCDF file on that mesh.

## When it stops

The component stops with a message rather than guess. The usual ones:

| Message | What to do |
|---|---|
| `utc_offset must be given` | Give the hours the model's clock is ahead of universal time: -7 for mountain standard time |
| `the terrain's map projection is not transverse Mercator` | The sun needs each element's place on the globe. Set `latitude` and `longitude`, or project the terrain to UTM |
| `Target ... has a sample point off the terrain` | The terrain must hold every element. It should also hold the rim around them: the scan looks 10 km far |
| `Give mesh or targets, not both` | Empty one of the two |
