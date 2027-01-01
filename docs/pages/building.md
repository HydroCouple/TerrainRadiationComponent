# Building from source {#building}

[TOC]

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

The Python host loads a component only if a compiler of its own major version made
it. The pinned host needs Apple Clang 21 (Xcode 26.6) on macOS and GCC 14 on Linux.

## What the build makes

The plug-in is written to `build/components/libterrainradiation-component.so`
and installs to `lib/hydrocouple/components`. Its component id is
`terrainradiation.component`.

## Tests

The tests load the plug-in as a host does. They check the sun against NREL's
solar position algorithm, the horizons against terrain with a closed-form
answer, the map coordinates against PROJ, the reflected light against the sum
of its bounces, the rock's heat balance against its closed form, and the heat
conduction against the daily wave in a deep rock.
Every file a test writes goes to `tests/output/`.

## This site

The pages are in `docs/pages`. With [Doxygen](https://www.doxygen.nl) 1.17.0:

```sh
cd docs
doxygen Doxyfile
```

The site is then in `docs/html`. GitHub builds it on every pull request, stops at any warning,
and publishes it from `main`.
