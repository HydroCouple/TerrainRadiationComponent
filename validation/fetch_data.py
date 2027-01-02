"""Downloads the public data of the checks into data/, about 65 MB, and compares them with data.sha256.

    python fetch_data.py

A file that is there and unchanged is not downloaded again. README.md lists the sources.
"""
import hashlib
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np

import diffuse_light
import sky_longwave
from shared import DATA, HERE, noaa_files

NOAA = "https://gml.noaa.gov/aftp/data/radiation/"
PAGE = {
    "page/airport_2001.gz": "https://noaa-isd-pds.s3.amazonaws.com/isd-lite/data/2001/723710-99999-2001.gz",
    "page/ceres_september_2001.csv": "https://power.larc.nasa.gov/api/temporal/hourly/point"
    "?parameters=ALLSKY_SFC_SW_DWN,ALLSKY_SFC_LW_DWN&community=RE&latitude=36.93&longitude=-111.45"
    "&start=20010901&end=20011001&time-standard=UTC&format=CSV",
}
# The copy of the tile with a date in its name stays as it is; the one under "current" does not.
TILE = ("https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/historical/n37w112/"
        "USGS_13_n37w112_20261027.tif")
# The square that holds every point within 10 km of the two sensors, UTM zone 12N, m.
WEST, SOUTH, EAST, NORTH = 422_600, 3_995_800, 443_060, 4_016_260


def digest(content):
    return hashlib.sha256(content).hexdigest()


def download(file, address, known):
    """One file; answers what is wrong with it, or nothing."""
    path = DATA / file
    if path.exists() and digest(path.read_bytes()) == known.get(file):
        return None
    try:
        with urllib.request.urlopen(address, timeout=120) as answer:
            content = answer.read()
    except OSError as problem:
        return f"{file}: {problem} ({address})"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    return None if digest(content) == known.get(file) else f"{file}: not the file the tables were made from"


def terrain(known):
    """Reads the part of the elevation tile round the sensors and puts it on a 10 m grid in UTM zone 12N."""
    import rasterio
    from rasterio.transform import from_origin
    from rasterio.warp import Resampling, reproject, transform_bounds
    from rasterio.windows import Window

    path = DATA / "terrain/little_colorado_utm12.tif"
    if path.exists():
        return None
    print("reading the terrain ...", flush=True)
    with rasterio.open(TILE) as tile:
        edges = transform_bounds("EPSG:26912", tile.crs, WEST - 200, SOUTH - 200, EAST + 200, NORTH + 200)
        window = Window(*(round(value) for value in tile.window(*edges).flatten()))
        heights = tile.read(1, window=window)
        grid = np.full(((NORTH - SOUTH) // 10, (EAST - WEST) // 10), -9999, "float32")
        reproject(heights, grid, src_transform=tile.window_transform(window), src_crs=tile.crs, src_nodata=tile.nodata,
                  dst_transform=from_origin(WEST, NORTH, 10, 10), dst_crs="EPSG:26912", dst_nodata=-9999,
                  resampling=Resampling.bilinear, tolerance=0)     # 0: every cell's place worked out exactly, not interpolated
    path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(path, "w", driver="GTiff", width=grid.shape[1], height=grid.shape[0], count=1, dtype="float32",
                       crs="EPSG:26912", transform=from_origin(WEST, NORTH, 10, 10), nodata=-9999, compress="deflate") as file:
        file.write(grid, 1)
    # The heights as the tile gives them: what GDAL makes of them may differ in the last digit.
    name = "terrain/heights_in_the_tile"
    return None if digest(heights.astype("<f4").tobytes()) == known.get(name) else f"{name}: not those the tables were made from"


def main():
    known = {}
    for line in (HERE / "data.sha256").read_text().splitlines():
        value, name = line.split(maxsplit=1)
        known[name] = value
    files = dict(PAGE)
    for station, year, days in (*diffuse_light.RECORDS, sky_longwave.DESERT_ROCK, ("Desert Rock, Nevada", 2019, range(169, 174))):
        files |= {file: NOAA + file for file in noaa_files(station, year, days)}
    print(f"{len(files)} files ...", flush=True)
    with ThreadPoolExecutor(8) as pool:
        problems = list(pool.map(lambda item: download(*item, known), files.items()))
    problems = [problem for problem in (*problems, terrain(known)) if problem]
    print("\n".join(problems) or "All data are there, and they are the ones the tables were made from.")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
