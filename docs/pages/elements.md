# Runs and elements {#elements}

[TOC]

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
