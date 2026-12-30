---
title: mtx_panmap
description: map of the sphere to pan sources with the mouse
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_pandisc
- mtx_image
- mtx_sph2map
- mtx_map2sph
- mtx_spherical_harmonics
- mtx_vbap
inlets:
  1st:
  - type: matrix
    description: \(3\times S\) matrix with the directions of \(S\) sources as Cartesian vectors, one per column
  2nd:
  - type: float
    description: number of the source to move, or 0 for the source nearest to the mouse (default)
  3rd:
  - type: matrix
    description: matrix with values from 0 to 1 to display as map
  - type: colormap <symbol>
    description: name of a table with the colors of the map, as in mtx_image
  - type: map <symbol>
    description: "projection of the map: mercator, mollweide, hammer, or winkel"
outlets:
  1st:
  - type: matrix
    description: \(3\times S\) matrix with the directions of all \(S\) sources, only when one of them is moved with the mouse
arguments:
  - type: <float>
    description: "width in pixels, default 361; the height is half of it, for winkel 0.61 of it, and for mercator the same"
  - type: <symbol>
    description: "projection of the map: mercator, mollweide, hammer (default), or winkel"
draft: false
---

{{< pdobj mtx_panmap >}} shows the directions of one or several sources on a map of the sphere and moves them with the mouse (requires Pd 0.56 or later).
The map has the front in the center, left on the left, and the zenith at the top. Its projection is selected by the second argument or by the message `map <name>` at the third inlet; {{< pdobj mtx_sph2map >}} describes the four projections. The grid lines are 45° apart in azimuth and 30° in zenith.

![help patch of mtx_panmap with three numbered sources and a spherical harmonic as map](mtx_panmap-help.pd.svg)

Drag anywhere on the map to move the nearest source. When dragged beyond the left or right edge, which is the direction to the back, it goes on at the same height from the opposite edge. When dragged beyond the zenith or nadir, it returns on the opposite side of the sphere. Dragging back leads to the same directions again.
A double click or alt-click moves the source to the front; on the number of a dot, only the alt-click works.
If sources lie on top of each other, choose one by its number at the second inlet.

The first inlet and the outlet work as in {{< pdobj mtx_pandisc >}}, so that one can replace the other: the lengths of the vectors are kept, and matrices at the inlet only update the picture.
There are no dots until the first matrix arrives, and `[mtx_panmap]` can be used just to display a map.

## Map

The third inlet passes its messages to {{< pdobj mtx_image >}} below the grid. The matrix must contain the values of the pixels in the selected projection:
{{< pdobj mtx_map2sph >}} with the same name provides the direction of each pixel, for which the values can be calculated, e.g. with {{< pdobj mtx_spherical_harmonics >}} or {{< pdobj mtx_vbap >}}. The subpatch `world_map` in the help patch shows how.
