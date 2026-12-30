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
  - type: landmarks <matrix>
    description: \(3\times L\) matrix with \(L\) directions as Cartesian vectors, one per column, to be numbered on the map
  - type: landmarks <float>
    description: 0 hides and 1 shows the numbers
  - type: landmarks color <float> <float>
    description: color of the numbers and, optionally, of labels behind them, 0 for no labels (default)
  - type: landmarks triangles <matrix>
    description: \(T\times 3\) matrix with the numbers of three landmarks per triangle, whose edges are to be drawn
  - type: landmarks triangles <float>
    description: 0 hides and 1 shows the triangles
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

## Landmarks

The message `landmarks matrix 3 L ...` at the third inlet writes the numbers 1 to \(L\) at the given directions, e.g. those of loudspeakers. The numbers follow when another projection is selected, and they cannot be moved with the mouse. To make the message from a matrix, use `[list prepend landmarks]` and `[list trim]`.

The message `landmarks color` adapts the numbers to the colors of the map. The colors are given as three digits from 0 to 9 for red, green, and blue, e.g. 990 for yellow. By default, there is no label behind the numbers, so that the map remains visible; `landmarks color 141 999` writes dark green numbers on white labels. `landmarks 0` hides the numbers, and `landmarks 1` shows them again.

The message `landmarks triangles matrix T 3 ...` draws triangles between the landmarks as blue lines on great circles, leaving out the numbers. The matrix contains three numbers of landmarks per row, as in the output of {{< pdobj mtx_qhull >}}, so that the convex hull of a loudspeaker layout can be shown. Send the landmarks first and then the triangles. `landmarks triangles 0` hides the lines, and `landmarks triangles 1` shows them again.
The subpatch `hull_lines` in the help patches of {{< pdobj mtx_vbap >}} and {{< pdobj mtx_allrad >}} shows how.

## Map

The third inlet passes matrices and the message `colormap` to {{< pdobj mtx_image >}} below the grid. The matrix must contain the values of the pixels in the selected projection:
{{< pdobj mtx_map2sph >}} with the same name provides the direction of each pixel, for which the values can be calculated, e.g. with {{< pdobj mtx_spherical_harmonics >}} or {{< pdobj mtx_vbap >}}. The subpatch `world_map` in the help patch shows how.
