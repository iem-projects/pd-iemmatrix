---
title: mtx_hullplot
description: draw the triangles of a convex hull
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_platonic_solids
- mtx_tdesign
- mtx_mincond_grid
- mtx_ambisonics_dome
- mtx_qhull
- mtx_vbap
- mtx_plot
inlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix of points, one row \(x\), \(y\), \(z\) per point, with \(L\leq 180\)
  2nd:
  - type: matrix
    description: \(M\times 3\) matrix of triangles, each row with the row numbers of three points
  3rd:
  - type: list
    description: "azimuth and elevation of the viewer in degrees (default: 30 20)"
  - type: colors <list>
    description: eight colors from dark to bright, 000 to 999, the digits are red, green, and blue
outlets:
  1st:
  - type: list
    description: azimuth and elevation of the viewer in degrees, whenever the picture is dragged
arguments:
  - type: <float>
    description: "size in pixels (default: 300)"
draft: false
---

{{< pdobj mtx_hullplot >}} draws a convex hull from its points and triangles, with the row numbers of the points at the visible corners.
The triangles are calculated by {{< pdobj mtx_qhull >}} and need to arrive before the points, e.g. by using `[t a a]`:
the right outlet leads through {{< pdobj mtx_qhull >}} to the second inlet, and the left outlet to the first one.

![help patch of mtx_hullplot with a drawing of a loudspeaker dome with 25 numbered loudspeakers](mtx_hullplot-help.pd.svg)

The drawing is useful to check loudspeaker arrangements for {{< pdobj mtx_vbap >}}: large triangles show where imaginary loudspeakers are needed, and wrong entries stick out.

To look at it from all sides, send the azimuth and elevation of the viewer to the third inlet, or drag the picture with the mouse (requires Pd 0.56 or later).
From the front (0 0), \(x\) points to the viewer, \(y\) to the right, and \(z\) up.
Triangles facing away are hidden, which requires the hull to be convex and the corners of the triangles to be in the order given by {{< pdobj mtx_qhull >}}, and the brightness depends on the angle to the viewer.
The message `colors` changes the shading, e.g. to grey with `colors 112 223 334 445 556 667 667 778`.
The default is `colors 124 224 235 346 457 568 678 788`, from dark to light blue.
