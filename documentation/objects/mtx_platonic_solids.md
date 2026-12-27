---
title: mtx_platonic_solids
description: vertices of the platonic solids
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_tdesign
- mtx_mincond_grid
- mtx_ambisonics_dome
- mtx_hullplot
- mtx_qhull
inlets:
  1st:
  - type: bang
    description: output the points again
  - type: float
    description: number of points
outlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix of unit vectors, one row \(x\), \(y\), \(z\) per point
arguments:
  - type: <float>
    description: "number of points: 4, 6, 8, 12, or 20"
draft: false
---

{{< pdobj mtx_platonic_solids >}} outputs the vertices of a platonic solid as directions:

| points | solid |
|---|---|
| 4 | tetrahedron |
| 6 | octahedron |
| 8 | cube |
| 12 | icosahedron |
| 20 | dodecahedron |

The points are sorted from top to bottom. The matrix fits the input of {{< pdobj mtx_qhull >}} and {{< pdobj mtx_hullplot >}}; for {{< pdobj mtx_vbap >}}, it needs to be transposed.
