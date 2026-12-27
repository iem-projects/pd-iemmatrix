---
title: mtx_mincond_grid
description: point sets for spherical harmonics with small condition number
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_platonic_solids
- mtx_tdesign
- mtx_ambisonics_dome
- mtx_hullplot
- mtx_qhull
inlets:
  1st:
  - type: bang
    description: output the points again
  - type: float
    description: order \(N\)
outlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix of unit vectors, one row \(x\), \(y\), \(z\) per point
arguments:
  - type: <float>
    description: "order N: 1 to 7"
draft: false
---

{{< pdobj mtx_mincond_grid >}} outputs \((N+1)^2\) points, as many as there are spherical harmonics up to the order \(N\).
Their positions are optimized for a small condition number of the square matrix of the spherical harmonics, so that it can be inverted with little amplification of errors.

| N | points | condition number |
|---|---|---|
| 1 | 4 | 1.00 |
| 2 | 9 | 1.33 |
| 3 | 16 | 1.52 |
| 4 | 25 | 1.63 |
| 5 | 36 | 1.72 |
| 6 | 49 | 1.81 |
| 7 | 64 | 1.87 |

The points are sorted from top to bottom. The matrix fits the input of {{< pdobj mtx_qhull >}} and {{< pdobj mtx_hullplot >}}; for {{< pdobj mtx_vbap >}}, it needs to be transposed.
