---
title: mtx_tdesign
description: spherical t-designs
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_platonic_solids
- mtx_fibonacci_points
- mtx_mincond_grid
- mtx_ambisonics_dome
- mtx_hullplot
- mtx_qhull
inlets:
  1st:
  - type: bang
    description: output the points again
  - type: float
    description: degree \(t\)
outlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix of unit vectors, one row \(x\), \(y\), \(z\) per point
arguments:
  - type: <float>
    description: "degree t: 2, 3, 5, 7, 9, 11, 13, 15, or 18 (not the number of points)"
draft: false
---

The mean value over the points of a spherical t-design equals the mean value over the entire sphere, for all spherical harmonics up to the degree \(t\).

| t | points | symmetry |
|---|---|---|
| 2 | 4 | tetrahedron |
| 3 | 6 | octahedron |
| 5 | 12 | icosahedron |
| 7 | 24 | octahedral rotations (McLaren) |
| 9 | 48 | octahedral rotations |
| 11 | 70 | fivefold rotation |
| 13 | 94 | inversion |
| 15 | 120 | octahedral rotations |
| 18 | 180 | tetrahedral rotations |

The point sets from \(t=9\) on are Chebyshev-type quadratures by [Manuel Gräf](https://www-user.tu-chemnitz.de/~potts/workgroup/graef/quadrature/) (Efficient Algorithms for the Computation of Optimal Quadrature Points on Riemannian Manifolds, PhD thesis, Chemnitz University of Technology, 2013). His website provides further ones.

With \(t\geq 2N\), the spherical harmonics up to the order \(N\) are orthogonal on the points.

The points are sorted from top to bottom. The matrix fits the input of {{< pdobj mtx_qhull >}} and {{< pdobj mtx_hullplot >}}; for {{< pdobj mtx_vbap >}}, it needs to be transposed.
