---
title: mtx_fibonacci_points
description: any number of almost evenly spaced points on the sphere
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_tdesign
- mtx_mincond_grid
- mtx_ambisonics_dome
- mtx_hullplot
- mtx_vbap
inlets:
  1st:
  - type: bang
    description: output the points again
  - type: float
    description: number of points \(L\)
outlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix of unit vectors, one row \(x\), \(y\), \(z\) per point
arguments:
  - type: <float>
    description: "number of points L"
draft: false
---

The points follow a spiral from the top to the bottom, and all of them represent equally large areas of the sphere. For the \(i^\mathrm{th}\) point, the height and the azimuth are

$$z_i = 1-\frac{2i-1}{L},\qquad \varphi_i = i\cdot 137.508^\circ,$$

with the golden angle as step in azimuth.

In contrast to {{< pdobj mtx_tdesign >}}, the number of points is arbitrary, but the mean value over the points is only approximately the mean value over the sphere.
This is useful to sample functions densely that are not limited to a low order, such as the gains of {{< pdobj mtx_vbap >}} in the AllRAD Ambisonic decoder, e.g. with \(L=2000\).

The matrix fits the input of {{< pdobj mtx_qhull >}} and {{< pdobj mtx_hullplot >}} (up to 180 points); for {{< pdobj mtx_vbap >}}, it needs to be transposed.
