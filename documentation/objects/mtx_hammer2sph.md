---
title: mtx_hammer2sph
description: convert the Hammer projection to azimuth and zenith
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_sph2hammer
- mtx_cart2sph
inlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing x (row 1) and y (row 2) of \(S\) points of the map, from -1 to 1
outlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing azimuth (row 1) and zenith (row 2) of \(S\) directions in radians
draft: false
---

This is the inverse of {{< pdobj mtx_sph2hammer >}}. Points outside of the map, \(x^2+y^2>1\), are moved to its edge.

It tells which direction each pixel of a map shows: `[mtx_linspace]` and `[mtx_meshgrid]` create the coordinates of the pixels, and the resulting directions can be used in {{< pdobj mtx_spherical_harmonics >}} or {{< pdobj mtx_vbap >}}. {{< pdobj mtx_image >}} displays the result, as shown in the help patch.
