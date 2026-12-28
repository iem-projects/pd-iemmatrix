---
title: mtx_pandisc
description: disc to pan sources with the mouse
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_spherical_harmonics
- mtx_vbap
- mtx_cart2sph
- mtx_sph2cart
- mtx_hullplot
inlets:
  1st:
  - type: matrix
    description: \(3\times S\) matrix with the directions of \(S\) sources as Cartesian vectors, one per column
  2nd:
  - type: float
    description: number of the source to move, or 0 for the source nearest to the mouse (default)
outlets:
  1st:
  - type: matrix
    description: \(3\times S\) matrix with the directions of all \(S\) sources, only when one of them is moved with the mouse
arguments:
  - type: <float>
    description: "size in pixels, default 130"
draft: false
---

{{< pdobj mtx_pandisc >}} shows the directions of one or several sources on a disc and moves them with the mouse (requires Pd 0.56 or later).
The disc is seen from above: the zenith is in the center, the horizon at the rim, and the front is up.
Yellow dots are above the horizon, grey dots are below.

![help patch of mtx_pandisc with three numbered sources on the disc](mtx_pandisc-help.pd.svg)

Drag anywhere on the disc to move the nearest source. When dragged over the rim, it continues inwards on the other side.
A double click or alt-click moves the source to the front; on the number of a dot, only the alt-click works.
If sources lie on top of each other, choose one by its number at the second inlet.

The lengths of the vectors do not affect the picture, and they are kept when a source is moved.
Matrices at the first inlet only update the picture and are not output, so that the disc can be connected to other controls in both directions.

The output can be used directly as source directions for {{< pdobj mtx_vbap >}}.
For Ambisonic encoding, {{< pdobj mtx_cart2sph >}} and `[mtx_slice 2 1 3 end]` provide the azimuth and zenith angles for {{< pdobj mtx_spherical_harmonics >}}.
