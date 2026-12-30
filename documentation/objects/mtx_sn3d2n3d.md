---
title: mtx_sn3d2n3d
description: weights to use SN3D signals with an N3D decoder
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_allrad
- mtx_maxre
- mtx_spherical_harmonics
inlets:
  1st:
  - type: float
    description: Ambisonic order \(N\)
  - type: bang
    description: output the weights again
outlets:
  1st:
  - type: matrix
    description: \(1\times (N+1)^2\) matrix with one weight per spherical harmonic
arguments:
  - type: <float>
    description: "Ambisonic order N, the weights are output on load"
draft: false
---

All \(2n+1\) spherical harmonics of the order \(n\) get the same weight

$$\sqrt{2n+1}.$$

It converts the normalization `SN3D`, which is used in the AmbiX format, to N3D, i.e. {{< pdobj mtx_spherical_harmonics >}} with the argument `N3D4PI`.

To use SN3D signals with a decoder for N3D, e.g. from {{< pdobj mtx_allrad >}}, connect the decoder to the left inlet of `[mtx_.*]` and the weights to the right one: each column of the decoder is multiplied by its weight.

With the argument `N3D` (default), {{< pdobj mtx_spherical_harmonics >}} is orthonormal instead: its harmonics contain an additional factor \(1/\sqrt{4\pi}\), which only scales the overall level.
