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

$$\sqrt{\frac{2n+1}{4\pi}}.$$

It converts the normalization `SN3D`, which is used in the AmbiX format, to the default `N3D` of {{< pdobj mtx_spherical_harmonics >}}.

To use SN3D signals with a decoder for N3D, e.g. from {{< pdobj mtx_allrad >}}, connect the decoder to the left inlet of `[mtx_.*]` and the weights to the right one: each column of the decoder is multiplied by its weight.

In iemmatrix, `N3D` is orthonormal and contains the factor \(1/\sqrt{4\pi}\). Without this factor, the normalization is called `N3D4PI`.
