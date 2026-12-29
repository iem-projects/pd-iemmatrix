---
title: mtx_maxre
description: max-rE weights for Ambisonic decoding
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_allrad
- mtx_legendre
- mtx_spherical_harmonics
- mtx_vbap_kernel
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

$$a_n = P_n\!\left(\cos\frac{137.9^\circ}{N+1.51}\right),$$

with the Legendre polynomials \(P_n\) from {{< pdobj mtx_legendre >}}. The weights reduce the side lobes and concentrate the energy around the panning direction.

To apply them to a basic decoder, e.g. from {{< pdobj mtx_allrad >}}, connect the decoder to the left inlet of `[mtx_.*]` and the weights to the right one: each column of the decoder is multiplied by its weight.
