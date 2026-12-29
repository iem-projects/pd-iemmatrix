---
title: mtx_vbap_kernel
description: approximate average smoothing by VBAP in AllRAD
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_allrad
- mtx_legendre
- mtx_maxre
- mtx_vbap
inlets:
  1st:
  - type: float
    description: loudspeaker spacing \(\alpha\) in degrees
  - type: bang
    description: output the weights again
outlets:
  1st:
  - type: matrix
    description: \(1\times (N+1)^2\) matrix with one weight per spherical harmonic
arguments:
  - type: <float>
    description: "Ambisonic order N"
  - type: <float>
    description: "loudspeaker spacing in degrees, the weights are output on load"
draft: false
---

VBAP distributes a direction to neighboring loudspeakers. In a decoder from {{< pdobj mtx_allrad >}}, this smooths the panning function and attenuates the high orders. The smoothing differs between directions and layouts. Its average is approximated by the convolution of two spherical caps with the opening angles \(\alpha_1=1.375\,\alpha\) and \(\alpha_2=0.75\,\alpha\), where \(\alpha\) is the spacing of the loudspeakers.

All \(2n+1\) spherical harmonics of the order \(n\) get the same weight

$$w_n = \prod_{i=1}^{2}\frac{P_{n-1}(\cos\frac{\alpha_i}{2})-P_{n+1}(\cos\frac{\alpha_i}{2})}{(2n+1)\,(1-\cos\frac{\alpha_i}{2})},$$

with the Legendre polynomials \(P_n\) from {{< pdobj mtx_legendre >}} and \(P_{-1}=1\). Spacings below 2 degrees are set to 2 degrees, which has almost no effect.

To equalize the smoothing on average, connect the decoder to the left inlet of `[mtx_./]` and the weights to the right one: each column of the decoder is divided by its weight. For irregular layouts, the spacing in the densest part of the layout is a suitable value.

## Reference

F. Zotter, "Ultraspherical/Gegenbauer polynomials to unify 2D/3D Ambisonic directivity designs", 2024, https://doi.org/10.48550/arXiv.2401.00813
