---
title: mtx_circular_harmonics
description: evaluate the circular harmonics as matrix
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_spherical_harmonics
inlets:
  1st:
  - type: matrix
    description: \(1\times L\) matrix with azimuth angles in radians for all \(L\) directions to evaluate
  - type: nmax <float>
    description: set the maximum order \(N\), used with the next input matrix
outlets:
  1st:
  - type: matrix
    description: \(L\times (2N+1)\) matrix with the circular harmonics evaluated from zeroth to \(N^\mathrm{th}\) order using the numerical creation argument \(N\) of the object
draft: false
---
Useful for 2D Ambisonic encoding and decoding. The object permits several different normalizations N2D (default), N2D2PI, and SN2D.

The help patch plots all the circular harmonics up to the order \(N=3\) over the azimuth angle,
from \(m=-3\) (top) to \(m=3\) (bottom):

![help patch of mtx_circular_harmonics with plots of the seven circular harmonics up to third order](mtx_circular_harmonics-help.pd.svg)
