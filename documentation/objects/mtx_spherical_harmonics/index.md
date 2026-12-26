---
title: mtx_spherical_harmonics
description: evaluate the spherical harmonics as matrix
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_circular_harmonics
- mtx_spherical_harmonics_rotator
inlets:
  1st:
  - type: matrix
    description: \(2\times L\) matrix with azimuth angles (row 1) and  zenith angles (row 2) in radians for all \(L\) directions to evaluate
outlets:
  1st:
  - type: matrix
    description: \(L\times (N+1)^2\) matrix with the spherical harmonics evaluated from zeroth to \(N^\mathrm{th}\) order using the numerical creation argument \(N\) of the object
draft: false
---
Useful for Ambisonic encoding and decoding. The object permits several different normalizations N3D (default), N3D4PI, and SN3D.

The help patch evaluates the spherical harmonics on a grid of azimuth and zenith angles
and plots the one that is selected by its index, here \(n=2\), \(m=-1\):

![help patch of mtx_spherical_harmonics with a plot of one of the spherical harmonics](mtx_spherical_harmonics-help.pd.svg)
