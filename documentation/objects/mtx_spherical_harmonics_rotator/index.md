---
title: mtx_spherical_harmonics_rotator
description: create a rotation matrix for spherical harmonics
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_spherical_harmonics
arguments:
- type: float
  description: order \(n\) of the spherical harmonics
inlets:
  1st:
  - type: list <float> <float> <float>
    description: Euler angles \(\alpha\), \(\beta\) & \(\gamma\) (in radian) for ZYZ rotation
outlets:
  1st:
  - type: matrix
    description: \(R_{{(n+1)^2}\times{(n+1)^2}}\) rotation matrix for spherical harmonics of order \(n\)
---

Creates a 3D rotation matrix for spherical harmonics of order \(n\).


Useful for manipulating Ambisonic encoded soundfields.

The help patch rotates three directions (x, y, and z axis) that are encoded in spherical harmonics of the order \(n=7\),
and plots the result over azimuth and zenith, here before the rotation:

![help patch of mtx_spherical_harmonics_rotator with a plot of the three encoded directions](mtx_spherical_harmonics_rotator-help.pd.svg)
