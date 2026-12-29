---
title: mtx_spherical_harmonics_rotator
description: create a rotation matrix for spherical harmonics
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_spherical_harmonics
- mtx_panmap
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

The matrix \(R\) rotates **columns** of spherical-harmonic coefficients, \(R\,c\), so that a positive angle \(\alpha\) turns the front to the left.
Directions encoded by {{< pdobj mtx_spherical_harmonics >}} are rows, and they need the transposed matrix: \(c^\mathrm{T}R^\mathrm{T}\).

The help patch rotates three directions (x, y, and z axis) that are encoded in spherical harmonics of the order \(n=7\),
and shows the result on a world map (Apian II projection, front in the center, left on the left), here before the rotation.
The numbered dots of {{< pdobj mtx_panmap >}} are the rotated axes. Dragging one of them with the mouse controls the rotation, and the angles are updated accordingly:

![help patch of mtx_spherical_harmonics_rotator with a world map of the three encoded directions](mtx_spherical_harmonics_rotator-help.pd.svg)
