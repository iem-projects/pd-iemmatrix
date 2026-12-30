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
  - type: nmax <float>
    description: set the maximum order \(N\), used with the next input matrix
outlets:
  1st:
  - type: matrix
    description: \(L\times (N+1)^2\) matrix with the spherical harmonics evaluated from zeroth to \(N^\mathrm{th}\) order using the numerical creation argument \(N\) of the object
draft: false
---
Useful for Ambisonic encoding and decoding. The object permits several different normalizations N3D (default), N3D4PI, and SN3D.

The columns of the output are sorted by the index \(q=n^2+n+m+1\). For the three directions front, left, and up,
the input matrix is (in degrees, to be converted to radians by `[mtx_./ 57.2958]`)

$$\begin{pmatrix}
0 & 90 & 0 \cr
90 & 90 & 0
\end{pmatrix}$$

and `[mtx_spherical_harmonics 1 SN3D]` delivers one row per direction and one column per spherical harmonic:

|       | \(q=1\) | \(q=2\) | \(q=3\) | \(q=4\) |
|-------|---|---|---|---|
| \(n, m\) | \(0, 0\) | \(1, -1\) | \(1, 0\) | \(1, 1\) |
| front | 1 | 0 | 0 | 1 |
| left  | 1 | 1 | 0 | 0 |
| up    | 1 | 0 | 1 | 0 |

In first-order Ambisonics, these four columns are also known as W, Y, Z, and X.

The help patch shows the spherical harmonics on a world map (Hammer projection, front in the center, left on the left; red: positive, blue: negative). Other projections can be selected by a click.
A slider scrolls through all of them up to the order \(N=7\), and the overview contains those up to \(N=3\):

![help patch of mtx_spherical_harmonics with a world map of a single spherical harmonic and an overview of all up to third order](mtx_spherical_harmonics-help.pd.svg)
