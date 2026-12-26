---
title: mtx_vbap
description: loudspeaker gains for vector-base amplitude panning (VBAP)
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_qhull
- mtx_sph2cart
- mtx_*~
inlets:
  1st:
  - type: matrix
    description: directions of \(N\) sources as Cartesian vectors, one per column; \(3\times N\) (3D) or \(2\times N\) (2D)
  2nd:
  - type: matrix
    description: directions of \(L\) loudspeakers as Cartesian unit vectors, one per column; \(3\times L\) (3D) or \(2\times L\) (2D)
outlets:
  1st:
  - type: matrix
    description: \(L\times N\) matrix with the gains, one row per loudspeaker and one column per source
draft: false
---

For each source, {{< pdobj mtx_vbap >}} finds the loudspeakers around its direction and calculates their gains:
a triplet of loudspeakers in 3D, or a pair of loudspeakers in 2D. All other gains are zero.
The gains are normalized, so that their squares sum up to 1.

The output can be used as matrix for {{< pdobj "mtx_*~" >}}.

## Setup

The steps are the same in 3D and 2D:

1. Send the loudspeaker directions to the 2nd inlet.
   Their convex hull ({{< pdobj mtx_qhull >}}) yields the triplets (3D) or the pairs of neighbouring loudspeakers (2D).
2. Send the source directions to the 1st inlet. This triggers the output.

At least 4 loudspeakers are required in 3D, and at least 3 in 2D, including imaginary ones (see below).

The help patch shows this in 3D and 2D, with the loudspeakers and sources of the examples below:

![help patch of mtx_vbap with an example in 3D and one in 2D](mtx_vbap-help.pd.svg)

## Example in 3D

Six loudspeakers: front, left, back, right, top, and bottom, with x, y, and z in the rows

$$
\begin{pmatrix}
1 & 0 & -1 & 0 & 0 & 0 \cr
0 & 1 & 0 & -1 & 0 & 0 \cr
0 & 0 & 0 & 0 & 1 & -1
\end{pmatrix}
$$

and three sources: front left, front top, and bottom

$$
\begin{pmatrix}
1 & 1 & 0 \cr
1 & 0 & 0 \cr
0 & 1 & -1
\end{pmatrix}
$$

yield the gains

$$
\begin{pmatrix}
0.707 & 0.707 & 0 \cr
0.707 & 0 & 0 \cr
0 & 0 & 0 \cr
0 & 0 & 0 \cr
0 & 0.707 & 0 \cr
0 & 0 & 1
\end{pmatrix}
$$

{{< pdobj mtx_sph2cart >}} converts angles to such vectors.

## Example in 2D

Four loudspeakers: front, left, back, and right, with x and y in the rows

$$
\begin{pmatrix}
1 & 0 & -1 & 0 \cr
0 & 1 & 0 & -1
\end{pmatrix}
$$

and three sources: front left, back left, and right

$$
\begin{pmatrix}
1 & -1 & 0 \cr
1 & 1 & -1
\end{pmatrix}
$$

yield the gains

$$
\begin{pmatrix}
0.707 & 0 & 0 \cr
0.707 & 0.707 & 0 \cr
0 & 0.707 & 0 \cr
0 & 0 & 1
\end{pmatrix}
$$

For an azimuth angle \(\varphi\), the vector is \((\cos\varphi, \sin\varphi)\).

## Gaps in the loudspeaker layout

The loudspeakers must surround the listener. Typical gaps are the missing loudspeakers below a hemisphere (3D),
or behind a frontal arc (2D). Sources may then get no gains at all (all zero),
or be assigned to loudspeakers that are too far apart.
To avoid this, insert an imaginary loudspeaker into the gap, and leave out its row of the output matrix.

## Reference

V. Pulkki: "Virtual Sound Source Positioning Using Vector Base Amplitude Panning",
Journal of the Audio Engineering Society 45(6), 1997.
