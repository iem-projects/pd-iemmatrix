---
title: mtx_vbap
description: loudspeaker gains for vector-base amplitude panning (VBAP)
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_ambisonics_dome
- mtx_hullplot
- mtx_qhull
- mtx_sph2cart
- mtx_*~
inlets:
  1st:
  - type: matrix
    description: directions of \(N\) sources as Cartesian vectors, one per column; \(3\times N\) (3D) or \(2\times N\) (2D)
  2nd:
  - type: matrix
    description: directions of \(L\) loudspeakers as Cartesian vectors, one per column; \(3\times L\) (3D) or \(2\times L\) (2D); their lengths only affect the convex hull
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

1. Send the directions of the \(L\) loudspeakers to the 2nd inlet.
   Their convex hull ({{< pdobj mtx_qhull >}}) yields the triplets (3D) or the pairs of neighbouring loudspeakers (2D).
2. Send the directions of the \(N\) sources to the 1st inlet. This triggers the output.

At least \(L=4\) loudspeakers are required in 3D, and at least \(L=3\) in 2D, including imaginary ones (see below).

The help patch shows this in 3D and 2D, with the loudspeakers and sources of the examples below. In 3D, the sources can be moved with the mouse on {{< pdobj mtx_pandisc >}}:

![help patch of mtx_vbap with an example in 3D and one in 2D](mtx_vbap-help.pd.svg)

## Example in 3D

\(L=6\) loudspeakers: front, left, back, right, top, and bottom, with x, y, and z in the rows

$$
\begin{pmatrix}
1 & 0 & -1 & 0 & 0 & 0 \cr
0 & 1 & 0 & -1 & 0 & 0 \cr
0 & 0 & 0 & 0 & 1 & -1
\end{pmatrix}
$$

and \(N=2\) sources: front left, and bottom right

$$
\begin{pmatrix}
1 & 0 \cr
1 & -1 \cr
0 & -1
\end{pmatrix}
$$

yield the gains

$$
\begin{pmatrix}
0.707 & 0 \cr
0.707 & 0 \cr
0 & 0 \cr
0 & 0.707 \cr
0 & 0 \cr
0 & 0.707
\end{pmatrix}
$$

{{< pdobj mtx_sph2cart >}} converts angles to such vectors.

## Example in 2D

\(L=4\) loudspeakers: front, left, back, and right, with x and y in the rows

$$
\begin{pmatrix}
1 & 0 & -1 & 0 \cr
0 & 1 & 0 & -1
\end{pmatrix}
$$

and \(N=3\) sources: front left, back left, and right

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

## Panning functions on a world map

Each of the \(L\) rows of the output matrix is the panning function of one loudspeaker: its gain for all the source directions.
The subpatch {{< pdobj "pd panning_functions" >}} of the help patch calculates the gains for many directions at once, and a slider selects the loudspeaker to show.
The layout is {{< pdobj mtx_ambisonics_dome 3 >}}: rings of 12, 8, and 4 loudspeakers at 0°, 30°, and 60° elevation, and one at the top, as in the IEM CUBE.
A toggle adds an imaginary loudspeaker below.

The map shows loudspeaker 1, in front on the horizon, from white (gain 0) to red (gain 1), with the imaginary loudspeaker below:

![world map with the gain of one loudspeaker, which decreases to zero towards the neighbouring loudspeakers, the edges of the convex hull, and the numbers of the loudspeakers](panning_function.svg)

The front is in the center, and left is on the left (Hammer projection). The black grid lines are 45° apart in azimuth and 30° in elevation.
The green numbers are the loudspeakers (26: the imaginary one), and the blue lines are the edges of the convex hull, which divide the sphere into the loudspeaker triplets:

- At the direction of the loudspeaker, its gain is 1, and all others are 0.
- On an edge, only the two loudspeakers at its ends are active, and halfway between them, both gains are 0.707.
- Outside the triangles around the loudspeaker, its gain is 0.
- Below the horizon, the gain fades out towards the imaginary loudspeaker. Without the imaginary loudspeaker, there are no gains below the horizon at all.

## Gaps in the loudspeaker layout

The loudspeakers must surround the listener. Typical gaps are the missing loudspeakers below a hemisphere (3D),
or behind a frontal arc (2D). Sources in a gap get no gains at all (all zero) if the loudspeakers around it lie in one plane with the listener or if the listener is outside the convex hull there.
The triplets or pairs that close such a gap, e.g. the triangles below a hemisphere, are not used.
Other gaps are bridged by loudspeakers that may be too far apart.
To avoid this, insert an imaginary loudspeaker into the gap, and leave out its row of the output matrix. Of the \(L\) rows, only those of the \(L_\mathrm{real}\lt L\) real loudspeakers are left.

To find such gaps in 3D, {{< pdobj mtx_hullplot >}} draws the triangles between the loudspeakers. It takes one loudspeaker per row, i.e. the transposed matrix.

## Reference

V. Pulkki: "Virtual Sound Source Positioning Using Vector Base Amplitude Panning",
Journal of the Audio Engineering Society 45(6), 1997.
