---
title: mtx_vbap
description: loudspeaker gains for vector-base amplitude panning (VBAP)
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_qhull
- mtx_sph2cart
- mtx_*~
inlets:
  1st:
  - type: matrix
    description: \(3\times N\) matrix with the Cartesian directions of \(N\) sources, one per column
  2nd:
  - type: matrix
    description: \(F\times 3\) matrix with the loudspeaker triplets, or pairs (\(F\times 2\)), as output by mtx_qhull
  3rd:
  - type: matrix
    description: \(3\times L\) matrix with the Cartesian directions of \(L\) loudspeakers, one per column
outlets:
  1st:
  - type: matrix
    description: \(L\times N\) matrix with the gains, one row per loudspeaker and one column per source
draft: false
---

For each source, {{< pdobj mtx_vbap >}} looks for the loudspeaker triplet that surrounds its direction,
and calculates the gains of these three loudspeakers. All other gains are zero.
The gains are normalized, so that their squares sum up to 1.

The output can be used as matrix for {{< pdobj "mtx_*~" >}}.

## Setup

1. Send the loudspeaker directions to the 3rd inlet.
2. Send them through {{< pdobj mtx_transpose >}} and {{< pdobj mtx_qhull >}} to the 2nd inlet.
3. Send the source directions to the 1st inlet.

Use {{< pdobj mtx_sph2cart >}} to get Cartesian directions from angles.

## Gaps in the loudspeaker layout

The loudspeakers must surround the listener.
Otherwise, e.g. if there are none below, some sources get no gains at all (all zero),
and others may be assigned to loudspeakers that are too far apart.
To avoid this, insert an imaginary loudspeaker into the gap, and leave out its row of the output matrix.

## Horizontal loudspeaker rings

For two-dimensional panning, use \(2\times N\) and \(2\times L\) matrices with the x and y coordinates.
The setup stays the same: {{< pdobj mtx_qhull >}} then yields the pairs of neighbouring loudspeakers.

## Reference

V. Pulkki: "Virtual Sound Source Positioning Using Vector Base Amplitude Panning",
Journal of the Audio Engineering Society 45(6), 1997.
