---
title: mtx_ambisonics_dome
description: loudspeaker domes for Ambisonics
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_platonic_solids
- mtx_tdesign
- mtx_mincond_grid
- mtx_hullplot
- mtx_qhull
- mtx_vbap
inlets:
  1st:
  - type: bang
    description: output the points again
  - type: float
    description: number of rings \(K\)
outlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix of unit vectors, one row \(x\), \(y\), \(z\) per point
arguments:
  - type: <float>
    description: "number of rings K: 1 to 5"
draft: false
---

{{< pdobj mtx_ambisonics_dome >}} outputs the directions of a hemispherical loudspeaker arrangement as proposed by Matthias Frank:
a loudspeaker at the zenith and \(K\) rings of 4, 8, 12... loudspeakers, at equal steps in elevation down to the horizon.

| K | loudspeakers | elevation in degrees |
|---|---|---|
| 1 | 1+4 = 5 | 90, 0 |
| 2 | 1+4+8 = 13 | 90, 45, 0 |
| 3 | 1+4+8+12 = 25 | 90, 60, 30, 0 |
| 4 | 1+4+8+12+16 = 41 | 90, 67.5, 45, 22.5, 0 |
| 5 | 1+4+8+12+16+20 = 61 | 90, 72, 54, 36, 18, 0 |

The horizontal ring always has a loudspeaker in front, at 0 degrees azimuth. Above it, the rings of 4 and 12 also have a loudspeaker in front, and the rings of 8 and 16 are shifted by half a step.

\(K=3\) is the present arrangement of the IEM CUBE (*Computerunterstützte Beschallungseinheit*) in Graz, with 25 loudspeakers (nominal angles).

For {{< pdobj mtx_vbap >}}, append an imaginary loudspeaker below, at (0, 0, -1).

The loudspeakers are numbered ring by ring from the horizon up, and the zenith is the last one.
Each ring is numbered clockwise (seen from above), beginning in front, or with the first loudspeaker to the right of it.
 The matrix fits the input of {{< pdobj mtx_qhull >}} and {{< pdobj mtx_hullplot >}}; for {{< pdobj mtx_vbap >}}, it needs to be transposed.
