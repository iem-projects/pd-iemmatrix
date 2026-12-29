---
title: mtx_allrad
description: All-Round Ambisonic decoder (AllRAD) from a list of loudspeakers
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_vbap
- mtx_pandisc
- mtx_maxre
- mtx_sn3d2n3d
- mtx_fibonacci_points
- mtx_spherical_harmonics
- mtx_qhull
- mtx_hullplot
- mtx_*~
inlets:
  1st:
  - type: matrix
    description: \(L\times 4\) matrix, one row per loudspeaker (real and imaginary) with azimuth and elevation in degrees, 0 for real loudspeakers or the radius of imaginary ones, and gain
outlets:
  1st:
  - type: matrix
    description: \(L_\mathrm{real}\times (N+1)^2\) decoder matrix, one row for each of the \(L_\mathrm{real}\leq L\) real loudspeakers
  2nd:
  - type: matrix
    description: \(L\times 3\) matrix of points, for the first inlet of mtx_hullplot
  3rd:
  - type: matrix
    description: \(M\times 3\) matrix of triangles, for the second inlet of mtx_hullplot
arguments:
  - type: <float>
    description: "Ambisonic order N"
draft: false
---

The decoder plays the Ambisonic signals on 2000 virtual loudspeakers, evenly spaced by {{< pdobj mtx_fibonacci_points >}}, and {{< pdobj mtx_vbap >}} pans each of them to the real loudspeakers.
It expects spherical harmonics as from {{< pdobj mtx_spherical_harmonics >}} with the argument `N3D`. It is a basic decoder: max-\(\boldsymbol r_\mathrm{E}\) weights from {{< pdobj mtx_maxre >}} need to be applied to the Ambisonic signals or to the columns of the decoder. For SN3D signals (AmbiX), the columns also need the weights from {{< pdobj mtx_sn3d2n3d >}}.

## Imaginary loudspeakers

The convex hull of the loudspeakers must enclose the listener. Where there are no loudspeakers, e.g. below a dome, an imaginary one closes the gap.
Its signal is distributed to the \(L_\mathrm{neighbors}\) real loudspeakers with which it shares a triangle, each with its gain divided by \(\sqrt{L_\mathrm{neighbors}}\). With the gain 0, the signal is discarded, and sounds from there get quieter. Typically, the gain is 0 for the imaginary loudspeaker below and 1 for all others.

Imaginary loudspeakers should not share an edge, as the signal between them would have no real loudspeaker nearby. A radius smaller than 1 moves them inwards, so that the real loudspeakers around them get connected instead. If the radius is too small, they lie inside the hull and have no effect.
The radius only affects the hull and not the gains. For example, this list for the layout 4+5+0 (L, R, C, LS, RS, LT, RT, LST, RST) has five imaginary loudspeakers without a common edge:

```
30 0 0 1;
-30 0 0 1;
0 0 0 1;
110 0 0 1;
-110 0 0 1;
30 30 0 1;
-30 30 0 1;
110 30 0 1;
-110 30 0 1;
0 90 1 1;
0 -90 0.7 0;
180 15 0.4 1;
70 15 1 1;
-70 15 1 1;
```

The help patch contains a text that can be edited with one loudspeaker per line, and it shows the hull. A source can be moved with the mouse on {{< pdobj mtx_pandisc >}} to see its loudspeaker gains. The example is the upper half of the octahedron from the help patch of {{< pdobj mtx_vbap >}}:

![help patch of mtx_allrad with an editable list of loudspeakers, their convex hull, and a source to be moved with the mouse](mtx_allrad-help.pd.svg)

The subpatch `allrad_panning_fcn` shows the panning function of each loudspeaker on a world map, for the basic decoder and the layouts from {{< pdobj mtx_ambisonics_dome >}}, e.g. the IEM CUBE. The help patch of {{< pdobj mtx_vbap >}} shows the same for VBAP.

## Reference

F. Zotter, M. Frank: "All-Round Ambisonic Panning and Decoding," J. Audio Eng. Soc. 60(10), 2012.
