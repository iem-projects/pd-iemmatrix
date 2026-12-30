---
title: mtx_sph2map
description: convert azimuth and zenith to a world map
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_map2sph
- mtx_sph2cart
arguments:
- type: symbol
  description: "map: mercator, apian, mollweide, hammer, or winkel"
  default: apian
inlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing azimuth (row 1) and zenith (row 2) of \(S\) directions in radians
  - type: map <symbol>
    description: choose another map, used with the next matrix
outlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing x (row 1) and y (row 2) of \(S\) points of the map, from -1 to 1
draft: false
---

For the azimuth \(-\pi\leq\varphi\leq\pi\) and the zenith \(0\leq\vartheta\leq\pi\), the maps are

| map | x | y | draw |
|---|---|---|---|
| mercator | \(\frac{\varphi}{\pi}\) | \(\frac{1}{\pi}\ln\cot\frac{\vartheta}{2}\) | 1:1 |
| apian | \(\frac{\varphi}{\pi}\sqrt{1-y^2}\) | \(1-\frac{2\vartheta}{\pi}\) | 2:1 |
| mollweide | \(\frac{\varphi}{\pi}\sqrt{1-y^2}\) | \(\cos\beta\), with \(2\beta-\sin2\beta=\pi(1-\cos\vartheta)\) | 2:1 |
| hammer | \(\frac{\sin\vartheta\,\sin\frac{\varphi}{2}}{\sqrt{1+\sin\vartheta\,\cos\frac{\varphi}{2}}}\) | \(\frac{\cos\vartheta}{\sqrt{1+\sin\vartheta\,\cos\frac{\varphi}{2}}}\) | 2:1 |
| winkel | \(\frac{1}{1+\frac{\pi}{2}}\left(\frac{\varphi}{\pi}+\frac{\alpha\,\sin\vartheta\,\sin\frac{\varphi}{2}}{\sin\alpha}\right)\) | \(\frac{1}{\pi}\left(\frac{\pi}{2}-\vartheta+\frac{\alpha\,\cos\vartheta}{\sin\alpha}\right)\), with \(\cos\alpha=\sin\vartheta\,\cos\frac{\varphi}{2}\) | 1.64:1 |

- **Mercator** preserves local shapes, but sizes grow towards the zenith and nadir. It ends at elevations of \(\pm85\) degrees, directions beyond are moved to the edge.
- **Apian II** has straight, equally spaced lines of equal zenith, so that elevation is easy to read.
- **Mollweide** and **Hammer** preserve areas. Lines of equal zenith are straight for Mollweide and curved for Hammer, which is also known as Hammer-Aitoff.
- **Winkel tripel** is a compromise with small distortions, but the zenith and nadir are lines instead of points.

The front is at 0 0. As the azimuth increases to the left, x points to the left, too. The edge of Apian II, Mollweide, and Hammer is \(x^2+y^2=1\).

{{< pdobj mtx_map2sph >}} converts back.
