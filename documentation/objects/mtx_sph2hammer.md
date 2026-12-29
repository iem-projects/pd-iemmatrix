---
title: mtx_sph2hammer
description: convert azimuth and zenith to the Hammer projection
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_hammer2sph
- mtx_sph2cart
inlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing azimuth (row 1) and zenith (row 2) of \(S\) directions in radians
outlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing x (row 1) and y (row 2) of \(S\) points of the map, from -1 to 1
draft: false
---

The Hammer projection maps the sphere onto an ellipse and preserves areas. For the azimuth \(\varphi\) and the zenith \(\vartheta\), it is

$$x = \frac{\sin\vartheta\,\sin\frac{\varphi}{2}}{\sqrt{1+\sin\vartheta\,\cos\frac{\varphi}{2}}},\qquad y = \frac{\cos\vartheta}{\sqrt{1+\sin\vartheta\,\cos\frac{\varphi}{2}}}.$$

Both are normalized, so that the edge of the map is \(x^2+y^2=1\). To get the ellipse, draw the map twice as wide as high.
The front is at 0 0 and the zenith at 0 1. As the azimuth increases to the left, x points to the left, too.

{{< pdobj mtx_hammer2sph >}} converts back.
