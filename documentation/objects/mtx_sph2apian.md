---
title: mtx_sph2apian
description: convert azimuth and zenith to the Apian II projection
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_apian2sph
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

The Apian II projection maps the sphere onto an ellipse. Lines of equal zenith are straight and equally spaced, and lines of equal azimuth are halves of ellipses. For the azimuth \(\varphi\) and the zenith \(\vartheta\), it is

$$x = \frac{\varphi}{\pi}\sqrt{1-y^2},\qquad y = 1-\frac{2\vartheta}{\pi},\qquad -\pi\leq\varphi\leq\pi.$$

The edge of the map is \(x^2+y^2=1\). To get the ellipse, draw the map twice as wide as high. The scale is then the same in all directions along the horizon.
The front is at 0 0 and the zenith at 0 1. As the azimuth increases to the left, x points to the left, too. Areas are not preserved, they are enlarged towards the zenith and nadir.

{{< pdobj mtx_apian2sph >}} converts back.
