---
title: mtx_map2sph
description: convert a world map to azimuth and zenith
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_sph2map
- mtx_sph2cart
arguments:
- type: symbol
  description: "map: mercator, apian, mollweide, hammer, or winkel"
  default: apian
inlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing x (row 1) and y (row 2) of \(S\) points of the map, from -1 to 1
  - type: map <symbol>
    description: choose another map, used with the next matrix
outlets:
  1st:
  - type: matrix
    description: \(2\times S\) matrix containing azimuth (row 1) and zenith (row 2) of \(S\) directions in radians
  2nd:
  - type: matrix
    description: "\\(1\\times S\\) mask: 1 for points on the map, 0 for points outside"
draft: false
---

Inverts {{< pdobj mtx_sph2map >}}, where the maps are described.

Points outside the map get a direction, too. It continues a path that leaves the map, e.g. when dragging a source:

- To the left or right, the path continues on the other side of the map, at the same y.
- Above the zenith or below the nadir, it returns on the opposite side of the sphere. Mercator does not contain them, and the path stops at the upper or lower edge.

To draw an image, multiply its values with the mask from the second outlet to clear the pixels outside the map.
