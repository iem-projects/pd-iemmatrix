---
title: mtx_acos
description: arccosine (acos) of each element of a matrix
categories:
- object
pdcategory: Element Math
see_also:
- mtx_asin
- mtx_cos
- mtx_atan
- mtx_atan2
inlets:
  1st:
  - type: matrix
    description: input
outlets:
  1st:
  - type: matrix
    description: output in radians
---
$$B_{m\times n} = \arccos^\circ (A_{m\times n}) \quad \equiv \quad b_{ij} = \arccos(a_{ij})$$

Elements below -1 or above 1 are clipped to this range, so that rounding errors do not yield invalid results.
