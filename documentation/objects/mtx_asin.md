---
title: mtx_asin
description: arcsine (asin) of each element of a matrix
categories:
- object
pdcategory: Element Math
see_also:
- mtx_acos
- mtx_sin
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
$$B_{m\times n} = \arcsin^\circ (A_{m\times n}) \quad \equiv \quad b_{ij} = \arcsin(a_{ij})$$

Elements below -1 or above 1 are clipped to this range, so that rounding errors do not yield invalid results.
