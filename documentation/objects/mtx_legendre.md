---
title: mtx_legendre
description: Legendre polynomials
categories:
- object
pdcategory: Immersive Audio
see_also:
- mtx_spherical_harmonics
- mtx_allrad
- mtx_maxre
- mtx_bessel
inlets:
  1st:
  - type: matrix
    description: \(1\times L\) or \(L\times 1\) matrix with the values \(x\)
  - type: list
    description: the values \(x\)
  - type: bang
    description: output the last result again
  - type: nmax <float>
    description: set the maximum order \(N\), used with the next values \(x\)
outlets:
  1st:
  - type: matrix
    description: \(L\times (N+1)\) matrix, one row per value \(x\), one column per order \(n=0\dots N\)
arguments:
  - type: <float>
    description: "maximum order N"
draft: false
---

The polynomials \(P_n(x)\) are calculated by the recurrence

$$(n+1)\,P_{n+1}(x) = (2n+1)\,x\,P_n(x) - n\,P_{n-1}(x),\qquad P_0(x)=1,\quad P_1(x)=x.$$

With \(x=\cos\vartheta\), they describe axisymmetric patterns on the sphere, where \(\vartheta\) is the angle to the axis.

An application is {{< pdobj mtx_maxre >}} with the weights for Ambisonic decoding.
