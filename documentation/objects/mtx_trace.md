---
title: mtx_trace
description: trace of a matrix (sum of the diagonal elements)
categories:
- object
pdcategory: Linear Algebra
see_also:
- mtx_diag
- mtx_sum
- mtx_eig
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
  - type: bang
    description: output the last result again
outlets:
  1st:
  - type: float
    description: sum of the diagonal elements
draft: false
---

## Example

$$
\begin{pmatrix}
1 & 2 \cr
3 & 4
\end{pmatrix}
\rightarrow
5
$$

**Note:** Version 0.6.0 returns wrong values.
There, use {{< pdobj mtx_diag >}} followed by {{< pdobj mtx_sum >}} instead.
