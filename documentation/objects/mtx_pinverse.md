---
title: mtx_pinverse
description: inverse of a square matrix, with pivoting
categories:
- object
pdcategory: Linear Algebra
see_also:
- mtx_inverse
- mtx_pivot
- mtx_svd
inlets:
  1st:
  - type: matrix
    description: \(n\times n\) matrix \(\boldsymbol A\)
outlets:
  1st:
  - type: matrix
    description: \(n\times n\) inverse \(\boldsymbol A^{-1}\)
  2nd:
  - type: bang
    description: the matrix could not be inverted properly
draft: false
---

Works like {{< pdobj mtx_inverse >}}, but sorts the matrix with {{< pdobj mtx_pivot >}} first.
This takes longer, but is more accurate for badly conditioned matrices.

If the matrix is singular, there is an error and a {{< pdmsg bang >}} from the 2nd outlet, and the output is not a valid inverse.

The "p" stands for pivoting and not for pseudo-inverse.
For matrices that are not square, use {{< pdobj mtx_inverse >}} or {{< pdobj mtx_pseudoinverse >}}.

## Example

$$
\begin{pmatrix}
0 & 2 \cr
4 & 0
\end{pmatrix}
\rightarrow
\begin{pmatrix}
0 & 0.25 \cr
0.5 & 0
\end{pmatrix}
$$
