---
title: mtx_gauss
description: Gaussian elimination of a matrix
categories:
- object
pdcategory: Linear Algebra
see_also:
- mtx_cholesky
- mtx_pivot
- mtx_inverse
inlets:
  1st:
  - type: matrix
    description: \(n\times n\) matrix \(\boldsymbol A\)
  - type: bang
    description: output the last result again
outlets:
  1st:
  - type: matrix
    description: upper triangular \(n\times n\) matrix
draft: false
---

Subtracts multiples of the upper rows from the lower ones until all elements below the diagonal are zero.
Two rows are only exchanged if the diagonal element is zero.
Rounding may leave tiny values instead of zeros below the diagonal.

If the matrix is singular, there is at least one zero on the diagonal.

## Example

$$
\begin{pmatrix}
1 & 2 & 3 \cr
2 & 5 & 8 \cr
4 & 9 & 15
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 3 \cr
0 & 1 & 2 \cr
0 & 0 & 1
\end{pmatrix}
$$
