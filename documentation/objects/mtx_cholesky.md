---
title: mtx_cholesky
description: Cholesky decomposition of a matrix
categories:
- object
pdcategory: Linear Algebra
see_also:
- mtx_gauss
- mtx_qr
- mtx_svd
- mtx_eig
inlets:
  1st:
  - type: matrix
    description: symmetric, positive definite \(n\times n\) matrix \(\boldsymbol A\)
  - type: bang
    description: output the last result again
outlets:
  1st:
  - type: matrix
    description: upper triangular \(n\times n\) matrix \(\boldsymbol U\)
draft: false
---

Decomposes a symmetric and positive definite matrix into

$$ \boldsymbol A = \boldsymbol U^\mathsf{T}\,\boldsymbol U $$

There is an error and no output if the matrix turns out not to be positive definite.
Symmetry is not checked: only the diagonal and the elements above it are used.

## Example

$$
\begin{pmatrix}
4 & 2 & 2 \cr
2 & 5 & 3 \cr
2 & 3 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
2 & 1 & 1 \cr
0 & 2 & 1 \cr
0 & 0 & 2
\end{pmatrix}
$$
