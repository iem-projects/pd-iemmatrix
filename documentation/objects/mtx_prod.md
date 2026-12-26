---
title: mtx_prod
description: column-wise product of a matrix
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_sum
- mtx_cumprod
- mtx_mul
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
  - type: list
    description: list of numbers to multiply
outlets:
  1st:
  - type: list
    description: the \(n\) column products (for a matrix)
  - type: float
    description: product of all numbers (for a list)
draft: false
---

The result is a plain list and not a matrix.
To multiply along the rows, use {{< pdobj mtx_transpose >}} first.

## Example

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
4\enspace 10\enspace 18
$$
