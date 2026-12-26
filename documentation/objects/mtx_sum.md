---
title: mtx_sum
description: column-wise sum of a matrix
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_mean
- mtx_prod
- mtx_cumsum
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
  - type: list
    description: list of numbers to sum up
outlets:
  1st:
  - type: list
    description: the \(n\) column sums (for a matrix)
  - type: float
    description: sum of all numbers (for a list)
draft: false
---

The result is a plain list and not a matrix.
To sum up the rows, use {{< pdobj mtx_transpose >}} first.

## Example

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
5\enspace 7\enspace 9
$$
