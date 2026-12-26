---
title: mtx_mean
description: column-wise mean value of a matrix
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_sum
- mtx_minmax
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
outlets:
  1st:
  - type: list
    description: the \(n\) mean values of the columns
draft: false
---

The result is a plain list and not a matrix.
To average the rows, use {{< pdobj mtx_transpose >}} first.

## Example

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
2.5\enspace 3.5\enspace 4.5
$$
