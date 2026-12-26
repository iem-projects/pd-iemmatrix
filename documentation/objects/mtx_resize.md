---
title: mtx_resize
description: resize a matrix by cropping or zero-padding
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_slice
- mtx_concat
- mtx_repmat
arguments:
- type: <rows> [<cols>]
  description: "new size; a single number yields a square matrix (default: 0 0, keep the size)"
inlets:
  1st:
  - type: matrix
    description: input matrix
  2nd:
  - type: list
    description: new size <rows> <cols>, or a single number for a square matrix, used for the next matrix
outlets:
  1st:
  - type: matrix
    description: resized matrix
draft: false
---

The upper left corner of the matrix stays in place:
surplus rows and columns are cut off, missing ones are filled with zeros.

A size of 0 leaves the respective dimension unchanged.

## Example

{{< pdobj mtx_resize 3 2 >}}:

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 \cr
4 & 5 \cr
0 & 0
\end{pmatrix}
$$
