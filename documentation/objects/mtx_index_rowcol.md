---
title: mtx_index_rowcol
description: pick single matrix elements by their row and column
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_index
- mtx_index_rowcol_grid
- mtx_find_rowcol
- mtx_fill_rowcol
inlets:
  1st:
  - type: matrix
    description: matrix to pick the elements from (triggers the output)
  2nd:
  - type: matrix
    description: row indices
  3rd:
  - type: matrix
    description: column indices, same size as the row indices
outlets:
  1st:
  - type: matrix
    description: matrix with the selected elements, in the shape of the row indices
draft: false
---

Row and column indices are taken **in pairs**: the first row index and the first column index select the first element, and so on.
To get all combinations of rows and columns, use {{< pdobj mtx_index_rowcol_grid >}} instead.

Indices start at 1. It is not checked whether each of them lies within the matrix.

## Example

The rows {{< pdmsg matrix 1 2 3 1 >}} and the columns {{< pdmsg matrix 1 2 4 2 >}} select the elements (3, 4) and (1, 2):

$$
\begin{pmatrix}
1 & 2 & 3 & 4 \cr
5 & 6 & 7 & 8 \cr
9 & 10 & 11 & 12
\end{pmatrix}
\rightarrow
\begin{pmatrix}
12 & 2
\end{pmatrix}
$$
