---
title: mtx_fill_rowcol
description: write values to single matrix elements given by row and column
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_fill
- mtx_fill_rowcol_grid
- mtx_find_rowcol
- mtx_index_rowcol
inlets:
  1st:
  - type: matrix
    description: values to write (triggers the output)
  - type: float
    description: write the same value to all selected elements
  2nd:
  - type: matrix
    description: matrix to be filled
  3rd:
  - type: matrix
    description: row indices
  4th:
  - type: matrix
    description: column indices, same size as the row indices
outlets:
  1st:
  - type: matrix
    description: the filled matrix
draft: false
---

Row and column indices are taken **in pairs**: the first value is written to the first row index and the first column index, and so on.
To fill all combinations of rows and columns, use {{< pdobj mtx_fill_rowcol_grid >}} instead.

Indices start at 1. It is not checked whether each of them lies within the matrix.

**Send the indices before the matrix to be filled:** new indices only take effect with the next matrix at the 2nd inlet.

The filled matrix is kept, so further values add to the previous ones.
To start anew, send the original matrix to the 2nd inlet again.

## Example

In the example, the matrix at the 2nd inlet is a \(3\times 4\) matrix of zeros.
The rows {{< pdmsg matrix 1 2 3 1 >}} and the columns {{< pdmsg matrix 1 2 4 2 >}} select the elements (3, 4) and (1, 2):

$$
\begin{pmatrix}
7 & 8
\end{pmatrix}
\rightarrow
\begin{pmatrix}
0 & 8 & 0 & 0 \cr
0 & 0 & 0 & 0 \cr
0 & 0 & 0 & 7
\end{pmatrix}
$$
