---
title: mtx_fill_row_grid
description: write values to entire rows of a matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_fill
- mtx_fill_col_grid
- mtx_fill_rowcol_grid
- mtx_index_row_grid
- mtx_row
inlets:
  1st:
  - type: matrix
    description: matrix with the new rows (triggers the output)
  - type: float
    description: write the same value to all selected elements
  2nd:
  - type: matrix
    description: matrix to be filled
  3rd:
  - type: matrix
    description: indices of the rows to fill
outlets:
  1st:
  - type: matrix
    description: the filled matrix
draft: false
---

Each row of the matrix at the 1st inlet replaces the row with the respective index. Indices start at 1.

The filled matrix is kept, so further values add to the previous ones.
To start anew, send the original matrix to the 2nd inlet again.

## Example

In the example, the matrix at the 2nd inlet is a \(3\times 4\) matrix of zeros.
Filling the rows {{< pdmsg matrix 1 2 3 1 >}}:

$$
\begin{pmatrix}
1 & 2 & 3 & 4 \cr
5 & 6 & 7 & 8
\end{pmatrix}
\rightarrow
\begin{pmatrix}
5 & 6 & 7 & 8 \cr
0 & 0 & 0 & 0 \cr
1 & 2 & 3 & 4
\end{pmatrix}
$$
