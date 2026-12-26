---
title: mtx_fill_col_grid
description: write values to entire columns of a matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_fill
- mtx_fill_row_grid
- mtx_fill_rowcol_grid
- mtx_index_col_grid
- mtx_col
inlets:
  1st:
  - type: matrix
    description: matrix with the new columns (triggers the output)
  - type: float
    description: write the same value to all selected elements
  2nd:
  - type: matrix
    description: matrix to be filled
  3rd:
  - type: matrix
    description: indices of the columns to fill
outlets:
  1st:
  - type: matrix
    description: the filled matrix
draft: false
---

Each column of the matrix at the 1st inlet replaces the column with the respective index. Indices start at 1.

The filled matrix is kept, so further values add to the previous ones.
To start anew, send the original matrix to the 2nd inlet again.

## Example

In the example, the matrix at the 2nd inlet is a \(3\times 4\) matrix of zeros.
Filling the columns {{< pdmsg matrix 1 2 4 2 >}}:

$$
\begin{pmatrix}
1 & 2 \cr
3 & 4 \cr
5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
0 & 2 & 0 & 1 \cr
0 & 4 & 0 & 3 \cr
0 & 6 & 0 & 5
\end{pmatrix}
$$
