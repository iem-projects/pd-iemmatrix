---
title: mtx_index_row_grid
description: pick entire rows of a matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_index
- mtx_index_col_grid
- mtx_index_rowcol_grid
- mtx_fill_row_grid
- mtx_row
inlets:
  1st:
  - type: matrix
    description: matrix to pick the elements from (triggers the output)
  2nd:
  - type: matrix
    description: indices of the rows to pick
outlets:
  1st:
  - type: matrix
    description: matrix that consists of the selected rows
draft: false
---

The rows are output in the given order, and may be picked repeatedly. Indices start at 1.

## Example

The rows {{< pdmsg matrix 1 2 3 1 >}}:

$$
\begin{pmatrix}
1 & 2 & 3 & 4 \cr
5 & 6 & 7 & 8 \cr
9 & 10 & 11 & 12
\end{pmatrix}
\rightarrow
\begin{pmatrix}
9 & 10 & 11 & 12 \cr
1 & 2 & 3 & 4
\end{pmatrix}
$$
