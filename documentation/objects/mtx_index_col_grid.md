---
title: mtx_index_col_grid
description: pick entire columns of a matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_index
- mtx_index_row_grid
- mtx_index_rowcol_grid
- mtx_fill_col_grid
- mtx_col
inlets:
  1st:
  - type: matrix
    description: matrix to pick the elements from (triggers the output)
  2nd:
  - type: matrix
    description: indices of the columns to pick
outlets:
  1st:
  - type: matrix
    description: matrix that consists of the selected columns
draft: false
---

The columns are output in the given order, and may be picked repeatedly. Indices start at 1.

## Example

The columns {{< pdmsg matrix 1 2 4 2 >}}:

$$
\begin{pmatrix}
1 & 2 & 3 & 4 \cr
5 & 6 & 7 & 8 \cr
9 & 10 & 11 & 12
\end{pmatrix}
\rightarrow
\begin{pmatrix}
4 & 2 \cr
8 & 6 \cr
12 & 10
\end{pmatrix}
$$
