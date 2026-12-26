---
title: mtx_index_rowcol_grid
description: pick the elements at all crossings of the given rows and columns
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_index
- mtx_index_rowcol
- mtx_index_row_grid
- mtx_index_col_grid
- mtx_fill_rowcol_grid
- mtx_slice
inlets:
  1st:
  - type: matrix
    description: matrix to pick the elements from (triggers the output)
  2nd:
  - type: matrix
    description: indices of the \(R\) rows to pick
  3rd:
  - type: matrix
    description: indices of the \(C\) columns to pick
outlets:
  1st:
  - type: matrix
    description: \(R\times C\) matrix with the selected elements
draft: false
---

**All combinations** of the given rows and columns are output, in the given order.
To pick single elements by pairs of row and column indices, use {{< pdobj mtx_index_rowcol >}} instead.
For a contiguous block, {{< pdobj mtx_slice >}} is simpler.

Indices start at 1.

## Example

The rows {{< pdmsg matrix 1 2 3 1 >}} and the columns {{< pdmsg matrix 1 2 4 2 >}}:

$$
\begin{pmatrix}
1 & 2 & 3 & 4 \cr
5 & 6 & 7 & 8 \cr
9 & 10 & 11 & 12
\end{pmatrix}
\rightarrow
\begin{pmatrix}
12 & 10 \cr
4 & 2
\end{pmatrix}
$$
