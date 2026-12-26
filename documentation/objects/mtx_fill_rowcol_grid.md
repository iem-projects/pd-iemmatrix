---
title: mtx_fill_rowcol_grid
description: write values to all crossings of the given rows and columns
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_fill
- mtx_fill_rowcol
- mtx_fill_row_grid
- mtx_fill_col_grid
- mtx_index_rowcol_grid
inlets:
  1st:
  - type: matrix
    description: \(R\times C\) matrix with the values to write (triggers the output)
  - type: float
    description: write the same value to all selected elements
  2nd:
  - type: matrix
    description: matrix to be filled
  3rd:
  - type: matrix
    description: indices of the \(R\) rows to fill
  4th:
  - type: matrix
    description: indices of the \(C\) columns to fill
outlets:
  1st:
  - type: matrix
    description: the filled matrix
draft: false
---

**All combinations** of the given rows and columns are filled.
To fill single elements by pairs of row and column indices, use {{< pdobj mtx_fill_rowcol >}} instead.
For a contiguous block, the submatrix mode of {{< pdobj mtx_fill >}} is simpler.

Indices start at 1.

**Send the indices before the matrix to be filled:** new indices only take effect with the next matrix at the 2nd inlet.

The filled matrix is kept, so further values add to the previous ones.
To start anew, send the original matrix to the 2nd inlet again.

## Example

In the example, the matrix at the 2nd inlet is a \(3\times 4\) matrix of zeros.
The rows {{< pdmsg matrix 1 2 3 1 >}} and the columns {{< pdmsg matrix 1 2 4 2 >}}:

$$
\begin{pmatrix}
1 & 2 \cr
3 & 4
\end{pmatrix}
\rightarrow
\begin{pmatrix}
0 & 4 & 0 & 3 \cr
0 & 0 & 0 & 0 \cr
0 & 2 & 0 & 1
\end{pmatrix}
$$
