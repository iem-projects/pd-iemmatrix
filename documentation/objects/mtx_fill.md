---
title: mtx_fill
description: write values into specific positions of a matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_col
- mtx_row
- mtx_fill_rowcol
- mtx_fill_row_grid
- mtx_fill_col_grid
- mtx_fill_rowcol_grid
- mtx_find
- mtx_index
- mtx_slice
- mtx_element
arguments:
- type: matrix <startrow> <startcol>
  description: "initial start position (optional); a complete matrix of indices is possible, too"
inlets:
  1st:
  - type: matrix
    description: values to write (triggers the output)
  - type: float
    description: write the same value to all indexed elements (not available for submatrices)
  - type: bang
    description: output the matrix as it is
  2nd:
  - type: matrix
    description: matrix to be filled
  3rd:
  - type: matrix <startrow> <startcol>
    description: start position for filling in a submatrix
  - type: matrix
    description: matrix of indices of the elements to be filled
outlets:
  1st:
  - type: matrix
    description: the filled matrix
draft: false
---

There are two ways to tell where the values go, both using the 3rd inlet:

- **Submatrix:** a {{< pdmsg matrix "<startrow>" "<startcol>" >}} message without any elements sets the position of the upper left corner. The values are written there as a block, which has to fit into the matrix.
- **Indices:** a matrix with elements gives the index of each element to be filled. The values are written one after the other to these positions. An index of 0 (or a negative one) is skipped without using up a value.

The elements are counted **row by row**, starting at 1, like in {{< pdobj mtx_find >}} and {{< pdobj mtx_index >}}.

If the 3rd inlet has not received anything, or if the index matrix is empty or only contains zeros, the matrix is output unchanged.

The filled matrix is kept, so further values add to the previous ones.
To start anew, send the original matrix to the 2nd inlet again.

## Examples

In both cases, the matrix at the 2nd inlet is a \(3\times 4\) matrix of zeros.

Writing a submatrix to the position {{< pdmsg matrix 2 3 >}}:

$$
\begin{pmatrix}
1 & 2 \cr
3 & 4
\end{pmatrix}
\rightarrow
\begin{pmatrix}
0 & 0 & 0 & 0 \cr
0 & 0 & 1 & 2 \cr
0 & 0 & 3 & 4
\end{pmatrix}
$$

Writing to the indices {{< pdmsg matrix 1 3 2 5 12 >}}:

$$
\begin{pmatrix}
7 & 8 & 9
\end{pmatrix}
\rightarrow
\begin{pmatrix}
0 & 7 & 0 & 0 \cr
8 & 0 & 0 & 0 \cr
0 & 0 & 0 & 9
\end{pmatrix}
$$

## Note

When created, the object prints a warning that it might change in the future.
