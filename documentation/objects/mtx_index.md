---
title: mtx_index
description: pick matrix elements by their indices
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_index_rowcol
- mtx_index_row_grid
- mtx_index_col_grid
- mtx_index_rowcol_grid
- mtx_find
- mtx_fill
- mtx_slice
- mtx_element
arguments:
- type: float
  description: "value to output for the index 0 (default: 0); can also be nan"
inlets:
  1st:
  - type: matrix
    description: matrix to pick the elements from (triggers the output)
  - type: bang
    description: output the last result again
  2nd:
  - type: matrix
    description: matrix of indices
outlets:
  1st:
  - type: matrix
    description: matrix with the selected elements, in the shape of the index matrix
draft: false
---

The elements are counted **row by row**, starting at 1.
In an \(m\times n\) matrix, the element in row \(r\) and column \(c\) has the index \((r-1)\cdot n+c\).
This is the same numbering that {{< pdobj mtx_find >}} uses, so its output can be used as index matrix.

The index 0 stands for "no element" and yields the value given as creation argument.
Elements may be picked repeatedly and in any order.
There is an error and no output if an index is larger than the number of elements.
Negative indices are treated like 0.

An empty index matrix, as {{< pdobj mtx_find >}} yields if nothing was found, is rejected with an error, and the previous indices stay in use.

## Example

The indices 5, 2, 0, and 4 applied to a \(2\times 3\) matrix with {{< pdobj mtx_index -1 >}}:

$$
\begin{pmatrix}
10 & 20 & 30 \cr
40 & 50 & 60
\end{pmatrix},
\begin{pmatrix}
5 & 2 \cr
0 & 4
\end{pmatrix}
\rightarrow
\begin{pmatrix}
50 & 20 \cr
-1 & 40
\end{pmatrix}
$$

## Note

When created, the object prints a warning that it is likely to change in the future.
