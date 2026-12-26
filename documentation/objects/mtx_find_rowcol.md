---
title: mtx_find_rowcol
description: find rows and columns of non-zero matrix elements
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_find
- mtx_index_rowcol
- mtx_fill_rowcol
- mtx_index2rowcol
arguments:
- type: symbol
  description: "mode: row, col, mtx, or : (default)"
- type: float
  description: "direction: 1 for the first (default) or -1 for the last non-zero element of each row or column"
inlets:
  1st:
  - type: matrix
    description: matrix to search
outlets:
  1st:
  - type: matrix
    description: row indices
  2nd:
  - type: matrix
    description: column indices
draft: false
---

Works like {{< pdobj mtx_find >}} and takes the same arguments, but outputs separate row and column indices instead of element indices.
They fit the inlets of {{< pdobj mtx_index_rowcol >}} and {{< pdobj mtx_fill_rowcol >}}.

In the modes `row` and `col`, a 0 marks rows or columns without any non-zero element.
Such zeros must not be sent to {{< pdobj mtx_index_rowcol >}} or {{< pdobj mtx_fill_rowcol >}}.

## Example

$$
\begin{pmatrix}
0 & 1 & 0 & 1 \cr
0 & 0 & 0 & 0 \cr
1 & 0 & 1 & 0
\end{pmatrix}
$$

{{< pdobj mtx_find_rowcol >}} yields the rows {{< pdmsg matrix 1 4 1 1 3 3 >}} and the columns {{< pdmsg matrix 1 4 2 4 1 3 >}}.
