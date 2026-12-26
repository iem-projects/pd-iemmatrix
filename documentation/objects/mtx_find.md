---
title: mtx_find
description: find indices of non-zero matrix elements
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_find_rowcol
- mtx_index
- mtx_fill
- mtx_slice
- "mtx_=="
- "mtx_>"
- "mtx_<"
arguments:
- type: symbol
  description: "mode: row, col, mtx, or : (default)"
- type: float
  description: "direction: 1 for the first (default) or -1 for the last non-zero element of each row or column"
inlets:
  1st:
  - type: matrix
    description: matrix to search
  - type: mode <symbol>
    description: change the mode, used for the next matrix
  - type: direction <float>
    description: change the direction, used for the next matrix
  - type: bang
    description: output the last result again
outlets:
  1st:
  - type: matrix
    description: matrix of indices
draft: false
---

The elements are counted **row by row**, starting at 1.
In an \(m\times n\) matrix, the element in row \(r\) and column \(c\) has the index \((r-1)\cdot n+c\).

| mode | output |
|------|--------|
| `:` (default) | row vector with the indices of all non-zero elements; an empty (\(1\times 0\)) matrix if there are none |
| `row` | column vector with the index of the first (or last) non-zero element in each row |
| `col` | row vector with the index of the first (or last) non-zero element in each column |
| `mtx` | matrix of the same size, with each non-zero element replaced by its index |

In the modes `row` and `col`, a 0 marks rows or columns without any non-zero element.

This is particularly useful in combination with logical conditions like {{< pdobj "mtx_>" 0.5 >}}.
The result can be used with {{< pdobj mtx_index >}}.

## Example

$$
\begin{pmatrix}
0 & 1 & 0 & 1 \cr
0 & 0 & 0 & 0 \cr
1 & 0 & 1 & 0
\end{pmatrix}
$$

| object | output |
|--------|--------|
| {{< pdobj mtx_find >}} | {{< pdmsg matrix 1 4 2 4 9 11 >}} |
| {{< pdobj mtx_find row >}} | {{< pdmsg matrix 3 1 2 0 9 >}} |
| {{< pdobj mtx_find row -1 >}} | {{< pdmsg matrix 3 1 4 0 11 >}} |
| {{< pdobj mtx_find col >}} | {{< pdmsg matrix 1 4 9 2 11 4 >}} |
| {{< pdobj mtx_find mtx >}} | {{< pdmsg matrix 3 4 0 2 0 4 0 0 0 0 9 0 11 0 >}} |

## Note

When created, the object prints a warning that it is likely to change in the future.
