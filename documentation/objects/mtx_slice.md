---
title: mtx_slice
description: slice parts out of a matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_resize
- mtx_concat
- mtx_row
- mtx_col
arguments:
- type: <startrow> <startcol> <stoprow> <stopcol>
  description: "range to cut out (default: the entire matrix)"
inlets:
  1st:
  - type: matrix
    description: input matrix
  - type: bang
    description: output the last slice again
  2nd:
  - type: list
    description: new range <startrow> <startcol> <stoprow> <stopcol>, used for the next matrix
outlets:
  1st:
  - type: matrix
    description: the selected part of the matrix
draft: false
---

Indices start at 1, and both the start and the stop index are included.
The keyword `end` stands for the last row or column.

If a list for the 2nd inlet starts with `end`, it needs an explicit `list` selector, e.g. {{< pdmsg list end 1 end end >}} to get the last row.

The range must not exceed the matrix, otherwise there is an error and no output.

## Example

{{< pdobj mtx_slice 2 2 3 end >}}:

$$
\begin{pmatrix}
1 & 2 & 3 & 4 \cr
5 & 6 & 7 & 8 \cr
9 & 10 & 11 & 12
\end{pmatrix}
\rightarrow
\begin{pmatrix}
6 & 7 & 8 \cr
10 & 11 & 12
\end{pmatrix}
$$
