---
title: mtx_concat
description: concatenate two matrices into a new matrix
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_repmat
- mtx_slice
- mtx_resize
arguments:
- type: symbol
  description: "mode: col (default, also column or :) or row"
inlets:
  1st:
  - type: matrix
    description: first matrix (triggers the output)
  - type: mode <symbol>
    description: change the mode (col or row)
  - type: bang
    description: output the last result again
  2nd:
  - type: matrix
    description: second matrix, appended to the first one
outlets:
  1st:
  - type: matrix
    description: the concatenated matrix
draft: false
---

The mode tells along which direction the two matrices are joined:

- `col`: the columns get longer, so the second matrix is put **below** the first one. Both need the same number of columns.
- `row`: the rows get longer, so the second matrix is put **to the right** of the first one. Both need the same number of rows.

## Example

{{< pdobj mtx_concat col >}}:

$$
\begin{pmatrix} 1 & 2 \cr 3 & 4 \end{pmatrix},
\begin{pmatrix} 5 & 6 \end{pmatrix}
\rightarrow
\begin{pmatrix} 1 & 2 \cr 3 & 4 \cr 5 & 6 \end{pmatrix}
$$

{{< pdobj mtx_concat row >}}:

$$
\begin{pmatrix} 1 & 2 \cr 3 & 4 \end{pmatrix},
\begin{pmatrix} 5 \cr 6 \end{pmatrix}
\rightarrow
\begin{pmatrix} 1 & 2 & 5 \cr 3 & 4 & 6 \end{pmatrix}
$$
