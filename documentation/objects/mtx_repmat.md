---
title: mtx_repmat
description: build a large matrix by repeating a small one
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_concat
- mtx_resize
arguments:
- type: <vertical> <horizontal>
  description: "number of vertical and horizontal repetitions (default: 1 1)"
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix to repeat
  - type: bang
    description: output the last result again
  2nd:
  - type: list
    description: new number of repetitions <vertical> <horizontal>, used for the next matrix
outlets:
  1st:
  - type: matrix
    description: \((v\cdot m)\times(h\cdot n)\) matrix for \(v\) vertical and \(h\) horizontal repetitions
draft: false
---

Both numbers of repetitions must be at least 1.

## Example

{{< pdobj mtx_repmat 2 3 >}}:

$$
\begin{pmatrix}
1 & 2 \cr
3 & 4
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 1 & 2 & 1 & 2 \cr
3 & 4 & 3 & 4 & 3 & 4 \cr
1 & 2 & 1 & 2 & 1 & 2 \cr
3 & 4 & 3 & 4 & 3 & 4
\end{pmatrix}
$$
