---
title: mtx_minmax
description: get the minimum and maximum of a matrix, or of its rows or columns
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_min2
- mtx_max2
- mtx_mean
arguments:
- type: symbol
  description: "mode: row, col (also column or :), or nothing for the entire matrix"
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
  - type: mode <symbol>
    description: change the mode, used for the next matrix
  - type: bang
    description: output the last result again
outlets:
  1st:
  - type: float
    description: minimum of the entire matrix (default mode)
  - type: list
    description: minimum of each row (row) or of each column (col)
  2nd:
  - type: float
    description: maximum of the entire matrix (default mode)
  - type: list
    description: maximum of each row (row) or of each column (col)
draft: false
---

## Example

$$
\begin{pmatrix}
1 & -2 & 3 \cr
4 & 5 & -6
\end{pmatrix}
$$

| object | minimum | maximum |
|--------|---------|---------|
| {{< pdobj mtx_minmax >}} | -6 | 5 |
| {{< pdobj mtx_minmax row >}} | -2 -6 | 3 5 |
| {{< pdobj mtx_minmax col >}} | 1 -2 -6 | 4 5 3 |
