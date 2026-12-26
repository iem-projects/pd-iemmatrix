---
title: mtx_diff
description: differences between neighbouring matrix elements
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_cumsum
arguments:
  - type: symbol
    description: "optional mode: row, col or : (default)"
  - type: float
    description: "optional direction: 1 (forward, default) or -1 (backward)"
inlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
  - type: mode <symbol>
    description: row, col or ":"
  - type: direction <float>
    description: 1 (forward) or -1 (backward)
  - type: bang
    description: output the last result again
outlets:
  1st:
  - type: matrix
    description: \(m\times n\) matrix
draft: false
---

Each output element is the difference between an element and its predecessor. The first element has no predecessor and stays unchanged, so the size of the matrix is kept. The mode selects the path:

- `row`: along each row
- `col` (or `column`): along each column
- `:` (default): through the entire matrix, row by row

With the direction {{< pdmsg "-1" >}}, the calculation starts at the end.

## Examples

{{< pdobj mtx_diff row >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 1 & 1 \cr
4 & 1 & 1
\end{pmatrix}
$$

{{< pdobj mtx_diff col >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 3 \cr
3 & 3 & 3
\end{pmatrix}
$$

{{< pdobj mtx_diff >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 1 & 1 \cr
1 & 1 & 1
\end{pmatrix}
$$

{{< pdobj mtx_diff row -1 >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
-1 & -1 & 3 \cr
-1 & -1 & 6
\end{pmatrix}
$$

{{< pdobj mtx_cumsum >}} with the same arguments reverts the differences.
