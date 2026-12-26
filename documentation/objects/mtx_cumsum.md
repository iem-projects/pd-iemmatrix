---
title: mtx_cumsum
description: cumulative sum of a matrix
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_diff
- mtx_cumprod
- mtx_sum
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

Each output element is the sum of all elements up to and including its position. The mode selects the path:

- `row`: along each row
- `col` (or `column`): along each column
- `:` (default): through the entire matrix, row by row

With the direction {{< pdmsg "-1" >}}, the calculation starts at the end.

## Examples

{{< pdobj mtx_cumsum row >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 3 & 6 \cr
4 & 9 & 15
\end{pmatrix}
$$

{{< pdobj mtx_cumsum col >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 3 \cr
5 & 7 & 9
\end{pmatrix}
$$

{{< pdobj mtx_cumsum >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 3 & 6 \cr
10 & 15 & 21
\end{pmatrix}
$$

{{< pdobj mtx_cumsum row -1 >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
6 & 5 & 3 \cr
15 & 11 & 6
\end{pmatrix}
$$

{{< pdobj mtx_diff >}} with the same arguments reverts the cumulative sum.
