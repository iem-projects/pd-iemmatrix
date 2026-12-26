---
title: mtx_cumprod
description: cumulative product of a matrix
categories:
- object
pdcategory: Matrix Math
see_also:
- mtx_cumsum
- mtx_prod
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

Each output element is the product of all elements up to and including its position. The mode selects the path:

- `row`: along each row
- `col` (or `column`): along each column
- `:` (default): through the entire matrix, row by row

With the direction {{< pdmsg "-1" >}}, the calculation starts at the end.

## Examples

{{< pdobj mtx_cumprod row >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 6 \cr
4 & 20 & 120
\end{pmatrix}
$$

{{< pdobj mtx_cumprod col >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 10 & 18
\end{pmatrix}
$$

{{< pdobj mtx_cumprod >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
1 & 2 & 6 \cr
24 & 120 & 720
\end{pmatrix}
$$

{{< pdobj mtx_cumprod row -1 >}}

$$
\begin{pmatrix}
1 & 2 & 3 \cr
4 & 5 & 6
\end{pmatrix}
\rightarrow
\begin{pmatrix}
6 & 6 & 3 \cr
120 & 30 & 6
\end{pmatrix}
$$
