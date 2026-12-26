---
title: mtx_rowcol2index
description: convert row and column indices to element indices
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_index2rowcol
- mtx_index_rowcol
- mtx_index
inlets:
  1st:
  - type: matrix
    description: row indices (triggers the output)
  2nd:
  - type: matrix
    description: column indices, same size as the row indices
  3rd:
  - type: float
    description: number of columns \(n\) of the matrix the indices refer to
outlets:
  1st:
  - type: matrix
    description: element indices, same size as the row indices
draft: false
---

Row \(r\) and column \(c\) of a matrix with \(n\) columns are converted to the element index \((r-1)\cdot n+c\), as it is used by {{< pdobj mtx_index >}} and {{< pdobj mtx_fill >}}.
All indices start at 1.

## Example

For a matrix with 4 columns, the rows {{< pdmsg matrix 1 3 1 3 3 >}} and the columns {{< pdmsg matrix 1 3 2 1 4 >}} are converted to the indices {{< pdmsg matrix 1 3 2 9 12 >}}.
