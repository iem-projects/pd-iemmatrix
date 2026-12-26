---
title: mtx_index2rowcol
description: convert element indices to row and column indices
categories:
- object
pdcategory: Matrix Manipulation
see_also:
- mtx_rowcol2index
- mtx_find_rowcol
- mtx_index
inlets:
  1st:
  - type: matrix
    description: matrix of element indices (triggers the output)
  2nd:
  - type: float
    description: number of columns \(n\) of the matrix the indices refer to
outlets:
  1st:
  - type: matrix
    description: row indices, same size as the input
  2nd:
  - type: matrix
    description: column indices, same size as the input
draft: false
---

Converts the element indices used by {{< pdobj mtx_find >}}, {{< pdobj mtx_index >}} and {{< pdobj mtx_fill >}}, which count the elements row by row, to rows and columns.
All indices start at 1. An index of 0 ("no element") yields row 0 and column 0.

## Example

For a matrix with 4 columns, the indices {{< pdmsg matrix 1 4 2 4 9 12 >}} are converted to the rows {{< pdmsg matrix 1 4 1 1 3 3 >}} and the columns {{< pdmsg matrix 1 4 2 4 1 4 >}}.
