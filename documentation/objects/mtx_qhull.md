---
title: mtx_qhull
description: convex hull of a set of three- or two-dimensional points
categories:
- object
pdcategory: Coordinates
see_also:
- mtx_hullplot
- mtx_vbap
- mtx_sph2cart
- mtx_cart2sph
inlets:
  1st:
  - type: matrix
    description: \(L\times 3\) matrix with the Cartesian coordinates of \(L\geq 4\) points, one point (x, y, z) per row
  - type: matrix
    description: \(L\times 2\) matrix with \(L\geq 3\) points in the plane, one point (x, y) per row
outlets:
  1st:
  - type: matrix
    description: \(F\times 3\) matrix with the \(F\) triangles of the convex hull, one triangle per row, given by the row indices of its corners in the input matrix (starting at 1)
  - type: matrix
    description: \(F\times 2\) matrix with the \(F\) edges of the outline (for points in the plane)
  2nd:
  - type: float
    description: number of iterations used
draft: false
---

{{< pdobj mtx_qhull >}} wraps a set of points into the smallest convex body that contains them all,
and describes the surface of this body by triangles.
This is useful for finding the loudspeaker triplets of a three-dimensional loudspeaker layout, for instance.

The corners of each triangle are listed counter-clockwise, as seen from outside.

{{< pdobj mtx_hullplot >}} draws the triangles, to look at them from all sides.

## Example

A half octahedron, consisting of the points front, right, back, left, and up:

$$
\begin{pmatrix}
1 & 0 & 0 \cr
0 & -1 & 0 \cr
-1 & 0 & 0 \cr
0 & 1 & 0 \cr
0 & 0 & 1
\end{pmatrix}
\rightarrow
\begin{pmatrix}
3 & 2 & 5 \cr
2 & 1 & 5 \cr
3 & 5 & 4 \cr
2 & 3 & 4 \cr
1 & 2 & 4 \cr
5 & 1 & 4
\end{pmatrix}
$$

Four triangles meet at the upper point 5.
The other two, (2, 3, 4) and (1, 2, 4), lie in the same plane and close the square base.

## Points in the plane

For an \(L\times 2\) matrix, the output contains the edges of the outline instead of triangles.
Each row holds the indices of two neighbouring corners, and the outline is passed counter-clockwise.
This yields the loudspeaker pairs of a horizontal layout, for instance.

## Special cases

- Faces with more than three corners are split into triangles: a cube yields 12 triangles, two for each of its six faces.
- Points that are not corners of the hull do not appear in the output. This applies to points inside the hull, on its faces, or on its edges.
- If several points coincide, only the first one is used.
- If all points lie in one plane, the hull is flat and both of its sides are returned.
- If all points lie on one line, the output is an empty matrix.

## Iterations

The second outlet tells how many iterations the algorithm (Quickhull) needed.
This may interest the curious: a naive algorithm that tries all triplets of points in three nested loops
takes about \(L^3/6\) iterations, while Quickhull is much faster: its divide-and-conquer approach normally needs \(L\) at most.

## Reference

C. B. Barber, D. P. Dobkin, H. T. Huhdanpaa:
"The Quickhull algorithm for convex hulls", ACM Transactions on Mathematical Software 22(4), 1996.
[qhull.org](http://www.qhull.org)
