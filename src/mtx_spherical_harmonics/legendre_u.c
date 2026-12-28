/*
 * Evaluates the (unassociated) Legendre polynomials at x
 * from order 0 to nmax using their three-term recurrence.
 *
 * Implementation by Franz Zotter, Institute of Electronic Music and Acoustics
 * (IEM), University of Music and Performing Arts (KUG), Graz, Austria, 2026.
 *
 * This code is published under the Gnu General Public License, see
 * the "LICENSE" file.
 */

#include "mtx_spherical_harmonics/legendre_u.h"

void legendre_u(double x, double *p, int nmax)
{
  int n;
  p[0] = 1.;
  if (nmax > 0)
    p[1] = x;
  for (n = 1; n < nmax; n++)
    p[n + 1] = ((2 * n + 1) * x * p[n] - n * p[n - 1]) / (n + 1);
}
