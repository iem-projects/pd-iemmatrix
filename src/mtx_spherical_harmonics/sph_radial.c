/*
 * Recursive computation of (arbitrary degree) spherical Bessel/Neumann/Hankel functions,
 * according to Gumerov and Duraiswami,
 * "The Fast Multipole Methods for the Helmholtz Equation in Three Dimensions",
 * Elsevier, 2005.
 *
 * Implementation by Franz Zotter, Institute of Electronic Music and Acoustics
 * (IEM), University of Music and Dramatic Arts (KUG), Graz, Austria
 * http://iem.at/Members/zotter, 2007.
 *
 * This code is published under the Gnu General Public License, see
 * the "LICENSE" file.
 */

#include <math.h>
#include <stdlib.h>

#include "sph_radial.h"

#define EPS 1e-10

static void radialRecurrence(double x, double *y, int n);

// recurrence for higher n
static void radialRecurrence(double x, double *y, int n)
{
  int k;
  for (k = 1; k < n; k++) {
    y[k + 1] = -y[k - 1] + y[k] / x * (2 * k + 1);
  }
}

// derivatives yd[0..n] from the functions y[0..n+1], without dividing by x
static void radialDiffRecurrence(double *y, double *yd, int n)
{
  int k;
  yd[0] = -y[1];
  for (k = 1; k <= n; k++) {
    yd[k] = (k * y[k - 1] - (k + 1) * y[k + 1]) / (2 * k + 1);
  }
}

// for orders k above x, the recurrence is only stable downwards, there it is
// applied to the ratios y[k]/y[k-1]; it works for small x and for x=0
void sphBessel(double x, double *y, int n)
{
  int    k, m;
  double ratio = 0.0;
  if ((y == 0) || (n < 0)) {
    return;
  }
  m    = (fabs(x) < n) ? (int)fabs(x) : n;
  y[0] = (fabs(x) < EPS) ? 1.0 : sin(x) / x;
  if (m >= 1) {
    y[1] = (y[0] - cos(x)) / x;
  }
  radialRecurrence(x, y, m);
  for (k = 2 * n + 20; k > m; k--) {
    ratio = x / (2 * k + 1 - x * ratio);
    if (k <= n) {
      y[k] = ratio;
    }
  }
  for (k = m + 1; k <= n; k++) {
    y[k] *= y[k - 1];
  }
}

void sphNeumann(double x, double *y, int n)
{
  if (y == 0) {
    return;
  }
  if (n >= 0) {
    y[0] = -cos(x) / x;
  }
  if (n >= 1) {
    y[1] = y[0] / x - ((x < EPS) ? 1.0 : sin(x) / x);
  }
  radialRecurrence(x, y, n);
}

void sphBesselDiff(double x, double *y, int n)
{
  double *y1;
  if (n < 0) {
    return;
  }
  if ((y1 = (double *)calloc(n + 2, sizeof(double))) == 0) {
    return;
  }
  sphBessel(x, y1, n + 1);
  radialDiffRecurrence(y1, y, n);
  free(y1);
}

void sphNeumannDiff(double x, double *y, int n)
{
  double *y1;
  if (n < 0) {
    return;
  }
  if ((y1 = (double *)calloc(n + 2, sizeof(double))) == 0) {
    return;
  }
  sphNeumann(x, y1, n + 1);
  radialDiffRecurrence(y1, y, n);
  free(y1);
}
