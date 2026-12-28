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

#ifndef __LEGENDRE_U_H__
#define __LEGENDRE_U_H__

/* writes P_0(x)...P_nmax(x) to p */
void legendre_u(double x, double *p, int nmax);

#endif // __LEGENDRE_U_H__
