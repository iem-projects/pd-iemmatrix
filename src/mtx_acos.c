/*
 *  iemmatrix
 *
 *  objects for manipulating simple matrices
 *  mostly referring to matlab/octave matrix functions
 *
 * Copyright (c) 2026, Franz Zotter
 * IEM, Graz, Austria
 *
 * For information on usage and redistribution, and for a DISCLAIMER OF ALL
 * WARRANTIES, see the file, "LICENSE.txt," in this distribution.
 *
 */
#include "iemmatrix.h"

/* mtx_acos: B=acos(A), A clipped to -1...1; */

static t_float unop(t_float f)
{
  if (f > 1)
    f = 1;
  else if (f < -1)
    f = -1;
#if PD_FLOATSIZE == 32
  return acosf(f);
#else
  return acos(f);
#endif
}

void mtx_acos_setup(void)
{
  iemmatrix_unop_setup("mtx_acos", 0, unop, (char *)0);
}

void iemtx_acos_setup(void) { mtx_acos_setup(); }
