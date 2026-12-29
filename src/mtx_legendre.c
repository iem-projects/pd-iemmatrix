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
#include <stdlib.h>
#include "mtx_spherical_harmonics/legendre_u.h"

static t_class *mtx_legendre_class;

typedef struct _MTXLegendre_ MTXLegendre;
struct _MTXLegendre_ {
  t_object  x_obj;
  t_outlet *list_p_out;
  t_atom   *list_p;
  double   *p; /* orders 0...nmax for one x */
  size_t    nmax;
  size_t    l;
};

static void *newMTXLegendre(t_floatarg f)
{
  int          nmax = (int)f;
  MTXLegendre *x    = (MTXLegendre *)pd_new(mtx_legendre_class);

  x->nmax       = (nmax < 0) ? 0 : nmax;
  x->l          = 0;
  x->list_p     = 0;
  x->p          = (double *)calloc(x->nmax + 1, sizeof(double));
  x->list_p_out = outlet_new(&x->x_obj, gensym("matrix"));
  return ((void *)x);
}

static void deleteMTXLegendre(MTXLegendre *x)
{
  free(x->p);
  free(x->list_p);
}

/* set the maximum order, used with the next values x */
static void mTXLegendreNmax(MTXLegendre *x, t_floatarg f)
{
  size_t nmax = (f < 0) ? 0 : (size_t)f;

  if (nmax == x->nmax)
    return;
  deleteMTXLegendre(x);
  x->nmax   = nmax;
  x->l      = 0;
  x->list_p = 0;
  x->p      = (double *)calloc(x->nmax + 1, sizeof(double));
}

static void mTXLegendreBang(MTXLegendre *x)
{
  if (x->list_p != 0) {
    outlet_anything(x->list_p_out, gensym("matrix"),
                    x->l * (x->nmax + 1) + 2, x->list_p);
  }
}

static void mTXLegendreList(MTXLegendre *x, t_symbol *s, int argc, t_atom *argv)
{
  size_t l, n;
  size_t columns = x->nmax + 1;
  (void)s; /* unused */

  if (argc < 1) {
    mTXLegendreBang(x);
    return;
  }
  if (x->l != (size_t)argc) {
    free(x->list_p);
    x->l      = argc;
    x->list_p = (t_atom *)calloc(x->l * columns + 2, sizeof(t_atom));
  }
  if ((x->p == 0) || (x->list_p == 0)) {
    x->l = 0;
    pd_error(x, "[mtx_legendre]: memory error, no operation");
    return;
  }

  SETFLOAT(x->list_p, (t_float)x->l);
  SETFLOAT(x->list_p + 1, (t_float)columns);
  for (l = 0; l < x->l; l++) {
    legendre_u((double)atom_getfloat(argv + l), x->p, x->nmax);
    for (n = 0; n < columns; n++)
      SETFLOAT(&x->list_p[l * columns + n + 2], (t_float)x->p[n]);
  }
  mTXLegendreBang(x);
}

static void mTXLegendreMatrix(MTXLegendre *x, t_symbol *s, int argc,
                              t_atom *argv)
{
  int rows, columns;

  /* size check */
  if (iemmatrix_check(x, s, argc, argv, 0))
    return;
  rows    = atom_getint(argv++);
  columns = atom_getint(argv++);
  if ((rows != 1) && (columns != 1)) {
    pd_error(x, "[mtx_legendre]: 1*L or L*1 matrix expected");
    return;
  }
  mTXLegendreList(x, s, rows * columns, argv);
}

void mtx_legendre_setup(void)
{
  mtx_legendre_class = class_new(
      gensym("mtx_legendre"), (t_newmethod)newMTXLegendre,
      (t_method)deleteMTXLegendre, sizeof(MTXLegendre), CLASS_DEFAULT,
      A_DEFFLOAT, 0);
  class_addbang(mtx_legendre_class, (t_method)mTXLegendreBang);
  class_addlist(mtx_legendre_class, (t_method)mTXLegendreList);
  class_addmethod(mtx_legendre_class, (t_method)mTXLegendreMatrix,
                  gensym("matrix"), A_GIMME, 0);
  class_addmethod(mtx_legendre_class, (t_method)mTXLegendreNmax,
                  gensym("nmax"), A_FLOAT, 0);
}

void iemtx_legendre_setup(void) { mtx_legendre_setup(); }
