/*
 *  iemmatrix
 *
 *  objects for manipulating simple matrices
 *  mostly referring to matlab/octave matrix functions
 *  cylindrical (upper case) and spherical (lower case) Bessel functions
 *
 * Copyright (c) 2009, 2026 Franz Zotter
 * IEM, Graz, Austria
 *
 * For information on usage and redistribution, and for a DISCLAIMER OF ALL
 * WARRANTIES, see the file, "LICENSE.txt," in this distribution.
 *
 */

#include "iemmatrix.h"
#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include "mtx_spherical_harmonics/sph_radial.h"

static t_class *mtx_bessel_class;

/* writes the orders 0...n at x to g */
typedef void (*t_besselfn)(double x, double *g, int n);

typedef struct _MTXBessel_ MTXBessel;
struct _MTXBessel_ {
  t_object  x_obj;
  t_outlet *list_g_re_out;
  t_outlet *list_g_im_out;
  t_atom   *list_g_re;
  t_atom   *list_g_im;
  double   *kr;
  double   *g_re;
  double   *g_im;
  size_t    nmax;
  size_t    l;
  t_besselfn eval_re_fcn;
  t_besselfn eval_im_fcn; /* only for h */
  double     sign_im; /* h = j + iy: 1, h2 = j - iy: -1 */
};

/* cylindrical functions, using jn and yn of math.h */
static void cylBessel(double x, double *g, int n)
{
  int k;
  for (k = 0; k <= n; k++)
    g[k] = jn(k, x);  // cyl Jn from math.h
}

static void cylNeumann(double x, double *g, int n)
{
  int k;
  for (k = 0; k <= n; k++)
    g[k] = yn(k, x);  // cyl Yn from math.h
}

static void cylBesselDiff(double x, double *g, int n)
{
  int k;
  g[0] = -jn(1, x);  // cyl -Jn from math.h
  for (k = 1; k <= n; k++)  // cyl Jn from math.h
    g[k] = 0.5 * (jn(k - 1, x) - jn(k + 1, x));
}

static void cylNeumannDiff(double x, double *g, int n)
{
  int k;
  g[0] = -yn(1, x);  // cyl -Yn from math.h
  for (k = 1; k <= n; k++)  // cyl Yn from math.h
    g[k] = 0.5 * (yn(k - 1, x) - yn(k + 1, x));
}

static void allocMTXBesseldata(MTXBessel *x)
{
  x->kr = (double *)calloc(x->l, sizeof(double));
  if (x->list_g_re_out != 0) {
    x->list_g_re = (t_atom *)calloc(x->l * (x->nmax + 1) + 2, sizeof(t_atom));
    x->g_re      = (double *)calloc(x->l * (x->nmax + 1), sizeof(double));
  }
  if (x->list_g_im_out != 0) {
    x->list_g_im = (t_atom *)calloc(x->l * (x->nmax + 1) + 2, sizeof(t_atom));
    x->g_im      = (double *)calloc(x->l * (x->nmax + 1), sizeof(double));
  }
}

static void deleteMTXBesseldata(MTXBessel *x)
{
  if (x->kr != 0) {
    free(x->kr);
  }
  if (x->g_re != 0) {
    free(x->g_re);
  }
  if (x->g_im != 0) {
    free(x->g_im);
  }
  if (x->list_g_re != 0) {
    free(x->list_g_re);
  }
  if (x->list_g_im != 0) {
    free(x->list_g_im);
  }
  x->list_g_re = 0;
  x->list_g_im = 0;
  x->g_re      = 0;
  x->g_im      = 0;
  x->kr        = 0;
}

/* the 1st argument consists of
 * upper/lower case: cylindrical/spherical
 * the letter J, Y, or H = J + iY
 *        or  j, y, h = j + iy
 * d: derivative (optional)
 * 2: second kind H2 = J - iY (optional, for H)
 *             or h2 = j - iy (optional, for h)
 */
static void *newMTXBessel(t_symbol *s, int argc, t_atom *argv)
{
  static const t_besselfn bessel[2][2]  = {{cylBessel, cylBesselDiff},
                                           {sphBessel, sphBesselDiff}};
  static const t_besselfn neumann[2][2] = {{cylNeumann, cylNeumannDiff},
                                           {sphNeumann, sphNeumannDiff}};
  static int hinted = 0;

  const char *name      = argc ? atom_getsymbol(argv)->s_name : "J";
  int         nmax      = (int)atom_getfloatarg(1, argc, argv);
  int         cyl_sph   = (islower((unsigned char)name[0]) != 0); /* 0, 1 */
  int         diff      = name[0] && (name[1] == 'd');
  int         second    = name[0] && (name[1 + diff] == '2');
  MTXBessel  *x         = (MTXBessel *)pd_new(mtx_bessel_class);

  if (s == gensym("mtx_spherical_radial")) {
    cyl_sph = 1;
  } else if (cyl_sph && !hinted) {
    logpost(x, PD_NORMAL,
            "[mtx_bessel %s]: lower case now selects the spherical functions,"
            " use upper case for the cylindrical ones",
            name);
    hinted = 1;
  }

  x->list_g_re     = 0;
  x->list_g_im     = 0;
  x->list_g_im_out = 0;
  x->list_g_re_out = 0;
  x->kr            = 0;
  x->g_re          = 0;
  x->g_im          = 0;
  x->l             = 0;
  x->nmax          = (nmax < 0) ? 0 : nmax;

  x->eval_re_fcn = bessel[cyl_sph][diff];
  x->eval_im_fcn = 0;
  x->sign_im     = second ? -1. : 1.;
  switch (name[0]) {
  case 'Y':
  case 'y': x->eval_re_fcn = neumann[cyl_sph][diff]; break;
  case 'H':
  case 'h': x->eval_im_fcn = neumann[cyl_sph][diff]; break;
  }

  x->list_g_re_out = outlet_new(&x->x_obj, gensym("matrix"));
  if (x->eval_im_fcn)
    x->list_g_im_out = outlet_new(&x->x_obj, gensym("matrix"));

  return ((void *)x);
}

/* set the maximum order, used with the next input matrix */
static void mTXBesselNmax(MTXBessel *x, t_floatarg f)
{
  size_t nmax = (f < 0) ? 0 : (size_t)f;

  if (nmax == x->nmax)
    return;
  deleteMTXBesseldata(x);
  x->nmax = nmax;
  x->l    = 0;
}

static void mTXBesselBang(MTXBessel *x)
{
  if (x->list_g_im != 0) {
    outlet_anything(x->list_g_im_out, gensym("matrix"),
                    x->l * (x->nmax + 1) + 2, x->list_g_im);
  }
  if (x->list_g_re != 0) {
    outlet_anything(x->list_g_re_out, gensym("matrix"),
                    x->l * (x->nmax + 1) + 2, x->list_g_re);
  }
}

static void mTXBesselMatrix(MTXBessel *x, t_symbol *s, int argc, t_atom *argv)
{
  int    rows, columns;
  size_t n, m;

  /* size check */
  if (iemmatrix_check(x, s, argc, argv, 0))
    return;
  rows    = atom_getint(argv++);
  columns = atom_getint(argv++);
  if (columns < 1) {
    pd_error(x, "[mtx_bessel]: 1*L matrix expected, but got no entries");
    return;
  }
  if (rows != 1)
    pd_error(x, "[mtx_bessel]: 1*L matrix expected, using the first row only");

  if (x->l != (size_t)columns) {
    deleteMTXBesseldata(x);
    x->l = columns;
    allocMTXBesseldata(x);
  }
  for (n = 0; n < x->l; n++) {
    x->kr[n] = (double)atom_getfloat(argv + n);
  }

  if (x->g_re != 0)
    for (m = 0; m < x->l; m++)
      x->eval_re_fcn(x->kr[m], &x->g_re[m * (x->nmax + 1)], x->nmax);

  if (x->g_im != 0)
    for (m = 0; m < x->l; m++)
      x->eval_im_fcn(x->kr[m], &x->g_im[m * (x->nmax + 1)], x->nmax);

  if (x->g_re != 0) {
    SETFLOAT(x->list_g_re + 1, (t_float)(x->nmax + 1));
    SETFLOAT(x->list_g_re, (t_float)x->l);
    for (n = 0; n < x->l * (x->nmax + 1); n++) {
      SETFLOAT(x->list_g_re + n + 2, (t_float)x->g_re[n]);
    }
  }

  if (x->g_im != 0) {
    SETFLOAT(x->list_g_im + 1, (t_float)(x->nmax + 1));
    SETFLOAT(x->list_g_im, (t_float)x->l);
    for (n = 0; n < x->l * (x->nmax + 1); n++) {
      SETFLOAT(x->list_g_im + n + 2, (t_float)(x->sign_im * x->g_im[n]));
    }
  }

  mTXBesselBang(x);
}

void mtx_bessel_setup(void)
{
  mtx_bessel_class = class_new(gensym("mtx_bessel"), (t_newmethod)newMTXBessel,
                               (t_method)deleteMTXBesseldata, sizeof(MTXBessel),
                               CLASS_DEFAULT, A_GIMME, 0);
  class_addcreator((t_newmethod)newMTXBessel, gensym("mtx_spherical_radial"),
                   A_GIMME, 0);
  class_addbang(mtx_bessel_class, (t_method)mTXBesselBang);
  class_addmethod(mtx_bessel_class, (t_method)mTXBesselMatrix, gensym("matrix"),
                  A_GIMME, 0);
  class_addmethod(mtx_bessel_class, (t_method)mTXBesselNmax, gensym("nmax"),
                  A_FLOAT, 0);
}

void iemtx_bessel_setup(void) { mtx_bessel_setup(); }
