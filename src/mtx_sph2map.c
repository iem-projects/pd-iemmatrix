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
#include <math.h>
#include <stdlib.h>

/* Projections: convert sz values of azimuth and zenith in radians to x and y
 * of a map, and back. x and y are between -1 and 1, x points to the left as
 * the azimuth does. */

#define PI 3.14159265358979323846

static double clip(double x, double limit)
{
  return (x > limit) ? limit : ((x < -limit) ? -limit : x);
}

/* azimuth from -pi to pi, both ends are kept as they are */
static double wrap(double azi)
{
  if (fabs(azi) > PI + 1e-5)
    azi = atan2(sin(azi), cos(azi));
  return clip(azi, PI);
}

/* azimuth at the position x of a line with the given half width */
static double azimuth_on_line(double x, double width)
{
  return (width > 1e-9) ? PI * clip(x / width, 1) : 0;
}

/* Mercator: conformal, reaches elevations up to +/-85 degrees */
static void sph2mercator(const double *azi, const double *zen, double *x,
                         double *y, unsigned int sz)
{
  unsigned int n;
  double       ele;

  for (n = 0; n < sz; n++) {
    ele  = clip(PI / 2 - zen[n], PI / 2 - 1e-9);
    x[n] = wrap(azi[n]) / PI;
    y[n] = clip(asinh(tan(ele)) / PI, 1);
  }
}

static void mercator2sph(const double *x, const double *y, double *azi,
                         double *zen, unsigned int sz)
{
  unsigned int n;

  for (n = 0; n < sz; n++) {
    azi[n] = PI * clip(x[n], 1);
    zen[n] = 2 * atan(exp(-PI * clip(y[n], 1)));
  }
}

/* Apian II: ellipse, y is linear in the zenith angle */
static void sph2apian(const double *azi, const double *zen, double *x,
                      double *y, unsigned int sz)
{
  unsigned int n;

  for (n = 0; n < sz; n++) {
    y[n] = clip(1 - 2 * zen[n] / PI, 1);
    x[n] = wrap(azi[n]) / PI * sqrt(1 - y[n] * y[n]);
  }
}

static void apian2sph(const double *x, const double *y, double *azi,
                      double *zen, unsigned int sz)
{
  unsigned int n;
  double       yn;

  for (n = 0; n < sz; n++) {
    yn     = clip(y[n], 1);
    azi[n] = azimuth_on_line(x[n], sqrt(1 - yn * yn));
    zen[n] = (1 - yn) * PI / 2;
  }
}

/* Mollweide: ellipse, equal area, 2b-sin(2b) = pi(1-cos(zen)), y = cos(b) */
static void sph2mollweide(const double *azi, const double *zen, double *x,
                          double *y, unsigned int sz)
{
  unsigned int n;
  int          k;
  double       ele, s, area, b;

  for (n = 0; n < sz; n++) {
    ele  = clip(PI / 2 - zen[n], PI / 2);
    s    = sin((PI / 2 - fabs(ele)) / 2);
    area = 2 * PI * s * s;
    b    = cbrt(0.75 * area); /* close to the pole */
    for (k = 0; (k < 6) && (b > 1e-6); k++)
      b -= (2 * b - sin(2 * b) - area) / (4 * sin(b) * sin(b));
    x[n] = wrap(azi[n]) / PI * sin(b);
    y[n] = (ele < 0) ? -cos(b) : cos(b);
  }
}

static void mollweide2sph(const double *x, const double *y, double *azi,
                          double *zen, unsigned int sz)
{
  unsigned int n;
  double       b;

  for (n = 0; n < sz; n++) {
    b      = acos(clip(y[n], 1));
    azi[n] = azimuth_on_line(x[n], sin(b));
    zen[n] = acos(clip(1 - (2 * b - sin(2 * b)) / PI, 1));
  }
}

/* Hammer: ellipse, equal area, lines of equal zenith are curved */
static void sph2hammer(const double *azi, const double *zen, double *x,
                       double *y, unsigned int sz)
{
  unsigned int n;
  double       h, d;

  for (n = 0; n < sz; n++) {
    h    = wrap(azi[n]) / 2;
    d    = sqrt(1 + sin(zen[n]) * cos(h));
    x[n] = sin(zen[n]) * sin(h) / d;
    y[n] = cos(zen[n]) / d;
  }
}

static void hammer2sph(const double *x, const double *y, double *azi,
                       double *zen, unsigned int sz)
{
  unsigned int n;
  double       c, d;

  for (n = 0; n < sz; n++) {
    c      = 1 - clip(x[n] * x[n] + y[n] * y[n], 1);
    d      = sqrt(1 + c);
    azi[n] = 2 * atan2(x[n] * d, c);
    zen[n] = acos(clip(y[n] * d, 1));
  }
}

/* Winkel tripel: mean of the equirectangular and the Aitoff projection */
#define WINKEL_COS (2 / PI)
#define WINKEL_X   (1 + PI / 2)
#define WINKEL_Y   (PI / 2)

/* point of the map in radians for the elevation, and its derivatives:
 * j = dx/dazi, dx/dele, dy/dazi, dy/dele */
static void winkel(double azi, double ele, double *x, double *y, double *j)
{
  double sh = sin(azi / 2), ch = cos(azi / 2);
  double se = sin(ele), ce = cos(ele);
  double c = clip(ce * ch, 1);
  double s = sqrt(1 - c * c);
  double a = acos(c);
  double q = (s > 1e-4) ? a / s : 1;                         /* a/sin(a) */
  double p = (s > 1e-2) ? (a * c - s) / (s * s * s) : -1. / 3; /* dq/dc */

  *x   = 0.5 * azi * WINKEL_COS + ce * sh * q;
  *y   = 0.5 * (ele + se * q);
  j[0] = 0.5 * (WINKEL_COS + ce * ch * q - ce * ce * sh * sh * p);
  j[1] = -se * sh * q - ce * sh * se * ch * p;
  j[2] = -0.25 * se * ce * sh * p;
  j[3] = 0.5 * (1 + ce * q - se * se * ch * p);
}

static void sph2winkel(const double *azi, const double *zen, double *x,
                       double *y, unsigned int sz)
{
  unsigned int n;
  double       j[4];

  for (n = 0; n < sz; n++) {
    winkel(wrap(azi[n]), clip(PI / 2 - zen[n], PI / 2), x + n, y + n, j);
    x[n] /= WINKEL_X;
    y[n] /= WINKEL_Y;
  }
}

/* elevation of the edge, azi = pi */
static double winkel_edge_elevation(double y)
{
  int    k;
  double e = y * 1.25;

  for (k = 0; k < 8; k++)
    e -= (0.5 * e + PI / 4 * sin(e) - y * WINKEL_Y) / (0.5 + PI / 4 * cos(e));
  return clip(e, PI / 2);
}

static void winkel2sph(const double *x, const double *y, double *azi,
                       double *zen, unsigned int sz)
{
  unsigned int n;
  int          k;
  double       j[4], xn, yn, dx, dy, det, a, e;

  for (n = 0; n < sz; n++) {
    xn = clip(x[n], 1) * WINKEL_X;
    yn = clip(y[n], 1) * WINKEL_Y;
    e  = winkel_edge_elevation(clip(y[n], 1));
    dx = 1 + PI / 2 * cos(e);
    if (fabs(xn) >= dx) /* at the edge */
      a = (xn < 0) ? -PI : PI;
    else {
      a = PI * xn / dx;
      for (k = 0; k < 12; k++) {
        winkel(a, e, &dx, &dy, j);
        dx -= xn;
        dy -= yn;
        det = j[0] * j[3] - j[1] * j[2];
        a   = clip(a - (j[3] * dx - j[1] * dy) / det, PI);
        e   = clip(e - (j[0] * dy - j[2] * dx) / det, PI / 2);
        if (fabs(dx) + fabs(dy) < 1e-10)
          break;
      }
    }
    azi[n] = a;
    zen[n] = PI / 2 - e;
  }
}

/* Edge of the maps: half width of the line y */

static double square_edge(double y)
{
  (void)y; /* unused */
  return 1;
}

static double ellipse_edge(double y) { return sqrt(1 - y * y); }

static double winkel_edge(double y)
{
  return (1 + PI / 2 * cos(winkel_edge_elevation(y))) / WINKEL_X;
}

/* Move points from outside to where a path over the edge continues: left and
 * right on the other side of the line, and above the zenith or below the nadir
 * back on the opposite side of the sphere, to which turn is the azimuth.
 * Mercator does not contain zenith and nadir and stops there.
 * inside is 1 for the points that were on the map, 0 for the others. */
static void continue_at_edge(double (*edge)(double), double *x, double *y,
                             double *turn, double *inside, unsigned int sz)
{
  unsigned int n;
  double       xe;

  for (n = 0; n < sz; n++) {
    turn[n]   = 0;
    inside[n] = (fabs(y[n]) <= 1);
    if (edge == square_edge)
      y[n] = clip(y[n], 1);
    else if (!inside[n]) {
      y[n] -= 4 * floor((y[n] + 1) / 4); /* -1...3 */
      if (y[n] > 1) {
        y[n]    = 2 - y[n];
        turn[n] = PI;
      }
    }
    xe = edge(y[n]);
    if (fabs(x[n]) > xe + 1e-6) {
      inside[n] = 0;
      x[n] = (xe > 1e-6) ? x[n] - 2 * xe * floor((x[n] + xe) / (2 * xe)) : 0;
    }
  }
}

/* Objects: both convert a 2*S matrix into a 2*S matrix */

static t_class *mtx_sph2map_class;
static t_class *mtx_map2sph_class;

typedef struct _MTXMap_ MTXMap;
struct _MTXMap_ {
  t_object    x_obj;
  t_outlet   *list_out;
  t_atom     *list;
  t_outlet   *mask_out; /* only mtx_map2sph */
  t_atom     *mask;
  double     *in1; /* rows of the input and output matrices */
  double     *in2;
  double     *out1;
  double     *out2;
  double     *turn;
  double     *inside;
  int         columns;
  const char *name;
  void (*convert)(const double *, const double *, double *, double *,
                  unsigned int);
  double (*edge)(double);
};

static void allocateMTXMap(MTXMap *x, int columns)
{
  x->columns = columns;
  x->in1     = (double *)calloc(columns, sizeof(double));
  x->in2     = (double *)calloc(columns, sizeof(double));
  x->out1    = (double *)calloc(columns, sizeof(double));
  x->out2    = (double *)calloc(columns, sizeof(double));
  x->turn    = (double *)calloc(columns, sizeof(double));
  x->inside  = (double *)calloc(columns, sizeof(double));
  x->list    = (t_atom *)calloc(2 * columns + 2, sizeof(t_atom));
  x->mask    = (t_atom *)calloc(columns + 2, sizeof(t_atom));
}

static void deleteMTXMap(MTXMap *x)
{
  free(x->in1);
  free(x->in2);
  free(x->out1);
  free(x->out2);
  free(x->turn);
  free(x->inside);
  free(x->list);
  free(x->mask);
}

static void mTXMapUnknown(MTXMap *x, t_symbol *s)
{
  pd_error(x, "[%s]: unknown map '%s', use mercator, apian, mollweide, "
           "hammer, or winkel", x->name, s->s_name);
}

/* choose the projection, used with the next matrix */
static void mtx_sph2map_map(MTXMap *x, t_symbol *s)
{
  if (s == gensym("mercator"))
    x->convert = sph2mercator;
  else if (s == gensym("apian"))
    x->convert = sph2apian;
  else if (s == gensym("mollweide"))
    x->convert = sph2mollweide;
  else if (s == gensym("hammer"))
    x->convert = sph2hammer;
  else if (s == gensym("winkel"))
    x->convert = sph2winkel;
  else
    mTXMapUnknown(x, s);
}

static void mtx_map2sph_map(MTXMap *x, t_symbol *s)
{
  if (s == gensym("mercator")) {
    x->convert = mercator2sph;
    x->edge    = square_edge;
  } else if (s == gensym("apian")) {
    x->convert = apian2sph;
    x->edge    = ellipse_edge;
  } else if (s == gensym("mollweide")) {
    x->convert = mollweide2sph;
    x->edge    = ellipse_edge;
  } else if (s == gensym("hammer")) {
    x->convert = hammer2sph;
    x->edge    = ellipse_edge;
  } else if (s == gensym("winkel")) {
    x->convert = winkel2sph;
    x->edge    = winkel_edge;
  } else
    mTXMapUnknown(x, s);
}

static MTXMap *newMTXMap(t_class *c, const char *name)
{
  MTXMap *x = (MTXMap *)pd_new(c);

  x->name     = name;
  x->edge     = 0;
  x->mask_out = 0;
  allocateMTXMap(x, 0);
  x->list_out = outlet_new(&x->x_obj, gensym("matrix"));
  return x;
}

static void *newMTXSph2Map(t_symbol *s)
{
  MTXMap *x = newMTXMap(mtx_sph2map_class, "mtx_sph2map");

  x->convert = sph2apian;
  if (s != &s_)
    mtx_sph2map_map(x, s);
  return ((void *)x);
}

static void *newMTXMap2Sph(t_symbol *s)
{
  MTXMap *x = newMTXMap(mtx_map2sph_class, "mtx_map2sph");

  x->convert  = apian2sph;
  x->edge     = ellipse_edge;
  x->mask_out = outlet_new(&x->x_obj, gensym("matrix"));
  if (s != &s_)
    mtx_map2sph_map(x, s);
  return ((void *)x);
}

static void mTXMapBang(MTXMap *x)
{
  if (!x->columns)
    return;
  if (x->mask_out)
    outlet_anything(x->mask_out, gensym("matrix"), x->columns + 2, x->mask);
  outlet_anything(x->list_out, gensym("matrix"), 2 * x->columns + 2, x->list);
}

static void mTXMapMatrix(MTXMap *x, t_symbol *s, int argc, t_atom *argv)
{
  int rows, columns, n;

  /* size check */
  if (iemmatrix_check(x, s, argc, argv, 0))
    return;
  rows    = atom_getint(argv++);
  columns = atom_getint(argv++);
  if (rows != 2) {
    pd_error(x, "[%s]: 2*S matrix expected", x->name);
    return;
  }
  if (x->columns != columns) {
    deleteMTXMap(x);
    allocateMTXMap(x, columns);
  }
  if (!x->in1 || !x->in2 || !x->out1 || !x->out2 || !x->turn || !x->inside ||
      !x->list || !x->mask) {
    deleteMTXMap(x);
    allocateMTXMap(x, 0);
    pd_error(x, "[%s]: memory error, no operation", x->name);
    return;
  }

  for (n = 0; n < columns; n++) {
    x->in1[n] = atom_getfloat(argv + n);
    x->in2[n] = atom_getfloat(argv + columns + n);
  }
  if (x->edge)
    continue_at_edge(x->edge, x->in1, x->in2, x->turn, x->inside, columns);
  x->convert(x->in1, x->in2, x->out1, x->out2, columns);
  if (x->edge) {
    SETFLOAT(x->mask, 1);
    SETFLOAT(x->mask + 1, (t_float)columns);
    for (n = 0; n < columns; n++) {
      x->out1[n] = wrap(x->out1[n] + x->turn[n]);
      SETFLOAT(x->mask + 2 + n, (t_float)x->inside[n]);
    }
  }
  SETFLOAT(x->list, 2);
  SETFLOAT(x->list + 1, (t_float)columns);
  for (n = 0; n < columns; n++) {
    SETFLOAT(x->list + 2 + n, (t_float)x->out1[n]);
    SETFLOAT(x->list + 2 + columns + n, (t_float)x->out2[n]);
  }
  mTXMapBang(x);
}

static void addMTXMapMethods(t_class *c, t_method map)
{
  class_addbang(c, (t_method)mTXMapBang);
  class_addmethod(c, (t_method)mTXMapMatrix, gensym("matrix"), A_GIMME, 0);
  class_addmethod(c, map, gensym("map"), A_SYMBOL, 0);
}

void mtx_sph2map_setup(void)
{
  mtx_sph2map_class = class_new(
      gensym("mtx_sph2map"), (t_newmethod)newMTXSph2Map,
      (t_method)deleteMTXMap, sizeof(MTXMap), CLASS_DEFAULT, A_DEFSYMBOL, 0);
  addMTXMapMethods(mtx_sph2map_class, (t_method)mtx_sph2map_map);
}

void mtx_map2sph_setup(void)
{
  mtx_map2sph_class = class_new(
      gensym("mtx_map2sph"), (t_newmethod)newMTXMap2Sph,
      (t_method)deleteMTXMap, sizeof(MTXMap), CLASS_DEFAULT, A_DEFSYMBOL, 0);
  addMTXMapMethods(mtx_map2sph_class, (t_method)mtx_map2sph_map);
}

void iemtx_sph2map_setup(void)
{
  mtx_sph2map_setup();
  mtx_map2sph_setup();
}
