/*
 *  iemmatrix
 *
 *  objects for manipulating simple matrices
 *  own qhull algorithm implementation
 *
 * Copyright (c) 2012, Franz Zotter
 * IEM, Graz, Austria
 *
 * For information on usage and redistribution, and for a DISCLAIMER OF ALL
 * WARRANTIES, see the file, "LICENSE.txt," in this distribution.
 *
 */

#include "iemmatrix.h"
#include <stdlib.h>
#include "mtx_qhull/zhull.h"

static t_class *mtx_qhull_class;

typedef struct MTXQhull_ MTXQhull;
struct MTXQhull_ {
  t_object  x_obj;
  t_outlet *outl;
  t_outlet *outl_fl;
  t_atom   *list;
  size_t    size;
  size_t    hull_size;
  //    int iter;
  zhull_t *zh;
};

static void deleteMTXQhull(MTXQhull *xo)
{
  if (xo->zh != 0) {
    free(xo->zh);
    xo->zh = 0;
  }
  if (xo->list != 0) {
    free(xo->list);
    xo->list = 0;
    xo->size = 0;
  }
}

/*void mTXQhullSetIterations(MTXQhull *xo, t_float f) {
    xo->iter=(int)f;
    if (xo->iter<0)
        xo->iter=0;
}*/

static void *newMTXQhull()
{
  MTXQhull *xo = (MTXQhull *)pd_new(mtx_qhull_class);
  xo->outl     = outlet_new(&xo->x_obj, gensym("matrix"));
  xo->outl_fl  = outlet_new(&xo->x_obj, gensym("float"));
  //    if (argc>0)
  //        mTXQhullSetIterations(xo,atom_getfloat(argv));
  return ((void *)xo);
}

static void mTXQhullMatrix(MTXQhull *xo, t_symbol *s, int argc, t_atom *argv)
{
  unsigned int rows, columns;

  unsigned int i;
  float       *x;
  float       *y;
  float       *z;
  list_t       outline = emptyList();

  /* size check */
  if (iemmatrix_check(xo, s, argc, argv, 0))
    return;
  rows    = atom_getint(argv++);
  columns = atom_getint(argv++);

  if ((columns < 2) || (columns > 3) || (rows <= columns)) {
    pd_error(xo, "[mtx_qhull]: requires an L x 3 matrix with at least L>=4, or "
                 "an L x 2 matrix with at least L>=3");
    return;
  }
  xo->zh = (zhull_t *)malloc(sizeof(zhull_t));
  x      = (float *)malloc(rows * sizeof(float));
  y      = (float *)malloc(rows * sizeof(float));
  z      = (float *)malloc(rows * sizeof(float));
  if ((x != 0) && (y != 0) && (z != 0) && (xo->zh != 0)) {
    for (i = 0; i < rows; i++) {
      x[i] = atom_getfloat(argv++);
      y[i] = atom_getfloat(argv++);
      z[i] = (columns == 3) ? atom_getfloat(argv++) : 0.0f;
    }
    *(xo->zh) = zhullInitPoints(x, y, z, rows);
    if (columns == 3) {
      i             = calculateZHull(xo->zh);
      xo->hull_size = getLength(xo->zh->facets);
    } else {
      outline       = calculateZHull2d(xo->zh);
      i             = getLength(outline);
      xo->hull_size = i;
    }
    outlet_float(xo->outl_fl, (float)i);
    free(x);
    free(y);
    free(z);
    if (xo->list == 0) {
      xo->list = (t_atom *)malloc((xo->hull_size * columns + 2) * sizeof(t_atom));
    } else {
      xo->list = (t_atom *)realloc(xo->list, (xo->hull_size * columns + 2) *
                                                 sizeof(t_atom));
    }
    if (xo->list != 0) {
      xo->size = (xo->hull_size * columns + 2);
      SETFLOAT(xo->list, (float)xo->hull_size);
      SETFLOAT(xo->list + 1, (float)columns);
      for (i = 0; (columns == 2) && (i < xo->hull_size); i++) {
        entry_t from = getEntry(outline, i);
        entry_t to   = getEntry(outline, (i + 1) % xo->hull_size);
        SETFLOAT(xo->list + 2 + 2 * i, (float)entry_getIndex(&from) + 1);
        SETFLOAT(xo->list + 3 + 2 * i, (float)entry_getIndex(&to) + 1);
      }
      for (i = 0; (columns == 3) && (i < xo->hull_size); i++) {
        SETFLOAT(xo->list + 2 + 3 * i,
                 (float)getTriangleCorner(xo->zh, i, 0) + 1);
        SETFLOAT(xo->list + 3 + 3 * i,
                 (float)getTriangleCorner(xo->zh, i, 1) + 1);
        SETFLOAT(xo->list + 4 + 3 * i,
                 (float)getTriangleCorner(xo->zh, i, 2) + 1);
      }
      outlet_anything(xo->outl, gensym("matrix"), xo->size, xo->list);
      freeZhull(xo->zh);
      free(xo->zh);
      xo->zh = 0;
    } else {
      pd_error(xo, "[mtx_qhull]: memory problem, no operation!");
      xo->size = 0;
      freeZhull(xo->zh);
      free(xo->zh);
      xo->zh = 0;
    }
    freeList(&outline);
  } else {
    if (x != 0) {
      free(x);
    }
    if (y != 0) {
      free(y);
    }
    if (z != 0) {
      free(z);
    }
    if (xo->zh != 0) {
      free(xo->zh);
    }
    xo->zh = 0;
    pd_error(xo, "[mtx_qhull]: memory error, no operation!");
  }
}

void mtx_qhull_setup(void)
{
  mtx_qhull_class =
      class_new(gensym("mtx_qhull"), (t_newmethod)newMTXQhull,
                (t_method)deleteMTXQhull, sizeof(MTXQhull), CLASS_DEFAULT, 0);
  class_addmethod(mtx_qhull_class, (t_method)mTXQhullMatrix, gensym("matrix"),
                  A_GIMME, 0);
  //    class_addfloat(mtx_qhull_class, (t_method) mTXQhullSetIterations);
}

void iemtx_qhull_setup(void) { mtx_qhull_setup(); }
